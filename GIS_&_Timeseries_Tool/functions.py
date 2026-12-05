import os
import numpy as np
from numpy import sin, cos, deg2rad, rad2deg, pi
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import seaborn as sns
import geopandas as gpd
import pandas as pd
from pandas.plotting import register_matplotlib_converters
register_matplotlib_converters()
from operator import itemgetter
import yaml
from shapely.geometry import Point

from sklearn.neighbors import BallTree

import cartopy.crs as ccrs
from cartopy.crs import PlateCarree as plate
import cartopy.io.shapereader as shpreader

import xarray as xr
import atlite
from atlite.resource import get_windturbineconfig, windturbine_smooth
from atlite.gis import shape_availability, ExclusionContainer
from atlite.gis import get_coords as atlite_get_coords  # local get_coords below shadows the name

import logging
import warnings
import timeit
import gc

warnings.simplefilter('ignore')
logging.captureWarnings(False)
logging.basicConfig(level=logging.INFO)


###########################
## preparing coordinates ##
###########################
def _get_coords_custom(cutout, regions, gdf_polygons, offshore_file, bathymetry_file=None):
    """Coordinate assignment for explicit region polygons (a 'region' column).

    Onshore cells are the cutout cells inside a region polygon. Offshore cells
    are cells inside the EEZ (offshore_file) but outside every region polygon,
    each assigned to the region named in the EEZ file's 'region' column when it has
    one (cells of regions outside the run are dropped), else to the nearest onshore
    region. A hub EEZ spanning several countries needs that column, or a tile also
    claims its neighbours' sea (and counts it twice). Cells are pre-filtered to the
    region+EEZ bounding box first so this stays fast at finer resolutions.

    If bathymetry_file is given, each offshore cell also gets a 'depth' column
    (metres below sea level) sampled from that grid, used to classify foundation
    type (fixed vs floating) instead of distance.
    """
    gdf_polygons = gdf_polygons.to_crs("EPSG:4326")[["region", "geometry"]].copy()
    gdf_polygons["_rid"] = range(len(gdf_polygons))

    coords_raw_df = cutout.data[["x", "y"]].to_dataframe().reset_index()[["x", "y"]]
    pts = gpd.GeoDataFrame(
        coords_raw_df,
        geometry=gpd.points_from_xy(coords_raw_df["x"], coords_raw_df["y"]),
        crs="EPSG:4326",
    )

    # restrict cutout cells to the area of interest (regions + offshore) for speed
    minx, miny, maxx, maxy = gdf_polygons.total_bounds
    eez = None
    if offshore_file is not None:
        eez = gpd.read_file(offshore_file).to_crs("EPSG:4326")
        # an EEZ 'region' column names the region that owns each polygon (see
        # _assign_offshore_region); without it every cell goes to the nearest region
        eez = eez[["region", "geometry"]] if "region" in eez.columns else eez[["geometry"]]
        ex = eez.total_bounds
        minx, miny = min(minx, ex[0]), min(miny, ex[1])
        maxx, maxy = max(maxx, ex[2]), max(maxy, ex[3])
    pts = pts.cx[minx:maxx, miny:maxy]

    # onshore: cutout cells lying inside a region polygon
    onshore = gpd.sjoin(pts, gdf_polygons[["region", "geometry"]], how="inner", predicate="within")
    onshore = onshore.drop_duplicates(subset=["x", "y"])
    onshore["coords"] = onshore["y"].astype(str) + ", " + onshore["x"].astype(str)
    coords_onshore = onshore[["x", "y", "coords", "region"]].copy()
    if regions:
        coords_onshore = coords_onshore[coords_onshore["region"].isin(regions)]
    coords_onshore = coords_onshore.reset_index(drop=True)

    empty_offshore = gpd.GeoDataFrame(columns=["x", "y", "coords", "region", "distance"])
    if eez is None:
        print("Warning: no offshore_file provided; offshore coordinates skipped")
        return coords_onshore, empty_offshore

    # offshore: cells inside the EEZ but outside every region polygon
    tagged = gpd.sjoin(pts, gdf_polygons[["_rid", "geometry"]], how="left", predicate="within")
    sea = tagged[tagged["_rid"].isna()][["x", "y", "geometry"]].drop_duplicates(subset=["x", "y"])
    sea = gpd.sjoin(sea, eez, how="inner", predicate="within").drop_duplicates(subset=["x", "y"])
    coords_offshore = sea[["x", "y"] + (["region"] if "region" in sea.columns else [])]
    coords_offshore = coords_offshore.rename(columns={"region": "owner"}).reset_index(drop=True)

    if coords_offshore.empty or coords_onshore.empty:
        print("Warning: No offshore coordinates in the selected cutout")
        return coords_onshore, empty_offshore

    coords_offshore["coords"] = coords_offshore["y"].astype(str) + ", " + coords_offshore["x"].astype(str)
    coords_offshore = _assign_offshore_region(coords_offshore, coords_onshore, owner_col="owner")
    if coords_offshore.empty:
        print("Warning: No offshore coordinates of the selected regions in the cutout")
        return coords_onshore, empty_offshore

    out_cols = ["x", "y", "coords", "region", "distance"]
    if bathymetry_file is not None:
        coords_offshore["depth"] = _sample_depth(bathymetry_file, coords_offshore["x"].values,
                                                 coords_offshore["y"].values)
        out_cols.append("depth")

    return coords_onshore, coords_offshore[out_cols]


def _assign_offshore_region(df, coords_onshore, owner_col=None):
    """Region and distance (nm) to the region's coast for offshore cells.

    df has x, y. Where `owner_col` holds a value (the region owning the EEZ polygon
    or zone, e.g. the country of a hub EEZ), the cell keeps that region, and is
    dropped when that region is not among coords_onshore's regions (another tile's
    or country's sea, which would otherwise be counted twice). Cells without an
    owner go to the nearest onshore region. Distance is measured to the nearest
    onshore cell of the assigned region.
    """
    df = df.copy().reset_index(drop=True)
    present = set(coords_onshore["region"])
    owner = (df[owner_col] if owner_col and owner_col in df.columns
             else pd.Series([None] * len(df), index=df.index))
    owned = owner.notna()
    keep = ~owned | owner.isin(present)
    if (~keep).any():
        print(f"offshore: dropped {int((~keep).sum())} cells of regions outside this run "
              f"({sorted(set(owner[~keep]))})")
    df, owner, owned = df[keep], owner[keep], owned[keep]

    # haversine expects [lat, lon] == [y, x]; distance = arc * earth_radius_km / km_per_nm
    def _nearest(points, ons):
        tree = BallTree(np.deg2rad(ons[["y", "x"]].values), metric="haversine")
        d, i = tree.query(np.deg2rad(points[["y", "x"]].values))
        return ons["region"].values[i.flatten()], d.flatten() * 6371.0 / 1.852

    df["region"] = None
    df["distance"] = np.nan
    free = df.index[~owned]
    if len(free):
        r, d = _nearest(df.loc[free], coords_onshore)
        df.loc[free, "region"] = r
        df.loc[free, "distance"] = d
    for reg in owner[owned].unique():
        idx = df.index[owned & (owner == reg)]
        _, d = _nearest(df.loc[idx], coords_onshore[coords_onshore["region"] == reg])
        df.loc[idx, "region"] = reg
        df.loc[idx, "distance"] = d
    if owner_col and owner_col in df.columns:
        df = df.drop(columns=owner_col)
    return df.reset_index(drop=True)


def _sample_depth(bathymetry_file, lon, lat):
    """Nearest bathymetry sample at each (lon, lat); depth = metres below sea level.

    Auto-detects variable + coord names so different products work unchanged:
    the US file uses z / latitude / longitude, GEBCO uses elevation / lat / lon.

    bathymetry_file may also be a list of grids (e.g. per-tile grids): each point is
    sampled from the first grid whose extent (_bathymetry_extent) contains it. A point
    that no grid contains gets NaN (depth unknown; the depth filters then drop it),
    never a grid's edge node, which can lie tens of km away. A single grid keeps the
    nearest-node lookup everywhere.
    """
    if isinstance(bathymetry_file, (list, tuple)):
        files = [f for f in bathymetry_file if f is not None]
        lon, lat = np.asarray(lon, dtype=float), np.asarray(lat, dtype=float)
        pick = np.full(len(lon), -1, dtype=int)
        for i, f in enumerate(files):
            x0, x1, y0, y1 = _bathymetry_extent(f)
            hit = (pick < 0) & (lon >= x0) & (lon <= x1) & (lat >= y0) & (lat <= y1)
            pick[hit] = i
        out = np.full(len(lon), np.nan)
        for i in np.unique(pick[pick >= 0]):
            m = pick == i
            out[m] = _sample_depth(files[i], lon[m], lat[m])
        return out
    bds = xr.open_dataset(bathymetry_file)
    zname, latname, lonname = _bathymetry_names(bds)
    z = bds[zname].sel(
        **{latname: xr.DataArray(np.asarray(lat), dims="p"),
           lonname: xr.DataArray(np.asarray(lon), dims="p")},
        method="nearest",
    ).values
    bds.close()
    return np.round(-z.astype(float), 1)


def _bathymetry_extent(bathymetry_file):
    """(lon_min, lon_max, lat_min, lat_max) a bathymetry grid covers: its outermost nodes
    plus half a node spacing. Outside it, _sample_depth's nearest-node lookup returns the
    grid's edge value."""
    with xr.open_dataset(bathymetry_file) as bds:
        _, latname, lonname = _bathymetry_names(bds)
        lo = np.asarray(bds[lonname].values, dtype=float)
        la = np.asarray(bds[latname].values, dtype=float)
    dlo = float(np.median(np.abs(np.diff(lo)))) if len(lo) > 1 else 0.0
    dla = float(np.median(np.abs(np.diff(la)))) if len(la) > 1 else 0.0
    return lo.min() - dlo / 2, lo.max() + dlo / 2, la.min() - dla / 2, la.max() + dla / 2


def _bathymetry_names(bds):
    """(elevation variable, lat coord, lon coord) names of a bathymetry dataset."""
    zname = next((v for v in ("z", "elevation", "Band1") if v in bds.data_vars),
                 list(bds.data_vars)[0])
    latname = "latitude" if "latitude" in bds.coords else "lat"
    lonname = "longitude" if "longitude" in bds.coords else "lon"
    return zname, latname, lonname


def get_coords(
        cutout,
        regions,
        geo_file,
        admin=0,
        offshore_file=None,
        bathymetry_file=None
):

    gdf_polygons = gpd.read_file(geo_file)

    # Custom-region mode: geo_file carries explicit region polygons (a 'region'
    # column) rather than country ISO codes. Offshore cells are bounded by the
    # EEZ in offshore_file and (optionally) classified by depth from
    # bathymetry_file. Falls back to the ISO/admin logic when the file is the
    # natural-earth data (has an 'iso_a2' column).
    if ("region" in gdf_polygons.columns) and ("iso_a2" not in gdf_polygons.columns):
        return _get_coords_custom(cutout, regions, gdf_polygons, offshore_file, bathymetry_file)

    coords_raw_df = cutout.data[["x", "y"]].to_dataframe().reset_index()
    coords_raw = coords_raw_df[["x", "y"]].values.tolist()

    geometry = [Point(xy) for xy in coords_raw]
    gdf_points = gpd.GeoDataFrame(geometry=geometry)

    gdf_points = gdf_points.set_crs("EPSG:4326")
    gdf_polygons = gdf_polygons.to_crs("EPSG:4326")

    # Spatial join to assign each point the name of the polygon it resides in
    coords = gpd.sjoin(gdf_points, gdf_polygons, how="left", predicate="within")

    coords = coords.dropna()

    coords["x"] = coords["geometry"].x
    coords["y"] = coords["geometry"].y
    coords["coords"] = coords["y"].astype(str) + ", " + coords["x"].astype(str)

    coords_onshore = coords[coords['iso_a2'].isin(regions)]
    coords_onshore = coords_onshore.rename(columns={'iso_a2': 'region'})
    coords_onshore = coords_onshore.rename(columns={'iso_3166_2': 'subregion'})
    coords_onshore = coords_onshore[["x", "y", "coords", 'region', 'subregion']]

    coords_offshore = coords_raw_df.merge(coords, on=['x', 'y'], how='left', indicator=True)
    coords_offshore = coords_offshore[coords_offshore['_merge'] == 'left_only']

    if coords_offshore.empty:
        print("Warning: No offshore coordinates in the selected cutout")
    else:
        coords_offshore = coords_offshore[["x", "y"]]
        coords_offshore["coords"] = coords_offshore["y"].astype(str) + ", " + coords_offshore["x"].astype(str)

        # haversine formula to get the shortest distance to coastline to assign countries
        tree = BallTree(np.deg2rad(coords[['x', 'y']].values), metric='haversine')

        query_lons = coords_offshore['x']
        query_lats = coords_offshore['y']

        distances, index = tree.query(np.deg2rad(np.c_[query_lons, query_lats]))

        index = [item for sublist in index for item in sublist]
        distance = [item * 6371.0 / 1.852 for sublist in distances for item in sublist]

        nearest = []

        for ind, dist in zip(index, distance):
            nearest.append([coords.iloc[ind]['iso_a2'], coords.iloc[ind]['iso_3166_2'], dist])

        nearest = np.array(nearest)

        coords_offshore['region'] = nearest[:, 0]
        coords_offshore['subregion'] = nearest[:, 1]
        coords_offshore['distance'] = nearest[:, 2]

        coords_offshore = coords_offshore[coords_offshore['region'].isin(regions)]

    if admin == 0:
        coords_onshore = coords_onshore.drop(columns=['subregion'])
        if not coords_offshore.empty:
            coords_offshore = coords_offshore.drop(columns=['subregion'])
    elif admin == 1:
        coords_onshore = coords_onshore.drop(columns=['region']).rename(columns={'subregion': 'region'})
        if not coords_offshore.empty:
            coords_offshore = coords_offshore.drop(columns=['region']).rename(columns={'subregion': 'region'})

    return coords_onshore, coords_offshore


########################################################
## help function to pivot, categorize and write files ##
########################################################

# Upper limit of the PV capacity-factor series (output per unit of rated capacity).
# The panel models (CSi, CdTe_inv95) give a few hourly values slightly above 1 (Europe
# 2018 up to 1.087, India 2012 up to 1.036). Each regional PV series is capped as it is
# written: value = min(value, PV_CF_MAX). The per-cell values (and so the inf/avg/opt
# split and the *_raw.csv files) are not changed. Owner decision 2026-11-17.
# Functions that write PV series take pv_cf_max=PV_CF_MAX; pv_cf_max=None writes the
# series uncapped.
PV_CF_MAX = 1.0


def cap_pv_series(df, pv_cf_max=PV_CF_MAX):
    """A (time x region) PV capacity-factor series with every value above pv_cf_max
    set to pv_cf_max. NaN stays NaN, values at or below the cap are unchanged (so is
    their written text). pv_cf_max=None returns df as is. Used at every point where a
    PV series is written (pivot_and_categorize, pv_rooftop_capacity_factors, the tile
    merge of run_batch_by_tile)."""
    if pv_cf_max is None or df is None or df.empty:
        return df
    return df.clip(upper=pv_cf_max)


def _csv_float_text(value):
    """The text pandas' to_csv writes for one float, e.g. 1.0 -> b'1.0'."""
    return pd.Series([float(value)]).to_csv(index=False, header=False).strip().encode()


def _cap_pv_csv_bytes(data, pv_cf_max=PV_CF_MAX):
    """(capped bytes, number of values capped) of a PV series CSV given as bytes.

    Works on the text: only a field whose value is above pv_cf_max is replaced, by the
    text to_csv writes for pv_cf_max ('1.0'); the header, the index column, empty (NaN)
    fields, every other field and the line endings keep their exact bytes. The result
    is what the writers, which cap with cap_pv_series before to_csv, now write."""
    if pv_cf_max is None:
        return data, 0
    cap_txt = _csv_float_text(pv_cf_max)
    nl = b"\r\n" if b"\r\n" in data else b"\n"
    lines = data.split(nl)
    n = 0
    for i in range(1, len(lines)):          # line 0 is the header
        cells = lines[i].split(b",")
        hit = False
        for j in range(1, len(cells)):      # cell 0 is the time index
            c = cells[j]
            if c and float(c) > pv_cf_max:
                cells[j] = cap_txt
                hit = True
                n += 1
        if hit:
            lines[i] = b",".join(cells)
    return (nl.join(lines) if n else data), n


def cap_pv_series_file(path, pv_cf_max=PV_CF_MAX, dry_run=False):
    """Bring a PV series CSV written before the cap to the capped state, in place.

    For files the tool wrote before PV_CF_MAX existed ({timeframe}_{name}_pv_*.csv,
    see the README). Every value above pv_cf_max becomes the text the writer now
    writes for it ('1.0'); nothing else changes, so a file without a value above the
    cap is left untouched (byte-identical, not rewritten). Not for *_raw.csv (per-cell
    values, never capped) or wind / heat series: a file whose name has no '_pv_' or
    ends in '_raw.csv' raises ValueError and is not read (a heating index, for one, has
    many values above 1). dry_run=True only counts.
    Returns the number of values capped."""
    name = os.path.basename(path)
    if "_pv_" not in name or not name.endswith(".csv") or name.endswith("_raw.csv"):
        raise ValueError(f"cap_pv_series_file: {name!r} is not a PV series file "
                         f"(expected *_pv_*.csv, not *_raw.csv); not changed")
    with open(path, "rb") as f:
        data = f.read()
    out, n = _cap_pv_csv_bytes(data, pv_cf_max)
    if n and not dry_run:
        tmp = path + ".pvcap.tmp"
        with open(tmp, "wb") as f:
            f.write(out)
        os.replace(tmp, path)
    return n


def _site_categories(df_long):
    """Per-coordinate inf/avg/opt label, same rule as pivot_and_categorize.

    df_long has columns coords, capacity_factor, region. Each coordinate is
    classified within its region by the annual-mean capacity factor: <= regional
    30th percentile -> 'inf', >= 70th -> 'opt', else 'avg'. Returns a DataFrame
    [coords, region, category]. Used to colour usable-site maps by site quality.
    """
    m = (df_long.groupby(["region", "coords"], as_index=False)["capacity_factor"]
         .mean())
    # per-region 30th/70th percentile thresholds, broadcast back to each row
    g = m.groupby("region")["capacity_factor"]
    q30 = g.transform(lambda s: s.quantile(0.30))
    q70 = g.transform(lambda s: s.quantile(0.70))
    m["category"] = np.where(m["capacity_factor"] <= q30, "inf",
                             np.where(m["capacity_factor"] >= q70, "opt", "avg"))
    return m[["coords", "region", "category"]]


def pivot_and_categorize(
        df,
        tech,
        write_raw_data=False,
        timeframe=None,
        filename=None,
        output_dir='output/',
        out_tech=None,
        pv_cf_max=PV_CF_MAX
):
    # out_tech sets the technology label used in OUTPUT filenames, while tech still
    # drives the categorization logic. Lets a 'pv'-type run be written under a
    # different name (e.g. 'pv_rooftop') without changing the quantile split.
    # pv_cf_max: the PV series (tech 'pv' and the tracking techs, not wind) are capped
    # with cap_pv_series as they are written; the split and *_raw.csv use the uncapped
    # per-cell values.
    out_tech = out_tech or tech

    if (tech == "wind_onshore") | (tech == "pv"):
        df_pvt = pd.pivot_table(df, values='capacity_factor', index='coords', columns='region', aggfunc=np.mean).copy()
        df_pvt.loc["q30", :] = df_pvt.quantile(.30)
        df_pvt.loc["q70", :] = df_pvt.quantile(.70)

        # Select rows by (coords, region) pair, not by coords alone: with
        # onshore_cell_rule="intersect" a border cell belongs to two regions and can
        # fall in a different class in each. With one region per cell (the centre
        # rule) this selects exactly the rows a coords-only test selects.
        _vals = df_pvt.drop(index=['q30', 'q70'])
        _key = pd.MultiIndex.from_arrays([df['coords'], df['region']])

        def _rows(mask):
            hit = mask.stack()
            return df[_key.isin(hit[hit].index)]

        df_inf = _rows(_vals.le(df_pvt.loc['q30'], axis=1))
        df_avg = _rows(_vals.gt(df_pvt.loc['q30'], axis=1) & _vals.lt(df_pvt.loc['q70'], axis=1))
        df_opt = _rows(_vals.ge(df_pvt.loc['q70'], axis=1))

        if write_raw_data == True:
            df_inf.to_csv(output_dir + '/' + timeframe + '_' + filename + '_' + out_tech + '_inf_raw.csv', index=True)
            df_avg.to_csv(output_dir + '/' + timeframe + '_' + filename + '_' + out_tech + '_avg_raw.csv', index=True)
            df_opt.to_csv(output_dir + '/' + timeframe + '_' + filename + '_' + out_tech + '_opt_raw.csv', index=True)

        df_inf = pd.pivot_table(df_inf, values='capacity_factor', index='time', columns='region', aggfunc=np.mean)
        df_avg = pd.pivot_table(df_avg, values='capacity_factor', index='time', columns='region', aggfunc=np.mean)
        df_opt = pd.pivot_table(df_opt, values='capacity_factor', index='time', columns='region', aggfunc=np.mean)

        if write_raw_data == True:
            df.to_csv(output_dir + '/' + timeframe + '_' + filename + '_' + out_tech + '_raw.csv', index=True)
            display(df)

        if tech == "pv":
            df_inf = cap_pv_series(df_inf, pv_cf_max)
            df_avg = cap_pv_series(df_avg, pv_cf_max)
            df_opt = cap_pv_series(df_opt, pv_cf_max)

        df_inf.to_csv(output_dir + '/' + timeframe + '_' + filename + '_' + out_tech + '_inf.csv', index=True)
        df_avg.to_csv(output_dir + '/' + timeframe + '_' + filename + '_' + out_tech + '_avg.csv', index=True)
        df_opt.to_csv(output_dir + '/' + timeframe + '_' + filename + '_' + out_tech + '_opt.csv', index=True)

        return df_inf, df_avg, df_opt
    
    elif (tech == "horizontal") | (tech == "tilted_horizontal") | (tech == "vertical") | (tech == "dual"):
        
        if write_raw_data == True:
            df.to_csv(output_dir + '/' + timeframe + '_' + filename + '_pv_' + tech + '_raw.csv', index=True)

        df_tracking = pd.pivot_table(df, values='capacity_factor', index='time', columns='region',aggfunc=np.mean).copy()
        df_tracking = cap_pv_series(df_tracking, pv_cf_max)
        df_tracking.to_csv(output_dir + '/' + timeframe + '_' + filename + '_pv_' + tech + '.csv', index=True)
        
        return df_tracking 

    elif tech == "wind_offshore":
        if 'depth' in df.columns:
            # classify by water depth (m): fixed-bottom foundations up to ~60 m,
            # floating beyond. shallow=monopile, transitional=jacket (both fixed/
            # concrete), deep=floating. Cells deeper than FLOATING_MAX are dropped.
            FIXED_SHALLOW_MAX = 30
            FIXED_DEEP_MAX = 60
            FLOATING_MAX = 1000
            df_shallow = df[(df['depth'] > 0) & (df['depth'] <= FIXED_SHALLOW_MAX)]
            df_transitional = df[(df['depth'] > FIXED_SHALLOW_MAX) & (df['depth'] <= FIXED_DEEP_MAX)]
            df_deep = df[(df['depth'] > FIXED_DEEP_MAX) & (df['depth'] <= FLOATING_MAX)]
        else:
            df_shallow = df[df['distance'] < 9]
            df_deep = df[(df['distance'] > 27) & (df['distance'] < 120)]
            df_transitional = df[(df['distance'] >= 9) & (df['distance'] <= 27)]

        if write_raw_data == True:
            df_shallow.to_csv(output_dir + '/' + timeframe + '_' + filename + '_wind_offshore_shallow_raw.csv', index=True)
            df_transitional.to_csv(output_dir + '/' + timeframe + '_' + filename + '_wind_offshore_transitional_raw.csv', index=True)
            df_deep.to_csv(output_dir + '/' + timeframe + '_' + filename + '_wind_offshore_deep_raw.csv', index=True)

        def _profile(d):
            if 'weight' not in d.columns:
                return pd.pivot_table(d, values='capacity_factor', index='time', columns='region', aggfunc=np.mean).copy()
            d = d.assign(_cw=d['capacity_factor'] * d['weight'])
            g = d.groupby(['time', 'region'])[['_cw', 'weight']].sum()
            return (g['_cw'] / g['weight']).round(4).unstack('region')

        df_shallow = _profile(df_shallow)
        df_transitional = _profile(df_transitional)
        df_deep = _profile(df_deep)

        if write_raw_data == True:
            wnd100 = df[df['distance'] < 180]
            wnd100.to_csv(output_dir + '/' + timeframe + '_' + filename + '_wind_offshore_raw.csv', index=True)

        df_shallow.to_csv(output_dir + '/' + timeframe + '_' + filename + '_wind_offshore_shallow.csv', index=True)
        df_transitional.to_csv(output_dir + '/' + timeframe + '_' + filename + '_wind_offshore_transitional.csv', index=True)
        df_deep.to_csv(output_dir + '/' + timeframe + '_' + filename + '_wind_offshore_deep.csv', index=True)

        return df_shallow, df_transitional, df_deep

    elif (tech == "horizontal") | (tech == "tilted_horizontal") | (tech == "vertical") | (tech == "dual"):
        
        if write_raw_data == 1:
            df.to_csv(output_dir + '/' + timeframe + '_' + filename + '_pv_' + tech + '_raw.csv', index=True)

        df_tracking = pd.pivot_table(df, values='capacity_factor', index='time', columns='region',aggfunc=np.mean).copy()
        df_tracking = cap_pv_series(df_tracking, pv_cf_max)
        df_tracking.to_csv(output_dir + '/' + timeframe + '_' + filename + '_pv_' + tech + '.csv', index=True)
        
        return df_tracking 


######################
## capacity factors ##
######################

## pv capacity factors ##
def _optimal_orientation(lat):
    """Per-cell optimal fixed tilt and equator-facing azimuth, in degrees.

    Closed-form rule of thumb (Landau): tilt as a function of |latitude| for max
    annual yield; azimuth 180 (south) in the northern hemisphere, 0 in the south.
    Rough by design, NOT a per-angle yield search; >50 deg extrapolates.
    """
    abslat = abs(lat)
    tilt_deg = xr.where(abslat <= 25, abslat * 0.87, abslat * 0.76 + 3.1)
    azi_deg = xr.where(lat >= 0, 180.0, 0.0)
    return tilt_deg, azi_deg


def _pv_capacity_factor(ds, solar_panel, pv_slope, pv_azimuth, tracking=None,
                        bifaciality=0., altitude_threshold=1.0):
    """PV capacity factor DataArray (time, y, x) for one panel orientation.

    ds is the cutout weather dataset (or a subset of its cells); pv_slope and
    pv_azimuth are in radians and may be scalars or per-cell DataArrays.
    """

    def pv_angles(sun_alt, sun_azi, pv_slope, pv_azimuth, tracking):
    
        if tracking == None:
            cosincidence = sin(pv_slope) * cos(sun_alt) * cos(
                pv_azimuth - sun_azi
            ) + cos(pv_slope) * sin(sun_alt)

        elif tracking == "horizontal":  # horizontal tracking with horizontal axis
            axis_azimuth = pv_azimuth  # here orientation['azimuth'] refers to the azimuth of the tracker axis.
            rotation = np.arctan(
                (cos(sun_alt) / sin(sun_alt)) * sin(sun_azi - axis_azimuth)
            )
            pv_slope = abs(rotation)
            pv_azimuth = axis_azimuth + np.arcsin(
                sin(rotation / sin(pv_slope))
            )  # the 2nd part yields +/-1 and determines if the panel is facing east or west
            cosincidence = cos(pv_slope) * sin(sun_alt) + sin(
                pv_slope
            ) * cos(sun_alt) * cos(sun_azi - pv_azimuth)

        elif tracking == "tilted_horizontal": # horizontal tracking with tilted axis'
            axis_tilt = pv_slope  # here orientation['slope'] refers to the tilt of the tracker axis.
            axis_azimuth = pv_azimuth

            #Sun's x, y, z coords
            sx = cos(sun_alt) * sin(sun_azi)
            sy = cos(sun_alt) * cos(sun_azi)
            sz = sin(sun_alt)

            #from sun coordinates projected onto surface
            sx_prime = sx * cos(axis_azimuth) - sy * sin(axis_azimuth)
            sz_prime = (
                sx * sin(axis_azimuth) * sin(axis_tilt)
                + sy * sin(axis_tilt) * cos(axis_azimuth)
                + sz * cos(axis_tilt)
            )
            #angle between sun's beam and surface
            rotation = np.arctan2(sx_prime, sz_prime)

            # Clip rotaition between the minimum and maximum angles.
            rotation = np.clip(rotation, -(pi / 2), (pi / 2))

            pv_slope = np.arccos(cos(rotation) * cos(axis_tilt))

            azimuth_difference = np.arcsin(np.clip(sin(rotation) / sin(pv_slope),
                                                   a_min=-1, a_max=1))

            azimuth_difference = np.where(abs(rotation) < (pi / 2),
                                  azimuth_difference,
                                  -azimuth_difference + np.sign(rotation) * pi)

            # handle pv_slope=0 case:
            azimuth_difference = np.where(sin(pv_slope) != 0, azimuth_difference, (pi / 2))

            pv_azimuth = (axis_azimuth + azimuth_difference) % (2*pi)

            cosincidence = cos(pv_slope) * sin(sun_alt) + sin(pv_slope) * cos(sun_alt) * cos(sun_azi - pv_azimuth)

        elif tracking == "vertical":  # vertical tracking, surface azimuth = sun_azi
            cosincidence = sin(pv_slope) * cos(sun_alt) + cos(
                pv_slope
            ) * sin(sun_alt)
        elif tracking == "dual":  # both vertical and horizontal tracking
            cosincidence = np.float64(1.0)
            pv_slope = np.deg2rad(90) - sun_alt
        else:
            assert False, (
                    "Values describing tracking system must be None for no tracking,"
                    + "'horizontal' for 1-axis horizontal tracking,"
                    + "tilted_horizontal' for 1-axis horizontal tracking of tilted panle,"
                    + "vertical' for 1-axis vertical tracking, or 'dual' for 2-axis tracking"
            )

        # fixup incidence angle: if the panel is badly oriented and the sun shines
        # on the back of the panel (incidence angle > 90degree), the irradiation
        # would be negative instead of 0; this is prevented here.
        cosincidence = cosincidence.clip(min=0)

        return cosincidence, pv_slope
    
    sun_alt = ds['solar_altitude']
    sun_azi = ds['solar_azimuth']

    cosincidence, pv_slope = pv_angles(sun_alt, sun_azi, pv_slope, pv_azimuth, tracking)

    def irradiance(direct, diffuse, albedo, cosincidence, pv_slope, sun_alt):
        k = cosincidence / sin(sun_alt)
        cos_slope = cos(pv_slope)

        influx = direct + diffuse
        direct_t = k * direct
        diffuse_t = (1.0 + cos_slope) / 2.0 * diffuse + albedo * influx * ((1.0 - cos_slope) / 2.0)
        total_t = direct_t.fillna(0.0) + diffuse_t.fillna(0.0)

        cap_alt = sun_alt < deg2rad(altitude_threshold)
        total_t = total_t.where(~(cap_alt | (direct + diffuse <= 0.01)), 0)
        
        return total_t

    influx_toa = ds['influx_toa']
    influx_direct = ds['influx_direct']
    influx_diffuse = ds['influx_diffuse']
    
    def clip(influx, influx_max):
        return influx.clip(min=0, max=influx_max.transpose(*influx.dims).data)

    direct = clip(influx_direct, influx_toa)
    diffuse = clip(influx_diffuse, influx_toa - influx_direct)
    albedo = ds['albedo']
    
    total_t = irradiance(direct, diffuse, albedo, cosincidence, pv_slope, sun_alt)

    #account for backside of bifacial panel
    '''Source: Durusoy, B., Ozden, T. & Akinoglu, B.G. Solar irradiation on the rear surface of bifacial solar modules: a modeling approach.     Sci Rep 10, 13300 (2020). https://doi.org/10.1038/s41598-020-70235-3'''
    if bifaciality > 0:
        pv_slope_back = deg2rad(180)-pv_slope
        pv_azimuth_back = pv_azimuth + deg2rad(180)

        if tracking == None:
            cosincidence_back, pv_slope_back = pv_angles(sun_alt, sun_azi, pv_slope_back, pv_azimuth_back, tracking)
        else:
            cosincidence_back = 0 #assuming that the sun would never directly hit the back of a tracked panel
            
        irradiance_back = irradiance(direct, diffuse, albedo, cosincidence_back, pv_slope_back, sun_alt)
        total_t = total_t + bifaciality * irradiance_back
        
    with open(f'./solarpanel/{solar_panel}.yaml', "r") as f:
        pc = yaml.safe_load(f)

    def _power_huld(irradiance, t_amb, pc):
        """
        AC power per capacity predicted by Huld model, based on W/m2 irradiance.

        Maximum power point tracking is assumed.

        [1] Huld, T. et al., 2010. Mapping the performance of PV modules,
            effects of module type and data averaging. Solar Energy, 84(2),
            p.324-338. DOI: 10.1016/j.solener.2009.12.002
        """

        # normalized module temperature
        T_ = (pc["c_temp_amb"] * t_amb + pc["c_temp_irrad"] * irradiance) - pc["r_tmod"]

        # normalized irradiance
        G_ = irradiance / pc["r_irradiance"]

        log_G_ = np.log(G_.where(G_ > 0))
        # NB: np.log without base implies base e or ln
        eff = (
                1
                + pc["k_1"] * log_G_
                + pc["k_2"] * (log_G_) ** 2
                + T_ * (pc["k_3"] + pc["k_4"] * log_G_ + pc["k_5"] * log_G_ ** 2)
                + pc["k_6"] * (T_ ** 2)
        )

        eff = eff.fillna(0.0).clip(min=0)

        da = G_ * eff * pc.get("inverter_efficiency", 1.0)
        da.attrs["units"] = "kWh/kWp"
        da = da.rename("capacity_factor")

        return da

    pv_panel = _power_huld(total_t, ds['temperature'], pc)

    return pv_panel


def pv_capacity_factors(
        cutout,
        coords,
        solar_panel,
        tracking=None,
        bifaciality = 0.,
        pv_slope=36.7,
        pv_azimuth=180,
        altitude_threshold=1.0,
        delete_vars=0,
        timeframe=None,
        filename=None,
        write_raw_data=False,
        output_dir='output/',
        tech_label='pv',
        optimal_tilt=False,
        return_categories=False,
        pv_cf_max=PV_CF_MAX
):
    # pv_cf_max: cap of the written (and returned) regional series, see PV_CF_MAX;
    # None = uncapped. The inf/avg/opt split uses the uncapped per-cell values.
    start = timeit.timeit()

    if optimal_tilt and tracking is None:
        # Per-cell optimal fixed tilt/azimuth instead of one value for all sites
        # (a (y, x) array that broadcasts through the irradiance math at no cost).
        tilt_deg, azi_deg = _optimal_orientation(cutout.data.y)
        pv_slope = deg2rad(tilt_deg)
        pv_azimuth = deg2rad(azi_deg)
    else:
        pv_slope = deg2rad(pv_slope)
        pv_azimuth = deg2rad(pv_azimuth)

    pv_panel = _pv_capacity_factor(cutout.data, solar_panel, pv_slope, pv_azimuth,
                                   tracking=tracking, bifaciality=bifaciality,
                                   altitude_threshold=altitude_threshold)

    pv_df = pv_panel.to_dataframe().reset_index()

    pv_df = pd.merge(pv_df, coords, on=['x', 'y'])
    pv_df = pv_df[['time', 'coords', 'capacity_factor', 'region']]
    pv_df['capacity_factor'] = round(pv_df['capacity_factor'], 4)

    if tracking ==None:

        df_inf, df_avg, df_opt = pivot_and_categorize(pv_df, tech='pv', timeframe=timeframe, filename=filename,
                                                      write_raw_data=write_raw_data,output_dir=output_dir,
                                                      out_tech=tech_label, pv_cf_max=pv_cf_max)

        if return_categories:
            # per-site inf/avg/opt label, for colouring usable-site maps
            return df_inf, df_avg, df_opt, _site_categories(pv_df)
        if delete_vars == 0:
            return df_inf, df_avg, df_opt
        else:
            del df_inf, df_avg, df_opt, df_pvt

    else:
        df_tracking = pivot_and_categorize(pv_df, tech=tracking, timeframe=timeframe, filename=filename, write_raw_data=write_raw_data,output_dir=output_dir,
                                           pv_cf_max=pv_cf_max)
    
        if delete_vars == 0:
            return df_tracking
        else:
            del df_tracking, df_pvt

    end = timeit.timeit()
    return print(end - start)


# Rooftop PV segments: {segment: [orientation, ...]}. A segment's CF is the
# weight-averaged CF of its orientations. Orientations are equator-relative so the
# same spec works in either hemisphere:
#   tilt    : degrees, or "optimal" (per-cell latitude rule, see _optimal_orientation)
#   azimuth : "equator" (per cell), "pole", "east", "west", or degrees clockwise
#             from north (90 = east, 180 = south, 270 = west)
#   weight  : relative share of that orientation within the segment
# Residential roofs face whichever way the house does; commercial roofs are mostly
# flat, so racks can face the equator at the optimal tilt.
ROOFTOP_SEGMENTS = {
    "residential": [
        {"tilt": 20, "azimuth": "equator", "weight": 0.5},
        {"tilt": 20, "azimuth": "east", "weight": 0.25},
        {"tilt": 20, "azimuth": "west", "weight": 0.25},
    ],
    "commercial": [
        {"tilt": "optimal", "azimuth": "equator", "weight": 1.0},
    ],
}

_NAMED_AZIMUTHS = {"east": 90.0, "west": 270.0}


def _orientation_deg(orientation, lat):
    """(tilt, azimuth) in degrees for one rooftop orientation spec; scalars or
    per-cell DataArrays when they depend on latitude."""
    opt_tilt, eq_azi = _optimal_orientation(lat)
    tilt = orientation["tilt"]
    azi = orientation["azimuth"]
    tilt_deg = opt_tilt if tilt == "optimal" else float(tilt)
    if azi == "equator":
        azi_deg = eq_azi
    elif azi == "pole":
        azi_deg = (eq_azi + 180.0) % 360.0
    elif azi in _NAMED_AZIMUTHS:
        azi_deg = _NAMED_AZIMUTHS[azi]
    else:
        azi_deg = float(azi)
    return tilt_deg, azi_deg


def pv_rooftop_capacity_factors(cutout, coords, solar_panel, segments=None,
                                timeframe=None, filename=None, output_dir='output/',
                                area_crs=None, pv_cf_max=PV_CF_MAX):
    """Rooftop PV capacity factors: one (time x region) series per rooftop segment.

    coords are the rooftop cells (e.g. coords_rooftop_usable); each cell is
    weighted by its rooftop area (cell area x 'availability', the built-up share,
    when that column is present), so the regional series follow where the roofs
    are. No inf/avg/opt split: each segment maps to one model technology.
    Each regional series is capped at pv_cf_max (cap_pv_series, see PV_CF_MAX;
    None = uncapped) after rounding, as it is written.
    Writes {output_dir}/{timeframe}_{filename}_pv_rooftop_{segment}.csv and
    returns {segment: DataFrame}.
    """
    segments = segments or ROOFTOP_SEGMENTS
    if coords is None or coords.empty:
        return {seg: pd.DataFrame() for seg in segments}

    # only the rooftop cells' rows/columns of the weather data -> far less compute
    ds = cutout.data
    ds = ds.isel(x=np.flatnonzero(np.isin(ds.x.values, coords["x"].unique())),
                 y=np.flatnonzero(np.isin(ds.y.values, coords["y"].unique())))

    area = (cutout.grid.set_index(["y", "x"])
            .to_crs(area_crs or equal_area_crs(cutout.grid)).area / 1e6).rename("area_km2")
    cols = ["x", "y", "region"] + (["availability"] if "availability" in coords else [])
    w = coords[cols].merge(area.reset_index(), on=["y", "x"], how="left")
    w["w"] = w["area_km2"] * (w["availability"] if "availability" in w else 1.0)

    os.makedirs(output_dir, exist_ok=True)
    out = {}
    for seg, orientations in segments.items():
        cf, wsum = None, 0.0
        for o in orientations:
            tilt_deg, azi_deg = _orientation_deg(o, ds.y)
            part = _pv_capacity_factor(ds, solar_panel, deg2rad(tilt_deg), deg2rad(azi_deg))
            wt = float(o.get("weight", 1.0))
            cf = part * wt if cf is None else cf + part * wt
            wsum += wt
        cf = (cf / wsum).rename("capacity_factor")

        df = cf.to_dataframe().reset_index()[["time", "y", "x", "capacity_factor"]]
        df = df.merge(w[["x", "y", "region", "w"]], on=["x", "y"])
        df["wcf"] = df["capacity_factor"] * df["w"]
        agg = df.groupby(["time", "region"])[["wcf", "w"]].sum()
        series = cap_pv_series((agg["wcf"] / agg["w"]).unstack("region").round(4), pv_cf_max)
        series.to_csv(os.path.join(output_dir, f"{timeframe}_{filename}_pv_rooftop_{seg}.csv"))
        out[seg] = series
    return out


## wind onshore cpacity factors ##
def wind_onshore_capacity_factors(
        cutout,
        coords,
        onshore_turbine='Vestas_V112_3MW',
        delete_vars=0,
        timeframe=None,
        filename=None,
        write_raw_data=False,
        output_dir='output/',
        return_categories=False
):

    start = timeit.timeit()

    wnd100 = cutout.data[['wnd100m', 'roughness']].to_dataframe().reset_index()
    wnd100.drop(columns=['lon', 'lat'], inplace=True)
    wnd100.rename(columns={'wnd100m': 'u100', 'roughness': 'z'}, inplace=True)
    wnd100 = wnd100[(wnd100['x'].isin(coords['x'])) & (wnd100['y'].isin(coords['y']))]

    with open(f'./windturbines/{onshore_turbine}.yaml', "r") as f:
        conf = yaml.safe_load(f)

    turbine = dict(V=np.array(conf["V"]), POW=np.array(conf["POW"]), hub_height=conf["HUB_HEIGHT"],
                   P=np.max(conf["POW"]))
    V, POW, hub_height, P = itemgetter("V", "POW", "hub_height", "P")(turbine)

    wnd100['u'] = wnd100['u100'] * (np.log(hub_height / wnd100['z']) / np.log(100 / wnd100['z']))

    p_curve = pd.DataFrame(data=[V, POW])
    p_curve = p_curve.T
    p_curve.rename(columns={0: 'u', 1: 'P'}, inplace=True)

    wnd100['P'] = np.interp(wnd100['u'], p_curve['u'], p_curve['P'])
    wnd100['capacity_factor'] = round(wnd100['P'] / P, 4)
    wnd100 = wnd100[['time', 'y', 'x', 'capacity_factor']]

    wnd100 = pd.merge(wnd100, coords, on=['x', 'y'])

    wnd100 = wnd100[['time', 'coords', 'capacity_factor', 'region']]
    #wnd100 = wnd100.rename(columns={'iso_a2': 'region'})

    df_inf, df_avg, df_opt = pivot_and_categorize(wnd100, tech='wind_onshore', timeframe=timeframe, filename=filename, write_raw_data=write_raw_data,output_dir=output_dir)

    if return_categories:
        return df_inf, df_avg, df_opt, _site_categories(wnd100)
    if delete_vars == 0:
        return df_inf, df_avg, df_opt
    else:
        del df_inf, df_avg, df_opt, df_pvt

    end = timeit.timeit()
    return print(end - start)

## wind offshore cpacity factors ##
def _offshore_cell_cf(wnd100, offshore_turbine):
    """Per-cell offshore capacity factor: wnd100 has time, y, x, u100 (100 m wind) and
    z (roughness); returns [time, y, x, capacity_factor] (hub-height log law, the
    turbine's power curve, rounded to 4 decimals)."""
    with open(f'./windturbines/{offshore_turbine}.yaml', "r") as f:
        conf = yaml.safe_load(f)

    turbine = dict(V=np.array(conf["V"]), POW=np.array(conf["POW"]), hub_height=conf["HUB_HEIGHT"],
                   P=np.max(conf["POW"]))
    V, POW, hub_height, P = itemgetter("V", "POW", "hub_height", "P")(turbine)

    wnd100['u'] = wnd100['u100'] * (np.log(hub_height / wnd100['z']) / np.log(100 / wnd100['z']))

    p_curve = pd.DataFrame(data=[V, POW])
    p_curve = p_curve.T
    p_curve.rename(columns={0: 'u', 1: 'P'}, inplace=True)

    wnd100['P'] = np.interp(wnd100['u'], p_curve['u'], p_curve['P'])
    wnd100['capacity_factor'] = round(wnd100['P'] / P, 4)
    return wnd100[['time', 'y', 'x', 'capacity_factor']]


def wind_offshore_capacity_factors(
        cutout,
        coords,
        offshore_turbine='Vestas_V112_3MW',
        delete_vars=0,
        timeframe=None,
        filename=None,
        write_raw_data=False,
        output_dir='output/',
        extra_cf=None
):
    """Offshore capacity-factor series per region and depth class (shallow /
    transitional / deep), from the cutout's 100 m wind at the cells of `coords`.

    extra_cf: optional per-cell capacity factors [time, y, x, capacity_factor] of cells
    that this cutout does not hold (run_batch_by_tile with offshore_cross_tile=True:
    a region's cells in another tile's cutout, computed there by _offshore_cell_cf).
    They are appended after this cutout's cells and enter the regional means like them.
    """

    start = timeit.timeit()

    if coords is None or len(coords) == 0:
        # No offshore cells (e.g. every cell is another region's sea, or no usable site):
        # write the three depth-class files with the time index and no region column,
        # so a previous run's files do not survive, instead of failing in the merge.
        empty = pd.DataFrame(index=pd.DatetimeIndex(cutout.data.indexes["time"], name="time"))
        for cat in ("shallow", "transitional", "deep"):
            empty.to_csv(output_dir + '/' + timeframe + '_' + filename + '_wind_offshore_' + cat + '.csv',
                         index=True)
        print("Note: no offshore cells; offshore series written without region columns")
        return (empty.copy(), empty.copy(), empty.copy()) if delete_vars == 0 else None

    wnd100 = cutout.data[['wnd100m', 'roughness']].to_dataframe().reset_index()
    wnd100.drop(columns=['lon', 'lat'], inplace=True)
    wnd100.rename(columns={'wnd100m': 'u100', 'roughness': 'z'}, inplace=True)
    wnd100 = wnd100[(wnd100['x'].isin(coords['x'])) & (wnd100['y'].isin(coords['y']))]
    wnd100 = _offshore_cell_cf(wnd100, offshore_turbine)
    if extra_cf is not None and len(extra_cf):
        wnd100 = pd.concat([wnd100, extra_cf[['time', 'y', 'x', 'capacity_factor']]],
                           ignore_index=True)

    wnd100 = pd.merge(wnd100, coords, on=['x', 'y'])

    wnd100['distance'] = round(wnd100['distance'].astype(float), 1)
    keep = ['time', 'coords', 'capacity_factor', 'distance', 'region']
    if 'depth' in wnd100.columns:
        keep.insert(4, 'depth')
    # calibrated sites (calibrate_offshore_sites) carry their capacity: the regional
    # profile is then the capacity-weighted mean, not the plain mean over cells
    if 'capacity_gw' in wnd100.columns:
        wnd100['weight'] = wnd100['capacity_gw'].astype(float)
        keep.append('weight')
    wnd100 = wnd100[keep]

    df_shallow, df_transitional, df_deep = pivot_and_categorize(wnd100, tech='wind_offshore', timeframe=timeframe, filename=filename,write_raw_data=write_raw_data,output_dir=output_dir)

    if delete_vars == 0:
        return df_shallow, df_transitional, df_deep
    else:
        del df_shallow, df_transitional, df_deep

    end = timeit.timeit()
    print(end - start)
    return


## temperature-dependent timeseries ##
def temperature_timeseries(
        cutout,
        coords,
        delete_vars=0,
        timeframe=None,
        filename=None,
        write_raw_data=False,
        output_dir='output/'
):

    start = timeit.timeit()

    temp = cutout.data['temperature'].to_dataframe().reset_index()
    
    temp.drop(columns=['lon', 'lat'], inplace=True)
    
    temp = temp[(temp['x'].isin(coords['x'])) & (temp['y'].isin(coords['y']))]
    
    vorlauftemp = 55+273.15
    temp['heatpump_cop'] = 1/(vorlauftemp/(vorlauftemp-temp['temperature']))
    
    temp['temperature'] = round(temp['temperature']-273.15,2)
    
    temp = pd.merge(temp, coords, on=['x', 'y'])
    
    temp = temp[['time','coords','temperature','heatpump_cop','region']]
   
    df_temp = pd.pivot_table(temp, values='temperature', index='time', columns='region', aggfunc=np.mean).copy()
    
    df_heatpump_cop = pd.pivot_table(temp, values='heatpump_cop', index='time', columns='region', aggfunc=np.mean).copy()
    
    #Output raw data, if wanted
    if (write_raw_data==True): 
        temp.to_csv(output_dir+'/'+timeframe+'_'+filename+'_temperature_raw.csv', index=True)
    
    df_temp.to_csv(output_dir+'/'+timeframe+'_'+filename+'_temperature.csv', index=True)
    
    temp['heating_demand'] = round((20-temp['temperature']).clip(lower=0),4)
    
    mean_per_region = temp.groupby('region')['heating_demand'].transform('mean')
    
    temp['heating_demand'] = round((temp['heating_demand']/mean_per_region + 0.25) /  1.25,4)
    
    temp['cooling_demand'] = round((temp['temperature']-22).clip(lower=0),4)
    
    df_heating = pd.pivot_table(temp, values='heating_demand', index='time', columns='region', aggfunc=np.mean).copy()
    
    df_cooling = pd.pivot_table(temp, values='cooling_demand', index='time', columns='region', aggfunc=np.mean).copy()
    
    df_heating.to_csv(output_dir+'/'+timeframe+'_'+filename+'_heating.csv', index=True)
    df_cooling.to_csv(output_dir+'/'+timeframe+'_'+filename+'_cooling.csv', index=True)
    
    df_heatpump_cop.to_csv(output_dir+'/'+timeframe+'_'+filename+'_heatpump_cop.csv', index=True)
    
    soil_temp = cutout.data['soil temperature'].to_dataframe().reset_index()
    
    soil_temp.drop(columns=['lon', 'lat'], inplace=True)
    
    soil_temp = soil_temp[(soil_temp['x'].isin(coords['x'])) & (soil_temp['y'].isin(coords['y']))]
    
    vorlauftemp = 55+273.15
    soil_temp['heatpump_cop'] = 1/(vorlauftemp/(vorlauftemp-soil_temp['soil temperature']))
    
    soil_temp['soil temperature'] = round(soil_temp['soil temperature']-273.15,2)
    
    soil_temp = pd.merge(soil_temp, coords, on=['x', 'y'])
    
    soil_temp = soil_temp[['time','coords','soil temperature','heatpump_cop','region']]
    
    df_heatpump_ground_cop = pd.pivot_table(soil_temp, values='heatpump_cop', index='time', columns='region', aggfunc=np.mean).copy()
    
    df_heatpump_ground_cop.to_csv(output_dir+'/'+timeframe+'_'+filename+'_heatpump_ground_cop.csv', index=True)


    if delete_vars == 0:
        return df_heatpump_ground_cop, df_cooling, df_heating, df_heatpump_cop
    else:
        del df_heatpump_ground_cop, df_cooling, df_heating, df_heatpump_cop

    end = timeit.timeit()
    print(end - start)
    return


def create_output_folder(timeframe):
    # output/
    #   {timeframe}/        timeseries {timeframe}_{filename}_{series}.csv
    #     tiles/            per-tile timeseries of a run_batch_by_tile run
    #   coords/, potentials/  year-agnostic results (see output_subdir)
    #   zip_transfer/       create_transfer_zip archives
    current_folder = os.getcwd()
    output_dir = os.path.join(current_folder, 'output', timeframe)

    # Check if the directory exists, if not, create it
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
        print("You successfully created the output folder.")
    else:
        print("The output folder already exists.")
    for kind in ("coords", "potentials"):
        output_subdir(output_dir, kind)

    return output_dir


def output_subdir(output_dir, kind):
    """Folder for year-agnostic results ('coords', 'potentials', 'zip_transfer'),
    next to the timeframe folder: output/2018 -> output/potentials. Created if missing."""
    d = os.path.join(os.path.dirname(os.path.normpath(output_dir)), kind)
    os.makedirs(d, exist_ok=True)
    return d


def plot_country_map(cutout, zoom=False, size=8, zoom_factor_x=5, zoom_factor_y=5):

    # Retrieve the grid cells
    cells = cutout.grid

    # Load natural earth low resolution data
    df = gpd.read_file(shpreader.natural_earth(resolution='110m', category='cultural', name='admin_0_countries'))

    # Create a GeoSeries from the union of the grid cells
    country_bound = gpd.GeoSeries(cells.union_all())

    # Determine the center of the map
    map_center_x, map_center_y = np.mean(country_bound.centroid.x), np.mean(country_bound.centroid.y)

    # Set up the projection with the calculated center
    projection = ccrs.Orthographic(map_center_x, map_center_y)

    # Create the plot
    fig, ax = plt.subplots(subplot_kw={'projection': projection}, figsize=(size, size))

    # Plot the world data
    df.plot(ax=ax, transform=ccrs.PlateCarree())

    # Plot the country boundaries
    country_bound.plot(ax=ax, edgecolor='orange', facecolor='None', transform=ccrs.PlateCarree())

    # Zoom in if requested
    if zoom:
        min_x, min_y, max_x, max_y = country_bound.total_bounds
        ax.set_extent([min_x-zoom_factor_x, max_x+zoom_factor_x, min_y-zoom_factor_y, max_y+zoom_factor_y], crs=ccrs.PlateCarree())

    # Adjust the layout
    fig.tight_layout()

def get_country_geometry(regions, natural_earth_dataset="admin_0_map_units"):

    # Import country mapping from alpha-2 to full name
    country_mapping = pd.read_csv("geodata/config/iso_codes_all.csv", usecols=["name", "alpha-2"], index_col=0, encoding="latin").squeeze("columns").to_dict()

    # Rename regions list
    regions_name_en = [country_mapping.get(code, 'Unknown') for code in regions]

    # Use natural earth data for region polygon selection
    shpfilename = shpreader.natural_earth(resolution="10m", category="cultural", name=natural_earth_dataset)
    reader = shpreader.Reader(shpfilename)

    # Create a dictionary with NAME_EN and ADMIN keys for each record
    country_geometries = {r.attributes["NAME_EN"]: r.geometry for r in reader.records()}
    admin_geometries = {r.attributes["ADMIN"]: r.geometry for r in reader.records()}

    geometries = {}

    # Get polygons of the selected regions
    if len(regions[0]) > 2 and regions[0] != "CN-TW":
        print("full_names")
        for region in regions:
            if region in country_geometries:
                geometries[region] = country_geometries[region]
            elif region in admin_geometries:
                geometries[region] = admin_geometries[region]
            else:
                geometries[region] = None

        # Create the GeoSeries using the matched geometries
        country = gpd.GeoSeries(geometries, crs="epsg:4326")
    else:
        for region in regions_name_en:
            if region in country_geometries:
                geometries[region] = country_geometries[region]
            elif region in admin_geometries:
                geometries[region] = admin_geometries[region]
            else:
                geometries[region] = None

        # Create the GeoSeries using the matched geometries
        country = gpd.GeoSeries(geometries, crs="epsg:4326")
    if country.isnull().any():
        raise Exception("Something went wrong: The country geometry could not be created. Please check your region codes and the regions mapping. Otherwise, you can also use full country names by using the argument 'use_full_names=True'")
    return country

# ---------------------------------------------------------------------------
# Persistent ERA5 download cache (atlite monkeypatch)
# ---------------------------------------------------------------------------
# atlite 0.6.1 downloads every ERA5 chunk into a throwaway temp dir and deletes it,
# so any interrupted or failed prepare() re-downloads everything from the CDS. We
# replace atlite's per-chunk download (atlite.datasets.era5.retrieve_data) with a
# version that stores each downloaded chunk in a persistent cache keyed by its
# exact CDS request, and reuses it on the next run. Intermediate files therefore
# live in ERA5_CACHE_DIR (pointed at <folder>/era5_cache by get_cutout) and
# survive crashes, so a re-run only redoes the local merge + write, not downloads.
import cdsapi
import hashlib
import json
from contextlib import nullcontext
from atlite.datasets import era5 as _era5

ERA5_CACHE_DIR = os.path.join("cutouts", "era5_cache")


def _retrieve_data_cached(product, chunks=None, tmpdir=None, lock=None, **updates):
    """Drop-in replacement for atlite.datasets.era5.retrieve_data with an on-disk
    cache. Downloads a CDS chunk only if it is not already cached; otherwise reads
    the cached file. Cached files persist in ERA5_CACHE_DIR across runs."""
    request = {"product_type": ["reanalysis"], "download_format": "unarchived"}
    request.update(updates)
    assert {"year", "month", "variable"}.issubset(request), (
        "Need to specify at least 'variable', 'year' and 'month'"
    )

    data_format = request.get("data_format", "grib")
    suffix = f".{data_format}"
    key = hashlib.md5(
        json.dumps({"product": product, "request": request},
                   sort_keys=True, default=str).encode()
    ).hexdigest()
    os.makedirs(ERA5_CACHE_DIR, exist_ok=True)
    cache_file = os.path.join(ERA5_CACHE_DIR, key + suffix)

    timestr = f"{request['year']}-{request['month']}"
    varstr = ", ".join(np.atleast_1d(request["variable"]))

    if os.path.exists(cache_file) and os.path.getsize(cache_file) > 0:
        _era5.logger.info(f"CDS: reusing cached download for {varstr} ({timestr})")
    else:
        client = cdsapi.Client(info_callback=_era5.logger.debug,
                               debug=logging.DEBUG >= logging.root.level)
        result = client.retrieve(product, request)
        with (lock if lock is not None else nullcontext()):
            _era5.logger.info(f"CDS: downloading {varstr} ({timestr})")
            part = cache_file + ".part"
            result.download(part)
            os.replace(part, cache_file)  # only a complete download becomes cache

    # Open from the cache. Pass a non-None tmpdir so atlite does NOT attach a
    # finalizer that would delete our persistent cache file when the dataset closes.
    keepdir = tmpdir if tmpdir is not None else ERA5_CACHE_DIR
    if data_format == "grib":
        return _era5.open_with_grib_conventions(cache_file, chunks=chunks, tmpdir=keepdir)
    return xr.open_dataset(cache_file, chunks=_era5.sanitize_chunks(chunks))


# Apply the patch once, on import.
if getattr(_era5.retrieve_data, "__name__", "") != "_retrieve_data_cached":
    _era5.retrieve_data = _retrieve_data_cached


# ERA5 variables this tool prepares (height, wind, influx, temperature features).
# Used to estimate the total number of downloaded data points.
_CUTOUT_VARS = ('height', 'wnd100m', 'roughness', 'influx_toa', 'influx_direct',
                'influx_diffuse', 'albedo', 'solar_altitude', 'solar_azimuth',
                'temperature', 'soil temperature')


def _determine_cutout_bounds(regions=None, geo_file=None, cutout_north_west=None,
                             cutout_south_east=None,
                             natural_earth_dataset="admin_0_map_units"):
    """Return the (minx, miny, maxx, maxy) lon/lat bounds the cutout will span.

    Same precedence as get_cutout: explicit NW/SE corners win, else a region
    geojson, else country ISO codes (region/country sources buffered by 1 degree).
    """
    if bool(cutout_north_west) and bool(cutout_south_east):
        nw, se = cutout_north_west, cutout_south_east  # (lat, lon) each
        return (nw[1], se[0], se[1], nw[0])

    shapes = _as_gdf(geo_file) if geo_file is not None else None
    if shapes is not None and ("region" in shapes.columns) and ("iso_a2" not in shapes.columns):
        return tuple(shapes.to_crs("EPSG:4326").union_all().buffer(1.0).bounds)
    elif regions:
        return tuple(get_country_geometry(regions=regions, natural_earth_dataset=natural_earth_dataset).buffer(1.0).union_all().bounds)
    else:
        raise Exception("get_cutout: provide cutout_north_west/south_east coordinates, a geo_file with region polygons, or a list of country ISO codes in 'regions'")


def _report_cutout_size(bounds, timeframe, dx, dy, n_vars=len(_CUTOUT_VARS)):
    """Print and return the expected cutout grid size for the given bounds.

    Uses atlite's own get_coords so the cell/time counts match what prepare()
    will build exactly (global np.arange grid sliced inclusively by bounds,
    hourly time axis sliced by timeframe).
    """
    minx, miny, maxx, maxy = bounds
    coords = atlite_get_coords(x=slice(minx, maxx), y=slice(miny, maxy),
                               time=timeframe, dx=dx, dy=dy)
    nx, ny, nt = coords.sizes["x"], coords.sizes["y"], coords.sizes["time"]
    n_cells = nx * ny
    cell_hours = n_cells * nt          # data points per variable
    total = cell_hours * n_vars        # across all prepared variables
    raw_bytes = total * 4              # float32, uncompressed (rough upper bound)
    raw_gb = raw_bytes / 1e9
    raw_str = f"{raw_gb:.2f} GB" if raw_gb >= 1 else f"{raw_bytes / 1e6:.1f} MB"

    print("Expected cutout size:")
    print(f"  bounds (lon/lat) : [{minx:.2f}, {maxx:.2f}] x [{miny:.2f}, {maxy:.2f}]")
    print(f"  grid             : {nx} x {ny} = {n_cells:,} cells  (dx={dx}, dy={dy})")
    print(f"  time steps       : {nt:,} hourly  ({timeframe})")
    print(f"  points/variable  : {cell_hours:,}")
    print(f"  total points     : {total:,}  (x{n_vars} variables)")
    print(f"  uncompressed     : ~{raw_str} float32 (on-disk .nc is far smaller, compressed)")
    return {"nx": nx, "ny": ny, "n_cells": n_cells, "n_time": nt,
            "points_per_var": cell_hours, "total_points": total,
            "raw_gb": raw_gb}


def estimate_cutout_size(timeframe, regions=None, geo_file=None,
                         cutout_north_west=None, cutout_south_east=None,
                         dx=0.25, dy=0.25,
                         natural_earth_dataset="admin_0_map_units"):
    """Pre-compute how big a cutout will be BEFORE downloading anything.

    Accepts the same region/coordinate/resolution arguments as get_cutout and
    prints the grid dimensions, number of cells, hourly time steps and total
    data points. Returns a dict with the same numbers.
    """
    bounds = _determine_cutout_bounds(regions=regions, geo_file=geo_file,
                                      cutout_north_west=cutout_north_west,
                                      cutout_south_east=cutout_south_east,
                                      natural_earth_dataset=natural_earth_dataset)
    return _report_cutout_size(bounds, timeframe, dx, dy)


def _cutout_has_data(ds, var="temperature"):
    """True if the cutout actually holds data, not just variable definitions.

    A write that froze/was killed before its data chunks were flushed (e.g. an
    antivirus lock during the HDF5 close) leaves a file with the right variables
    and dimensions but all-NaN fill values. Checking the variable names is not
    enough, so sample one timestep of a variable that is never legitimately NaN
    (2 m temperature) and require at least one finite value.
    """
    if var not in ds.data_vars:
        var = next(iter(ds.data_vars), None)
        if var is None:
            return False
    sample = ds[var].isel(time=0).values
    return bool(np.isfinite(sample).any())


def get_cutout(filename, timeframe, module="era5", regions=None, geo_file=None, cutout_north_west=None, cutout_south_east=None, dx=0.25, dy=0.25, folder="cutouts/", natural_earth_dataset="admin_0_map_units"):
    dir = folder+filename+"_"+timeframe+"_"+str(int(dx*100))+"_"+str(int(dy*100))
    print(dir)

    # Store ERA5 chunk downloads in a persistent cache next to the cutouts, so an
    # interrupted/failed run reuses them instead of re-downloading from the CDS
    # (see the _retrieve_data_cached monkeypatch above).
    global ERA5_CACHE_DIR
    ERA5_CACHE_DIR = os.path.join(folder, "era5_cache")
    os.makedirs(ERA5_CACHE_DIR, exist_ok=True)

    # Reuse an existing cutout if it already holds every variable this tool needs.
    required_vars = {'height', 'wnd100m', 'roughness', 'influx_toa', 'influx_direct',
                     'influx_diffuse', 'albedo', 'solar_altitude', 'solar_azimuth',
                     'temperature', 'soil temperature'}
    if os.path.exists(dir + '.nc'):
        cutout = atlite.Cutout(path=dir)
        if required_vars.issubset(set(cutout.data.data_vars)) and _cutout_has_data(cutout.data):
            print("Cutout already prepared with required variables; skipping prepare().")
            return cutout
        # Incomplete or corrupt (missing vars, or all-NaN from a frozen write).
        # Must delete it: atlite would otherwise see prepared_features set and skip
        # the download, handing back the same NaN data. Close handle first (Windows).
        print("Existing cutout is incomplete/corrupt (all-NaN or missing vars); deleting and rebuilding.")
        cutout.data.close()
        del cutout
        gc.collect()
        os.remove(dir + '.nc')

    # Bounds from explicit corners, a region geojson, or country ISO codes (same
    # precedence for the explicit-coords and bounds paths; get_coords sorts so the
    # resulting grid is identical either way).
    bounds = _determine_cutout_bounds(regions=regions, geo_file=geo_file,
                                      cutout_north_west=cutout_north_west,
                                      cutout_south_east=cutout_south_east,
                                      natural_earth_dataset=natural_earth_dataset)

    # Report expected grid size before downloading anything.
    _report_cutout_size(bounds, timeframe, dx, dy)

    cutout = atlite.Cutout(path=dir,
                           module=module,
                           bounds=bounds,
                           dx=dx,
                           dy=dy,
                           time=timeframe)

    cutout.prepare(['height', 'wind', 'influx', 'temperature'])
    return cutout



def gis_get_country_geometry(regions=None,admin=None,cutout=None):
    if admin == 0:

        shapefile = get_country_geometry(regions=regions)
        country_mapping = pd.read_csv("geodata/config/iso_codes_all.csv", usecols=["name", "alpha-2"], index_col=0, encoding="latin").squeeze("columns").to_dict()
        regions_name_en = [country_mapping.get(code, 'Unknown') for code in regions]

        shapes = shapefile[shapefile.index.isin(regions_name_en)]
    
    elif admin == 1:
        #admin 1

        admin1_geodata = "geodata/regions/natural_earth_world_admin1.geojson"
        shapefile_admin1_geodata = gpd.read_file(admin1_geodata)   

        country_mapping = pd.read_csv("geodata/config/iso_codes_all.csv", usecols=["name", "alpha-2"], index_col=0, encoding="latin").squeeze("columns").to_dict()
        regions_name_en = [country_mapping.get(code, 'Unknown') for code in regions] 
        
        # Use natural earth data for region polygon selection
        shpfilename = shpreader.natural_earth(resolution="10m", category="cultural", name="admin_0_map_units")
        reader = shpreader.Reader(shpfilename)
        # Collect records into a list of dictionaries with geometry and attributes
        records = []

        for r in reader.records():
            name_en = r.attributes["NAME_EN"]
            administration = r.attributes["ADMIN"]
            geometry = r.geometry

            # Add region to the list only if it's in the specified regions
            if name_en in regions_name_en:
                records.append({
                    "NAME_EN": name_en,
                    "ADMIN": administration,
                    "geometry": geometry})
        
        # Convert the list of records to a GeoDataFrame
        gdf = gpd.GeoDataFrame(records)

        filtered_shapefile = shapefile_admin1_geodata[shapefile_admin1_geodata.iso_a2.isin(regions)].set_index("iso_3166_2")
        shapes = gpd.overlay(filtered_shapefile,gdf,how='intersection')
        
    bounds = shapes.union_all().buffer(1).bounds
    plt.rc("figure", figsize=[10, 7])
    fig, ax = plt.subplots()
    shapes.plot(ax=ax)
    cutout.grid.plot(ax=ax, edgecolor="grey", color="None")

    return shapes,regions_name_en

from contextlib import contextmanager


@contextmanager
def _quiet_rasterio(verbose=False):
    """Silence rasterio/GDAL WARNING spam during raster masking unless verbose.

    atlite's availability calc emits one 'Value -128 ... changed to -128' GDAL
    warning per region/tile (harmless nodata note), which clogs the log. Raise the
    rasterio logger to ERROR while inside this block; restore it afterwards. Pass
    verbose=True to keep the warnings.
    """
    logger = logging.getLogger("rasterio")
    prev = logger.level
    if not verbose:
        logger.setLevel(logging.ERROR)
    try:
        yield
    finally:
        logger.setLevel(prev)


def calculate_and_plot_available_area(admin=None,cutout=None,shapes=None,regions_name_en=None,excluder=None,verbose=False,color=None):
    gp = shapes.loc[shapes.index].geometry.to_crs(excluder.crs)
    excluder.open_files()
    with _quiet_rasterio(verbose):
        masked, transform = excluder.compute_shape_availability(gp)

        fig, ax = plt.subplots()
        excluder.plot_shape_availability(gp)

        AvailablityMatrix = cutout.availabilitymatrix(shapes, excluder)

    # atlite names the shape dimension after the shapes index name (e.g. 'region'),
    # falling back to 'dim_0' when unnamed. Read it from the result so plotting works
    # for any region set / workflow rather than assuming 'dim_0'.
    shape_dim = AvailablityMatrix.dims[0]
    _cmap = _availability_cmap(color)

    if admin == 1:
        fg = AvailablityMatrix.plot(row=shape_dim, col_wrap=3, cmap=_cmap)
        fg.set_titles("{value}")
        for i, c in enumerate(shapes.index):
            shapes.plot(ax=fg.axs.flatten()[i], edgecolor="k", color="None")
    else:
        for c in AvailablityMatrix[shape_dim].values:
            fig, ax = plt.subplots()
            AvailablityMatrix.sel({shape_dim: c}).plot(cmap=_cmap)
            shapes.loc[[c]].plot(ax=ax, edgecolor="k", color="None")
            cutout.grid.plot(ax=ax, color="None", edgecolor="grey", ls=":")

    return AvailablityMatrix

def calculate_and_plot_available_rooftops(admin=None,cutout=None,shapes=None,regions_name_en=None,cities=None,verbose=False,color=None):
    rooftops = shapes.loc[shapes.index].geometry.to_crs(cities.crs)
    cities.open_files()
    with _quiet_rasterio(verbose):
        masked, transform = cities.compute_shape_availability(rooftops)

        fig, ax = plt.subplots()
        cities.plot_shape_availability(rooftops)

        AvailabilityMatrix_Rooftop = cutout.availabilitymatrix(shapes, cities)

    shape_dim = AvailabilityMatrix_Rooftop.dims[0]
    _cmap = _availability_cmap(color)

    if admin == 1:
        fg = AvailabilityMatrix_Rooftop.plot(row=shape_dim, col_wrap=3, cmap=_cmap)
        fg.set_titles("{value}")
        for i, c in enumerate(shapes.index):
            shapes.plot(ax=fg.axs.flatten()[i], edgecolor="k", color="None")
    else:
        for c in AvailabilityMatrix_Rooftop[shape_dim].values:
            fig, ax = plt.subplots()
            AvailabilityMatrix_Rooftop.sel({shape_dim: c}).plot(cmap=_cmap)
            shapes.loc[[c]].plot(ax=ax, edgecolor="k", color="None")
            cutout.grid.plot(ax=ax, color="None", edgecolor="grey", ls=":")

    return AvailabilityMatrix_Rooftop

def _availability_cmap(color=None):
    """Colormap for availability maps. None -> 'Greens'; a named matplotlib
    colormap is used as-is; a single colour (e.g. hex '#004664') builds a
    white->colour ramp so low availability stays white."""
    if color is None:
        return "Greens"
    if color in plt.colormaps():
        return color
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("avail", ["white", color])


# ---------------------------------------------------------------------------
# Map helpers: saving, per-region availability maps
# ---------------------------------------------------------------------------

# file-name kind of each availability map, keyed by the label used in its title
_AVAIL_KINDS = {"Land (PV)": "land_availability_pv",
                "Land (wind)": "land_availability_wind",
                "Rooftop area": "rooftop_availability"}


def save_figure(fig, path, dpi=150):
    """Save a matplotlib figure as PNG (white background, tight bounding box).

    Creates the parent folder. `fig` may also be an Axes (its figure is saved).
    Returns the path.
    """
    fig = getattr(fig, "figure", fig)
    folder = os.path.dirname(os.path.abspath(path))
    os.makedirs(folder, exist_ok=True)
    fig.savefig(path, dpi=dpi, facecolor="white", bbox_inches="tight")
    return path


def _colorbar_beside(fig, ax, mappable, size=0.03, pad_inch=0.1):
    """Colour bar right of the map box as drawn. geopandas locks the aspect of a
    lon/lat axis (1/cos(lat)), which shrinks the box inside its slot; a colour bar
    from make_axes_locatable then floats at the slot edge. Call after the limits."""
    ax.apply_aspect()
    pos = ax.get_position()
    cax = fig.add_axes([pos.x1 + pad_inch / fig.get_figwidth(), pos.y0,
                        pos.width * size, pos.height])
    fig.colorbar(mappable, cax=cax)
    return cax


def figure_name(kind, scope=None, ext=".png"):
    """File name of a saved map: '<kind>.png' or '<kind>__<scope>.png'."""
    return f"{kind}__{scope}{ext}" if scope else f"{kind}{ext}"


def _as_gdf(src, layer=None):
    """A GeoDataFrame passed through unchanged, else the vector file read from disk."""
    if isinstance(src, gpd.GeoDataFrame):
        return src
    return gpd.read_file(src, layer=layer) if layer else gpd.read_file(src)


def _area_weighted_availability(arr, area_da):
    """Headline availability of a (y, x) map, as in the stitched map titles: the
    area-weighted mean over the cells with availability > 0."""
    covered = arr > 0
    w = area_da.where(covered)
    denom = float(w.sum())
    return float((arr.where(covered) * w).sum() / denom) if denom > 0 else 0.0


def _cell_area_km2(like, cutout=None, area_crs=None):
    """Cell areas (km2) on the (y, x) grid of `like`, in an equal-area CRS.

    With a cutout: its grid, exactly as the stitched maps of
    calculate_potentials_per_region do. Without one: cell boxes built from the
    coordinates of `like` (same boxes atlite builds: centre +- half the spacing).
    """
    if cutout is not None:
        area_ser = (cutout.grid.set_index(["y", "x"])
                    .to_crs(area_crs or equal_area_crs(cutout.grid)).area / 1e6)
        return area_ser.rename("area").to_xarray().reindex(y=like.y, x=like.x)
    from shapely.geometry import box
    xs, ys = np.asarray(like.x.values, float), np.asarray(like.y.values, float)
    dx = float(np.median(np.abs(np.diff(xs)))) if len(xs) > 1 else 0.25
    dy = float(np.median(np.abs(np.diff(ys)))) if len(ys) > 1 else 0.25
    xx, yy = np.meshgrid(xs, ys)
    cells = gpd.GeoSeries([box(x - dx / 2, y - dy / 2, x + dx / 2, y + dy / 2)
                           for x, y in zip(xx.ravel(), yy.ravel())], crs="EPSG:4326")
    area = cells.to_crs(area_crs or equal_area_crs(cells)).area.values / 1e6
    return xr.DataArray(area.reshape(len(ys), len(xs)), coords={"y": ys, "x": xs},
                        dims=("y", "x"), name="area")


def plot_region_availability(availability, region, shapes, label="Land (PV)",
                             cutout=None, area=None, area_crs=None, color=None,
                             plot_cols=3, plot_size=3, pad_cells=1, max_aspect=1.5,
                             save_path=None):
    """Availability map of ONE region, in the style of the stitched maps of
    calculate_potentials_per_region (same colour map, colour bar and title form).

    availability : that region's availability, xr.DataArray (y, x) - or the atlite
                   matrix (shape, y, x), summed over the shape dimension. NOT the
                   stitched map of several regions (its border cells would mix).
    region       : region code; used in the title and to pick its polygon.
    shapes       : region polygons, indexed by region (get_region_shapes) or with a
                   'region' column. The region is outlined in black, the other
                   polygons in the frame in grey.
    label        : 'Land (PV)', 'Land (wind)' or 'Rooftop area'.
    cutout / area / area_crs : cell areas for the area-weighted headline; `area` is a
                   ready (y, x) km2 DataArray, else computed from the cutout grid,
                   else from the coordinates of `availability`.
    pad_cells    : frame = region bounds +- this many cells.
    max_aspect   : caps figure height / width for tall regions.
    save_path    : optional PNG path (save_figure).

    Title: '<label> availability, <region>: x%' with x = area-weighted mean over the
    region's cells with availability > 0 (the definition of the stitched titles).
    Returns the Axes.
    """
    arr = availability
    if arr.ndim == 3:
        arr = arr.sum(arr.dims[0])
    shp = shapes.to_crs("EPSG:4326")
    if "region" in shp.columns and region not in shp.index:
        shp = shp.set_index("region")
    own = shp.loc[[region]]

    xs, ys = arr.x.values, arr.y.values
    dx = float(np.median(np.abs(np.diff(xs)))) if len(xs) > 1 else 0.25
    dy = float(np.median(np.abs(np.diff(ys)))) if len(ys) > 1 else 0.25
    minx, miny, maxx, maxy = own.total_bounds
    x0, x1 = minx - pad_cells * dx, maxx + pad_cells * dx
    y0, y1 = miny - pad_cells * dy, maxy + pad_cells * dy
    crop = arr.isel(x=np.where((xs >= x0) & (xs <= x1))[0],
                    y=np.where((ys >= y0) & (ys <= y1))[0])
    if area is None:
        area = _cell_area_km2(arr, cutout=cutout, area_crs=area_crs)
    avg = _area_weighted_availability(arr, area.reindex(y=arr.y, x=arr.x))

    xext = float(crop.x.max() - crop.x.min()) if crop.sizes["x"] > 1 else dx
    yext = float(crop.y.max() - crop.y.min()) if crop.sizes["y"] > 1 else dy
    width = plot_size * plot_cols
    height = max(2.0, width * (yext / xext if xext else 1.0))
    if height > max_aspect * width:
        height = max_aspect * width
        width = max(2.0, height * xext / yext)
    fig, ax = plt.subplots(figsize=(width, height))
    im = crop.plot(ax=ax, cmap=_availability_cmap(color), add_colorbar=False)
    others = shp.drop(index=[region]).cx[x0:x1, y0:y1]
    if len(others):
        others.boundary.plot(ax=ax, edgecolor="grey", linewidth=0.4)
    own.boundary.plot(ax=ax, edgecolor="k", linewidth=0.5)
    ax.set_xlim(float(crop.x.min()) - dx / 2, float(crop.x.max()) + dx / 2)
    ax.set_ylim(float(crop.y.min()) - dy / 2, float(crop.y.max()) + dy / 2)
    ax.set_title(f"{label} availability, {region}: {avg * 100:.1f}%")
    _colorbar_beside(fig, ax, im)
    if save_path:
        save_figure(fig, save_path)
    return ax


def equal_area_crs(shapes):
    """Region-agnostic equal-area CRS: a Lambert Azimuthal Equal-Area projection
    centred on the data, so areas are correct for any region on Earth without
    hardcoding a national CRS. Accepts a GeoDataFrame/GeoSeries.
    """
    geom = shapes.to_crs("EPSG:4326").union_all()
    c = geom.centroid
    return (f"+proj=laea +lat_0={c.y:.6f} +lon_0={c.x:.6f} "
            "+x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")


# Utility-scale PV capacity density on eligible land (MW/km2), from Risch et al. 2022,
# "Potentials of Renewable Energy Sources in Germany and the Influence of Land Use
# Datasets", Energies 15, 5536, Eq. 3: ground coverage 0.5 x construction factor 0.72 /
# 4.55 m2/kW module area (22 % efficiency) = 79.2 MW/km2. https://doi.org/10.3390/en15155536
PV_CAP_PER_SQKM = 79.2


def _region_share(value, regions):
    """A land share (pv/wind_percent_land_available) per row: a scalar for every region,
    or a dict {region: share} with an optional "default" for regions not listed."""
    if not isinstance(value, dict):
        return value
    regions = pd.Series(regions).astype(str)
    missing = sorted(set(regions) - set(value)) if "default" not in value else []
    if missing:
        raise ValueError(f"land share dict has no entry (and no 'default') for regions {missing}")
    return regions.map(lambda r: value.get(r, value.get("default"))).astype(float).values


def calculate_capacity_potentials(cutout=None,coords_onshore=None,AvailabilityMatrix=None,AvailabilityMatrix_Rooftop=None,AvailabilityMatrix_Wind=None,pv_cap_per_sqkm=PV_CAP_PER_SQKM,pv_percent_land_available=0.03,wind_cap_per_sqkm=27,wind_percent_land_available=0.03,rooftop_cap_per_sqkm=100,rooftop_percent_area_available=0.2,area_crs=None,rooftop_shares=None):
    # rooftop_shares: optional split of the rooftop potential into 'Rooftop Capacity
    # {segment} [GW]' columns, matching the segments of pv_rooftop_capacity_factors.
    # Either one {segment: share} for all regions, or {region: {segment: share}}
    # (see load_rooftop_shares). Shares sum to 1 per region.
    area = cutout.grid.set_index(["y", "x"]).to_crs(area_crs or equal_area_crs(cutout.grid)).area / 1e6
    area.name = "Area [km²]"
    # The availability matrix is indexed by (shape, y, x); collapse to one value per
    # (y, x) cell. Keep only y/x/value so the matrix's own shape-dimension column
    # (named after the shapes index, e.g. 'region') does not collide with the
    # 'region' column from coords_onshore on the merge below.
    availability_df = (AvailabilityMatrix.to_dataframe(name="availability")
                       .groupby(["y", "x"])["availability"].sum().reset_index())
    availability_rooftop_df = (AvailabilityMatrix_Rooftop.to_dataframe(name="availability rooftop")
                               .groupby(["y", "x"])["availability rooftop"].sum().reset_index())
    # Wind can use a separate availability matrix (e.g. extra exclusions for onshore
    # wind only). If none is given, wind reuses the PV/land availability.
    if AvailabilityMatrix_Wind is not None:
        availability_wind_df = (AvailabilityMatrix_Wind.to_dataframe(name="availability wind")
                                .groupby(["y", "x"])["availability wind"].sum().reset_index())
    else:
        availability_wind_df = availability_df.rename(columns={"availability": "availability wind"})
    merged_df = availability_df.merge(coords_onshore, on=['y', 'x'], how='inner')
    merged_df = merged_df.merge(availability_rooftop_df, on=['y', 'x'], how='inner')
    merged_df = merged_df.merge(availability_wind_df, on=['y', 'x'], how='inner')
    merged_df = merged_df.merge(area, on=['y', 'x'], how='inner')

    # a share may be one value or {region: share, "default": share} (_region_share)
    pv_percent_land_available = _region_share(pv_percent_land_available, merged_df["region"])
    wind_percent_land_available = _region_share(wind_percent_land_available, merged_df["region"])
    merged_df["Suitable Area PV [km²]"] = merged_df["Area [km²]"] * merged_df["availability"] * pv_percent_land_available
    merged_df["Suitable Area Wind [km²]"] = merged_df["Area [km²]"] * merged_df["availability wind"] * wind_percent_land_available
    merged_df["Suitable Area Rooftops [km²]"] = merged_df["Area [km²]"] * merged_df["availability rooftop"] * rooftop_percent_area_available
    merged_df["PV Capacity [GW]"] = merged_df["Area [km²]"] * merged_df["availability"] * pv_cap_per_sqkm * pv_percent_land_available / 1000
    merged_df["Wind Capacity [GW]"] = merged_df["Area [km²]"] * merged_df["availability wind"] * wind_cap_per_sqkm * wind_percent_land_available / 1000
    merged_df["Rooftop Capacity [GW]"] = merged_df["Area [km²]"] * merged_df["availability rooftop"] * rooftop_cap_per_sqkm * rooftop_percent_area_available / 1000

    output_df = merged_df.groupby("region")[["Area [km²]","Suitable Area PV [km²]","Suitable Area Wind [km²]","Suitable Area Rooftops [km²]","PV Capacity [GW]","Rooftop Capacity [GW]","Wind Capacity [GW]"]].sum().reset_index()

    if rooftop_shares:
        if all(isinstance(v, dict) for v in rooftop_shares.values()):
            table = rooftop_shares
        else:
            table = {r: rooftop_shares for r in output_df["region"]}
        missing = sorted(set(output_df["region"]) - set(table))
        if missing:
            raise ValueError(f"rooftop_shares has no entry for regions {missing}")
        for r in output_df["region"]:
            if abs(sum(table[r].values()) - 1.0) > 1e-6:
                raise ValueError(f"rooftop_shares for {r} must sum to 1, got {table[r]}")
        segments = dict.fromkeys(s for r in output_df["region"] for s in table[r])
        for seg in segments:
            share = output_df["region"].map(lambda r: table[r].get(seg, 0.0))
            output_df[f"Rooftop Capacity {seg} [GW]"] = output_df["Rooftop Capacity [GW]"] * share

    return output_df


ROOFTOP_SHARES_FILE = "geodata/config/rooftop_shares.csv"


def load_rooftop_shares(regions=None, geo_file=None, country=None, country_col=None,
                        shares_file=ROOFTOP_SHARES_FILE):
    """Per-region rooftop segment shares {region: {"residential": r, "commercial": c}}
    from the per-country table built by build_rooftop_shares.py, for the
    `rooftop_shares` argument of the potentials functions.

    Which country each region belongs to:
    - regions as a {region: country code} dict: used as given;
    - country="US": every region gets that one country (sub-national region files);
    - country_col="country_iso3": read from that column of geo_file;
    - otherwise the region codes themselves are the country codes (ISO2/ISO3).
    regions=None or [] means every region in geo_file. Country codes may be ISO2 or
    ISO3. An unknown country is an error rather than a silent default.
    """
    if isinstance(regions, dict):
        mapping = dict(regions)
    else:
        if not regions:
            if geo_file is None:
                raise ValueError("pass regions or geo_file")
            regions = gpd.read_file(geo_file, ignore_geometry=True)["region"].tolist()
        if country is not None:
            mapping = {r: country for r in regions}
        elif country_col is not None:
            g = gpd.read_file(geo_file, ignore_geometry=True)
            lookup = dict(zip(g["region"], g[country_col]))
            mapping = {r: lookup[r] for r in regions}
        else:
            mapping = {r: r for r in regions}

    table = pd.read_csv(shares_file, keep_default_na=False)
    by_code = {}
    for _, row in table.iterrows():
        shares = {"residential": float(row["residential"]), "commercial": float(row["commercial"])}
        by_code[row["iso2"]] = by_code[row["iso3"]] = shares
    unknown = sorted({str(c) for c in mapping.values() if c not in by_code})
    if unknown:
        raise ValueError(f"no rooftop shares for countries {unknown} in {shares_file} "
                         f"(add them to build_rooftop_shares.py and re-run)")
    return {r: by_code[c] for r, c in mapping.items()}


# ---------------------------------------------------------------------------
# Region-agnostic GIS potential helpers
# ---------------------------------------------------------------------------
# These contain no country-specific logic: the regional specifics (region
# polygons, land-cover raster + its class codes, protected-area files, capacity
# densities) are all passed in as arguments, so the same code works for any region.

def get_region_shapes(geo_file, regions=None, region_col="region"):
    """Load onshore region polygons from a geojson.

    Returns (GeoDataFrame indexed by region name, list of region names). 'regions'
    optionally subsets to a list of names; empty/None keeps all. Multi-row regions
    are dissolved to one geometry each. Use this (region workflow) instead of
    gis_get_country_geometry (country/NUTS workflow) so the GIS potentials use the
    same region polygons as the timeseries.
    """
    gdf = gpd.read_file(geo_file)
    if region_col not in gdf.columns:
        raise ValueError(f"geo_file '{geo_file}' has no '{region_col}' column; "
                         "the GIS potentials need a region-polygon geojson.")
    gdf = gdf.dissolve(by=region_col)
    if regions:
        gdf = gdf.loc[gdf.index.intersection(regions)]
    return gdf, list(gdf.index)


def _raster_crs(raster_file):
    """Native CRS of a raster as a string, or None if the raster declares none."""
    import rasterio
    with rasterio.open(raster_file) as src:
        return src.crs.to_string() if src.crs else None


def _safe_nodata(raster_file):
    """A nodata fill value that fits the raster's dtype.

    atlite's add_raster defaults nodata=255, which overflows signed/8-bit rasters
    (e.g. an int8 land-cover map: valid range -128..127) and makes rasterio.mask
    raise 'Cannot convert fill_value 255 to dtype int8'. Use the raster's own
    declared nodata if it has one, else the dtype minimum as a safe sentinel.
    """
    import rasterio
    import numpy as np
    with rasterio.open(raster_file) as src:
        if src.nodata is not None:
            return src.nodata
        dt = np.dtype(src.dtypes[0])
        if np.issubdtype(dt, np.integer):
            return int(np.iinfo(dt).min)
        return float(np.finfo(dt).min)


def make_land_excluder(land_cover_raster, exclude_codes, crs=None, raster_crs=None,
                       raster_nodata=None,
                       protected_files=None, protected_query=None,
                       protected_layer=None, protected_buffer=0,
                       buffered_codes=None, code_buffer=0):
    """Build an excluder for utility-scale PV / onshore wind land availability.

    land_cover_raster : categorical land-cover raster (e.g. NLCD, CORINE).
    exclude_codes     : raster values to mark UNavailable (your strict land list).
    crs               : analysis CRS; defaults to the raster's native CRS (fast,
                        no raster reprojection; national land-cover rasters are
                        usually already equal-area).
    protected_files   : path or list of paths to protected-area vector files.
    protected_query   : pandas query to pre-filter protected areas before excluding
                        (e.g. "GAP_Sts in ['1','2']" for strict protection).
    protected_buffer  : buffer in CRS units (metres) around protected areas.
    buffered_codes    : raster values excluded together with a `code_buffer` (CRS
                        units, metres) around them, e.g. the built-up classes for a
                        setback from settlements. Needs a projected `crs`.
    """
    excluder = ExclusionContainer(crs=crs or raster_crs or _raster_crs(land_cover_raster))
    # raster_crs is passed through for rasters that declare no CRS of their own;
    # nodata is forced to a dtype-safe value (atlite's default 255 overflows int8).
    nodata = raster_nodata if raster_nodata is not None else _safe_nodata(land_cover_raster)
    excluder.add_raster(land_cover_raster, codes=list(exclude_codes), crs=raster_crs, nodata=nodata)
    if buffered_codes and code_buffer:
        excluder.add_raster(land_cover_raster, codes=list(buffered_codes), buffer=code_buffer,
                            crs=raster_crs, nodata=nodata)
    files = protected_files if protected_files is not None else []
    if isinstance(files, (str, os.PathLike, gpd.GeoDataFrame)):
        files = [files]
    for pf in files:
        gdf = _load_vector(pf, layer=protected_layer if not isinstance(pf, gpd.GeoDataFrame) else None,
                           query=protected_query)
        excluder.add_geometry(gdf, buffer=protected_buffer)
        _note_layer(excluder, pf, layer=protected_layer, query=protected_query,
                    buffer=protected_buffer, features=len(gdf))
    return excluder


def _note_layer(excluder, src, **info):
    """Remember where an excluder's vector layer came from (for the run-info sidecar).
    atlite keeps only the geometries; this list changes nothing it computes."""
    if not hasattr(excluder, "fel_vector_sources"):
        excluder.fel_vector_sources = []
    excluder.fel_vector_sources.append(
        {"file": "<GeoDataFrame>" if isinstance(src, gpd.GeoDataFrame) else str(src), **info})


# Session cache for exclusion-layer vector reads. Big sources (PAD-US: 656k
# features, ~50 s per read) get re-read for every excluder build / scenario /
# offshore exclusion; caching the FILTERED result by (path, layer, query) makes
# repeats free while keeping memory bounded (only the subsets are kept).
_VECTOR_CACHE = {}


def _load_vector(src, layer=None, query=None):
    """Read a vector source with an optional pandas query, cached per session.

    src may be a path or an in-memory GeoDataFrame (returned filtered, uncached).
    Call _VECTOR_CACHE.clear() to free memory or pick up changed files.
    """
    if isinstance(src, gpd.GeoDataFrame):
        return src.query(query) if query else src
    key = (str(src), layer, query)
    if key in _VECTOR_CACHE:
        return _VECTOR_CACHE[key]
    gdf = gpd.read_file(src, layer=layer) if layer else gpd.read_file(src)
    if query:
        gdf = gdf.query(query)
    _VECTOR_CACHE[key] = gdf
    return gdf


def ordinance_effective_bans(ordinance_file, hub_height_m, rotor_diameter_m,
                             setback_threshold_m=1000,
                             setback_feature_types=("Structures", "Property Line"),
                             include_prohibitions=True, query=None):
    """Counties whose wind ordinance is a de-facto ban, as exclusion geometries.

    The NREL reVX ordinance layers store setbacks in mixed units (absolute metres,
    or multiples of max-tip height / hub height / rotor diameter). This converts
    every setback in `setback_feature_types` to metres using the given turbine
    dimensions and flags a county as effectively banned when its setback (from
    dwellings/structures or property lines) is >= setback_threshold_m - large
    setbacks leave no buildable land in practice. Optionally unions in the formal
    'Prohibitions' rows. Returns a GeoDataFrame of the affected polygons, ready for
    add_geometry / add_exclusion_layers.

    hub_height_m / rotor_diameter_m: turbine dims (max-tip = hub + rotor/2).
    Region-agnostic; pass any reVX-format ordinance file.
    """
    g = _load_vector(ordinance_file, query=query)
    max_tip = hub_height_m + rotor_diameter_m / 2.0

    def _to_m(row):
        val = pd.to_numeric(pd.Series([row.get("Value")]), errors="coerce").iloc[0]
        if pd.isna(val):
            # fall back to the explicit minimum-setback-distance column if present
            return pd.to_numeric(pd.Series([row.get("Minimum Setback Distance")]),
                                 errors="coerce").iloc[0]
        vt = str(row.get("Value Type", ""))
        if vt == "meters":
            return val
        if vt == "Max-tip Height Multiplier":
            return val * max_tip
        if vt == "Hub-height Multiplier":
            return val * hub_height_m
        if vt == "Rotor-Diameter Multiplier":
            return val * rotor_diameter_m
        return np.nan

    sb = g[g["Feature Type"].isin(list(setback_feature_types))].copy()
    if len(sb):
        sb["setback_m"] = sb.apply(_to_m, axis=1)
        effective = sb[sb["setback_m"] >= setback_threshold_m]
    else:
        effective = g.iloc[0:0]

    parts = [effective]
    if include_prohibitions:
        parts.append(g[g["Feature Type"] == "Prohibitions"])
    out = pd.concat(parts, ignore_index=True)
    return gpd.GeoDataFrame(out, geometry="geometry", crs=g.crs)


def add_exclusion_layers(excluder, layers):
    """Append extra vector exclusion layers to an existing ExclusionContainer.

    Region-agnostic. `layers` is a list of dicts, each describing one no-build
    source with independent layer/query/buffer (unlike make_land_excluder which
    applies one query to all files). Each dict:
        {"file": path | GeoDataFrame,        # required
         "layer": <layer name>,              # optional (gpkg / file-gdb)
         "query": <pandas query str>,        # optional pre-filter
         "buffer": <metres in excluder.crs>} # optional

    Used e.g. to build a wind-only excluder = land excluder + federal land
    (PAD-US Own_Type == 'FED') + counties with a wind ban/moratorium.
    Returns the same excluder (mutated) for chaining.
    """
    for spec in (layers or []):
        gdf = _load_vector(spec["file"], layer=spec.get("layer"), query=spec.get("query"))
        excluder.add_geometry(gdf, buffer=spec.get("buffer", 0))
        _note_layer(excluder, spec["file"], layer=spec.get("layer"), query=spec.get("query"),
                    buffer=spec.get("buffer", 0), features=len(gdf))
    return excluder


def make_rooftop_excluder(land_cover_raster, developed_codes, crs=None, raster_crs=None,
                          raster_nodata=None):
    """Build a rooftop-area proxy excluder: keep ONLY the developed/built-up
    land-cover classes (everything else excluded). developed_codes are your
    land-cover dataset's urban/developed class values.
    """
    excluder = ExclusionContainer(crs=crs or raster_crs or _raster_crs(land_cover_raster))
    nodata = raster_nodata if raster_nodata is not None else _safe_nodata(land_cover_raster)
    excluder.add_raster(land_cover_raster, codes=list(developed_codes), invert=True, crs=raster_crs, nodata=nodata)
    return excluder


def calculate_offshore_potentials(cutout, coords_offshore,
                                  offshore_cap_per_sqkm=5,
                                  offshore_percent_available=0.1,
                                  shallow_max=30, transitional_max=60, floating_max=1000,
                                  area_crs=None):
    """Offshore wind potential per region (and depth class), region-agnostic.

    Reuses the EEZ-clipped, depth-classified offshore cells from get_coords
    (coords_offshore), so by construction only actual offshore zones are counted.
    Cell areas are computed in an equal-area projection.

    offshore_cap_per_sqkm / offshore_percent_available may be a scalar (applied to
    all cells) or a dict keyed by depth_class (e.g. a lower density / availability
    for floating deep water). Depth-class labels are read from the data, so nothing
    is hardcoded.
    """
    area = cutout.grid.set_index(["y", "x"]).to_crs(area_crs or equal_area_crs(cutout.grid)).area / 1e6
    area.name = "Area [km²]"
    df = coords_offshore.merge(area.reset_index(), on=["y", "x"], how="inner")
    # zone cells (offshore_zone_coords): only the zone part of each cell counts
    if "availability" in df.columns:
        df["Area [km²]"] = df["Area [km²]"] * df["availability"]

    # classify each offshore cell by water depth, same scheme as the offshore
    # timeseries (shallow/transitional fixed-bottom, deep floating; drop deeper).
    if "depth" in df.columns:
        df = df[(df["depth"] > 0) & (df["depth"] <= floating_max)].copy()
        df["depth_class"] = pd.cut(df["depth"],
                                   bins=[0, shallow_max, transitional_max, floating_max],
                                   labels=["shallow", "transitional", "deep"])
    else:
        df["depth_class"] = "all"

    def _lookup(value, c):
        return value.get(c, 0) if isinstance(value, dict) else value

    classes = df["depth_class"].astype(str)
    df["_cap"] = [ _lookup(offshore_cap_per_sqkm, c) for c in classes ]
    df["_pct"] = [ _lookup(offshore_percent_available, c) for c in classes ]

    if "capacity_gw" in df.columns:
        # calibrated sites (calibrate_offshore_sites) carry their own capacity
        df["Offshore Wind Capacity [GW]"] = df["capacity_gw"].astype(float)
        df["Suitable Area Offshore [km²]"] = df["capacity_gw"] * 1000 / df["_cap"]
    else:
        df["Suitable Area Offshore [km²]"] = df["Area [km²]"] * df["_pct"]
        df["Offshore Wind Capacity [GW]"] = df["Area [km²]"] * df["_cap"] * df["_pct"] / 1000

    return df.groupby(["region", "depth_class"], observed=True)[
        ["Area [km²]", "Suitable Area Offshore [km²]", "Offshore Wind Capacity [GW]"]
    ].sum().reset_index()


def _split_capacity_by_category(coords_cat, cutout, cap_per_sqkm, percent_available,
                                tech_label, area_crs=None):
    """Split an onshore capacity into inf/avg/opt categories per region.

    coords_cat : usable coords with columns x, y, region, availability, category
                 (the inf/avg/opt site-quality label, from the q30/q70 CF split).
    Returns a wide DataFrame indexed by region with columns
    '{tech_label} {cat} [GW]' for cat in inf/avg/opt plus '{tech_label} Total [GW]'.
    Capacity per cell = cell_area * availability * cap_per_sqkm * percent_available
    / 1000, then summed per region x category. Reuses the categories already
    computed for the usable coords, so no extra capacity-factor run is needed.
    """
    if coords_cat is None or coords_cat.empty or "category" not in coords_cat.columns:
        return None
    area = (cutout.grid.set_index(["y", "x"])
            .to_crs(area_crs or equal_area_crs(cutout.grid)).area / 1e6).rename("area_km2")
    df = coords_cat.merge(area.reset_index(), on=["y", "x"], how="left")
    df["cap_gw"] = (df["area_km2"] * df["availability"]
                    * cap_per_sqkm * _region_share(percent_available, df["region"]) / 1000)
    wide = df.pivot_table(index="region", columns="category", values="cap_gw",
                          aggfunc="sum", observed=True)
    # keep a consistent inf/avg/opt column order where present
    order = [c for c in ["inf", "avg", "opt"] if c in wide.columns]
    wide = wide[order] if order else wide
    wide.columns = [f"{tech_label} {c} [GW]" for c in wide.columns]
    wide[f"{tech_label} Total [GW]"] = wide.sum(axis=1)
    return wide


def _tool_commit():
    """(commit hash, uncommitted changes in the tool folder) of this functions.py's git
    checkout; (None, None) when git or the repository is not available, or when this
    functions.py is not tracked there (a copy inside another repository)."""
    import subprocess
    tool_dir = os.path.dirname(os.path.abspath(__file__))
    try:
        subprocess.run(["git", "ls-files", "--error-unmatch", os.path.basename(__file__)],
                       cwd=tool_dir, capture_output=True, text=True, check=True)
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=tool_dir, capture_output=True,
                                text=True, check=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "."], cwd=tool_dir,
                                    capture_output=True, text=True).stdout.strip())
    except (OSError, subprocess.CalledProcessError):
        commit, dirty = None, None
    return commit, dirty


def _jsonable(v):
    """Plain JSON value for run-info fields (paths, numpy scalars, CRS objects ...)."""
    if v is None or isinstance(v, (bool, int, float, str)):
        return v
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, set)):
        return [_jsonable(x) for x in v]
    if isinstance(v, (gpd.GeoDataFrame, gpd.GeoSeries)):
        return f"<{type(v).__name__}, {len(v)} features>"
    return str(v)


def _excluder_info(excluder):
    """Rasters (file, codes, buffer, invert) and vector layers of an ExclusionContainer."""
    if excluder is None:
        return None
    return {"crs": str(excluder.crs), "res": _jsonable(getattr(excluder, "res", None)),
            "rasters": [{"raster": str(getattr(r["raster"], "name", r["raster"])),  # path, or opened dataset
                         "codes": _jsonable(r["codes"]),
                         "buffer": _jsonable(r["buffer"]), "invert": bool(r["invert"])}
                        for r in excluder.rasters],
            "vectors": [{"features": len(g["geometry"]), "buffer": _jsonable(g["buffer"]),
                         "invert": bool(g["invert"])} for g in excluder.geometries],
            "vector_sources": _jsonable(getattr(excluder, "fel_vector_sources", []))}


def _cutout_period(cutout):
    """Weather period of a cutout: first/last timestamp, number of steps, file."""
    t = pd.to_datetime(cutout.data["time"].values)
    return {"cutout": str(getattr(cutout, "path", getattr(cutout, "name", ""))),
            "time_first": str(t.min()) if len(t) else None,
            "time_last": str(t.max()) if len(t) else None, "time_steps": int(len(t)),
            "dx": _jsonable(getattr(cutout, "dx", None)), "dy": _jsonable(getattr(cutout, "dy", None))}


def _targets_source(targets):
    """File (and hub) an offshore_targets dict was read from (load_offshore_targets),
    else None: a hand-written dict has no file."""
    return getattr(targets, "source", None)


def _calibration_info(summary, table):
    """Per-region offshore calibration (calibrate_offshore_sites' summary) for the
    run-info sidecar; None when the run sized no offshore sites to targets/zones."""
    if summary is None or len(summary) == 0:
        return None
    rows = summary.astype(object).where(summary.notna(), None).to_dict("records")
    for r in rows:      # a table read back from CSV turns '2050' into 2050
        if r.get("target_basis") is not None:
            r["target_basis"] = str(r["target_basis"])
    return {"table": table, "regions": rows}


def _write_run_info(path, info):
    """Write a run-info sidecar (JSON) next to a potentials table."""
    import json
    import hashlib
    from datetime import datetime, timezone
    commit, dirty = _tool_commit()
    with open(os.path.abspath(__file__), "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    head = {"created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "tool": "GENeSYS-MOD GIS & Timeseries Tool (functions.py)",
            "tool_commit": commit, "tool_uncommitted_changes": dirty,
            "functions_py_sha256": sha}
    with open(path, "w", encoding="utf-8") as f:
        json.dump(_jsonable({**head, **info}), f, indent=2, ensure_ascii=False)
    return path


def _intersect_cells(maps_yx, region, shapes, cutout, area_crs=None):
    """Cells of one region under onshore_cell_rule="intersect".

    maps_yx : (y, x) availability maps of the region (PV land, wind land, rooftop),
              each the eligible share of the whole cell that lies inside the polygon.
    A cell counts when any of them is > 0. Returns (coords frame with the columns of
    coords_onshore: x, y, coords, region; area of those cells inside the region
    polygon in km2, in the same equal-area CRS as the potentials).
    """
    anyelig = None
    for m in maps_yx:
        pos = m > 0
        anyelig = pos if anyelig is None else (anyelig | pos)
    cells = anyelig.to_dataframe(name="_e").reset_index()
    cells = cells.loc[cells["_e"], ["x", "y"]].reset_index(drop=True)
    cells["coords"] = cells["y"].astype(str) + ", " + cells["x"].astype(str)
    cells["region"] = region
    if cells.empty:
        return cells, 0.0
    crs = area_crs or equal_area_crs(cutout.grid)
    grid = cutout.grid.merge(cells[["x", "y"]], on=["x", "y"], how="inner").to_crs(crs)
    poly = shapes.to_crs(crs).union_all()
    inside_km2 = float(grid.geometry.intersection(poly).area.sum() / 1e6)
    return cells[["x", "y", "coords", "region"]], inside_km2


def calculate_potentials_per_region(cutout, geo_file, coords_onshore,
                                    excluder, cities, wind_excluder=None,
                                    regions=None, region_col="region",
                                    pv_cap_per_sqkm=PV_CAP_PER_SQKM, pv_percent_land_available=0.03,
                                    wind_cap_per_sqkm=27, wind_percent_land_available=0.03,
                                    rooftop_cap_per_sqkm=100, rooftop_percent_area_available=0.2,
                                    coords_offshore=None, usable_threshold=0.01,
                                    usable_threshold_rooftop=None, usable_round_to=2,
                                    offshore_cap_per_sqkm=5,
                                    offshore_percent_available=0.1,
                                    offshore_exclude_files=None, offshore_exclude_layer=None,
                                    offshore_exclude_query=None, offshore_exclude_buffer=0,
                                    area_crs=None, output_dir="output/", filename="",
                                    plot=True, plot_cols=3, plot_size=3, verbose=False,
                                    color=None, matrix_cache=None,
                                    add_category=True, pv_solar_panel=None, wind_turbine=None,
                                    pv_slope=36.7, pv_azimuth=180, optimal_tilt=False,
                                    rooftop_shares=None, potentials_dir=None, coords_dir=None,
                                    return_wind_coords=False,
                                    offshore_zone_coords=None, offshore_targets=None,
                                    offshore_zone_percent_available=1.0,
                                    offshore_headroom=2.0, plot_regions=False,
                                    fig_dir=None, fig_scope=None, close_figures=False,
                                    maps_out=None, run_info=None, write_run_info=True,
                                    onshore_cell_rule="centre", offshore_grid=None,
                                    pv_cf_max=PV_CF_MAX):
    """Memory-safe per-region GIS potentials with a stitched availability map.

    Processes one region at a time so atlite only ever rasterizes the land-cover
    raster over a single region's bounding box, not the whole multi-region extent
    (the part that blows up RAM at 30 m for a continent). Region-agnostic: regions,
    polygons and exclusion layers are all supplied by the caller.

    For each region it computes the land (PV/wind) and rooftop availability
    matrices, derives the capacity potentials, writes a per-region availability
    CSV, and accumulates the result into a single combined (y, x) map. Because the
    region polygons are disjoint, the per-region matrices are summed cell-by-cell
    into one stitched map covering all processed regions.

    Returns (combined_potentials_df, stitched_availability, stitched_rooftop,
             coords_onshore_usable, coords_rooftop_usable, coords_offshore_usable):
    - combined_potentials_df : capacity potentials for every region (one table).
    - stitched_availability  : xr.DataArray (y, x) land availability across regions.
    - stitched_rooftop       : xr.DataArray (y, x) rooftop availability across regions.
    - coords_onshore_usable  : onshore land coords (all regions) with availability
                               >= usable_threshold, for the PV / onshore-wind CF
                               timeseries.
    - coords_rooftop_usable  : coords with rooftop (developed) area and its
                               'availability' share, for pv_rooftop_capacity_factors.
    - coords_offshore_usable : buildable offshore coords (depth-classed) if
                               coords_offshore was passed, else None.
    return_wind_coords=True appends a 7th item, coords_wind_usable: the usable sites
    for onshore wind (from wind_excluder, else the PV land set). Use it for the wind
    timeseries whenever PV and wind have different excluders.

    Potentials are written to `potentials_dir` and usable coords to `coords_dir`;
    both default to the year-agnostic folders next to output_dir (output_subdir).
    The offshore columns of the combined table use the usable offshore sites
    (depth AND offshore exclusions), like the onshore columns.

    Offshore zones and targets: with `offshore_zone_coords` (offshore_zone_coords
    output for designated zones) and/or `offshore_targets` (load_offshore_targets),
    the usable offshore sites are sized per region by calibrate_offshore_sites:
    zones first, the rest on EEZ cells, totalling the 2050 target or
    `offshore_headroom` x the latest target / zone capacity. Zone cells get the depth
    filter but not the offshore exclusions (they are designated areas). The per-region
    result is written to {filename}_offshore_calibration.csv in potentials_dir.

    Maps (all optional; none of them changes a number):
    - plot_regions=True also draws one availability map PER REGION (PV land, wind
      land when wind_excluder is given, rooftop) with plot_region_availability,
      titled '<label> availability, <region>: x%'. Independent of `plot`.
    - fig_dir: folder; every map drawn here is also saved as PNG (dpi 150, white,
      tight): '<kind>.png' / '<kind>__<fig_scope>.png' for the stitched maps and
      '<kind>__<region>.png' per region, kind = land_availability_pv,
      land_availability_wind, rooftop_availability.
    - close_figures=True closes each figure after saving (batch runs).
    - maps_out: a dict, filled with the (y, x) arrays: 'land', 'wind' (= 'land'
      without wind_excluder), 'rooftop' (stitched) and 'regions' = {region:
      {'land', 'wind', 'rooftop'}} (per region), e.g. to redraw maps later.

    Run record: with write_run_info (default True) a sidecar
    '{filename}_potentials_run_info.json' is written next to the combined table: tool
    commit, the cutout's weather period (the inf/avg/opt split comes from its capacity
    factors), panel, turbine, densities, thresholds, excluder layers, offshore settings
    and the offshore sizing: zone cells (and the zones file when offshore_zone_coords
    came from offshore_zone_coords), the targets and their file (load_offshore_targets),
    headroom, and per region the calibration rule / target / zone / EEZ figures of
    {filename}_offshore_calibration.csv. `run_info` (dict) is added as is, e.g.
    {"timeframe": timeframe}. Nothing else changes.

    onshore_cell_rule: which cutout cells count for a region onshore (PV, onshore wind,
    rooftop; potentials and the usable coords, hence the usable series).
    - "centre" (default, as before): the cells of coords_onshore, i.e. whose centre
      lies inside the region polygon. A coarse grid then loses land in cells whose
      centre is outside (Singapore at 0.1 deg: 6 of the cells that touch it).
    - "intersect": every cell whose eligible area inside the region polygon is > 0
      in the PV, wind or rooftop availability matrix of that region. The area counted
      is only the part inside the polygon (the availability matrix of one region
      already holds just that part), so a border cell shared with a neighbour is
      split, never counted twice. 'Area [km²]' is then the area of those cells
      inside the polygon. coords_onshore is not used for the cell set (heat and
      full-area series built from it elsewhere keep the centre rule). Offshore is
      not affected (offshore cells and their calibration are as with "centre").

    offshore_grid: optional cell grid (GeoDataFrame x, y, geometry in EPSG:4326, like
    cutout.grid) for the offshore sites when they include cells this cutout does not
    hold (run_batch_by_tile with offshore_cross_tile=True); the offshore calibration
    and the offshore potentials take the cell areas from it. Default: cutout.grid.

    pv_cf_max (default PV_CF_MAX = 1.0): the cap of the PV series, recorded in the
    run-info sidecar as 'pv_cf_max'. This function writes no series; pass the same value
    to pv_capacity_factors / pv_rooftop_capacity_factors (run_batch_by_tile does).
    """
    if onshore_cell_rule not in ("centre", "intersect"):
        raise ValueError(f"onshore_cell_rule must be 'centre' or 'intersect', got {onshore_cell_rule!r}")
    shapes_all, names = get_region_shapes(geo_file, regions, region_col=region_col)
    region_maps = {}            # per-region (y, x) maps, only kept when asked for
    os.makedirs(output_dir, exist_ok=True)
    potentials_dir = potentials_dir or output_subdir(output_dir, "potentials")
    coords_dir = coords_dir or output_subdir(output_dir, "coords")
    os.makedirs(potentials_dir, exist_ok=True)
    os.makedirs(coords_dir, exist_ok=True)

    stitch_land = None      # running (y, x) sum across regions (PV land)
    stitch_wind = None      # running (y, x) sum across regions (wind land)
    stitch_roof = None
    per_region_tables = []
    usable_onshore_parts = []   # usable PV land coords accumulated across regions
    usable_wind_parts = []      # usable wind land coords accumulated across regions
    usable_rooftop_parts = []   # usable rooftop coords accumulated across regions

    for name in names:
        print(f"Processing region: {name}")
        shapes = shapes_all.loc[[name]]

        # one-region availability; atlite crops the raster to this region's bounds.
        # 'land' is the PV/shared land matrix; 'wind' uses a separate excluder when
        # given (e.g. extra exclusions that apply to onshore wind only, like federal
        # land or county wind bans), else it falls back to the same land matrix.
        # matrix_cache (an externally supplied dict) reuses land/roof matrices across
        # repeated calls with the same excluder/cities - e.g. scenario sweeps where
        # only the wind excluder changes - skipping their recomputation entirely.
        with _quiet_rasterio(verbose):
            if matrix_cache is not None and (name, "land") in matrix_cache:
                land = matrix_cache[(name, "land")]
                roof = matrix_cache[(name, "roof")]
            else:
                land = cutout.availabilitymatrix(shapes, excluder, disable_progressbar=True)
                roof = cutout.availabilitymatrix(shapes, cities, disable_progressbar=True)
                if matrix_cache is not None:
                    matrix_cache[(name, "land")] = land
                    matrix_cache[(name, "roof")] = roof
            wind = (cutout.availabilitymatrix(shapes, wind_excluder, disable_progressbar=True)
                    if wind_excluder is not None else land)

        # drop the singleton shape dimension -> (y, x) map for this region
        shape_dim = land.dims[0]
        land_yx = land.sum(shape_dim)
        wind_yx = wind.sum(shape_dim)
        roof_yx = roof.sum(shape_dim)
        stitch_land = land_yx if stitch_land is None else stitch_land + land_yx
        stitch_wind = wind_yx if stitch_wind is None else stitch_wind + wind_yx
        stitch_roof = roof_yx if stitch_roof is None else stitch_roof + roof_yx
        if plot_regions or maps_out is not None:
            region_maps[name] = {"land": land_yx, "wind": wind_yx, "rooftop": roof_yx}

        # capacity potentials for just this region (reuses the existing function).
        # PV uses 'land', wind uses 'wind' (may differ); rooftop uses 'roof'.
        if onshore_cell_rule == "intersect":
            coords_region, inside_km2 = _intersect_cells(
                (land_yx, wind_yx, roof_yx), name, shapes, cutout, area_crs)
        else:
            coords_region = coords_onshore[coords_onshore["region"] == name]
        if not coords_region.empty:
            region_df = calculate_capacity_potentials(
                cutout=cutout, coords_onshore=coords_region,
                AvailabilityMatrix=land, AvailabilityMatrix_Rooftop=roof,
                AvailabilityMatrix_Wind=wind,
                pv_cap_per_sqkm=pv_cap_per_sqkm, pv_percent_land_available=pv_percent_land_available,
                wind_cap_per_sqkm=wind_cap_per_sqkm, wind_percent_land_available=wind_percent_land_available,
                rooftop_cap_per_sqkm=rooftop_cap_per_sqkm, rooftop_percent_area_available=rooftop_percent_area_available,
                area_crs=area_crs, rooftop_shares=rooftop_shares)
            if onshore_cell_rule == "intersect":
                region_df["Area [km²]"] = inside_km2
            region_df.to_csv(os.path.join(potentials_dir, f"{filename}_potentials_{name}.csv"), index=False)
            per_region_tables.append(region_df)

            # usable sites for this region (cells with developable area), for the
            # capacity-factor timeseries on usable locations only. PV land, wind land
            # (own excluder), and rooftop each get their own usable set.
            roof_thresh = (usable_threshold_rooftop if usable_threshold_rooftop
                           is not None else usable_threshold)
            usable_onshore_parts.append(
                usable_onshore_coords(land, coords_region, threshold=usable_threshold,
                                      round_to=usable_round_to))
            usable_wind_parts.append(
                usable_onshore_coords(wind, coords_region, threshold=usable_threshold,
                                      round_to=usable_round_to))
            usable_rooftop_parts.append(
                usable_onshore_coords(roof, coords_region, threshold=roof_thresh,
                                      round_to=usable_round_to))

        # free the per-region full matrices before the next region
        del land, roof, land_yx, roof_yx
        if wind_excluder is not None:
            del wind, wind_yx
        gc.collect()

    combined = (pd.concat(per_region_tables, ignore_index=True)
                if per_region_tables else pd.DataFrame())

    # Buildable offshore sites: depth-classed cells minus the offshore exclusions
    # (e.g. marine protected areas). 'category' = depth_class, its natural site class.
    coords_offshore_usable = None
    has_zones = offshore_zone_coords is not None and len(offshore_zone_coords) > 0
    # cell areas of the offshore sites: this cutout's grid, or a grid that also holds
    # cells of other cutouts (only .grid is used by the two offshore functions below)
    _off_cutout = (cutout if offshore_grid is None
                   else type("_OffshoreGrid", (), {"grid": offshore_grid})())
    _calib = None
    calib_csv = os.path.join(potentials_dir, f"{filename}_offshore_calibration.csv")
    if os.path.exists(calib_csv):
        os.remove(calib_csv)          # never leave a previous run's table behind
    if coords_offshore is not None or has_zones:
        if coords_offshore is not None and len(coords_offshore):
            coords_offshore_usable = usable_offshore_coords(
                coords_offshore, exclude_files=offshore_exclude_files,
                exclude_layer=offshore_exclude_layer, exclude_query=offshore_exclude_query,
                exclude_buffer=offshore_exclude_buffer)
        if has_zones or offshore_targets:
            zones_usable = usable_offshore_coords(offshore_zone_coords) if has_zones else None
            coords_offshore_usable, _calib = calibrate_offshore_sites(
                _off_cutout, coords_offshore_usable, zones_usable, offshore_targets,
                cap_per_sqkm=offshore_cap_per_sqkm, percent_available=offshore_percent_available,
                zone_percent_available=offshore_zone_percent_available,
                headroom=offshore_headroom, area_crs=area_crs)
            _calib.to_csv(calib_csv, index=False)
        if coords_offshore_usable is None:
            coords_offshore_usable = pd.DataFrame(columns=["x", "y", "coords", "region"])
        if "depth_class" in coords_offshore_usable.columns:
            coords_offshore_usable["category"] = coords_offshore_usable["depth_class"]

    # Append offshore wind potential on those usable sites as extra columns (one per
    # depth class) on the combined per-region table, so onshore + offshore live in
    # one file.
    if coords_offshore_usable is not None and not combined.empty:
        _off = calculate_offshore_potentials(
            _off_cutout, coords_offshore_usable,
            offshore_cap_per_sqkm=offshore_cap_per_sqkm,
            offshore_percent_available=offshore_percent_available,
            area_crs=area_crs)
        if not _off.empty:
            _wide = _off.pivot_table(index="region", columns="depth_class",
                                     values="Offshore Wind Capacity [GW]",
                                     aggfunc="sum", observed=True)
            _wide.columns = [f"Offshore Wind {c} [GW]" for c in _wide.columns]
            _wide["Offshore Wind Total [GW]"] = _wide.sum(axis=1)
            combined = combined.merge(_wide.reset_index(), on="region", how="left")

    # NOTE: the combined CSV is written later (after the inf/avg/opt category split is
    # available), so PV and onshore-wind capacities can be broken out per category.

    if plot and stitch_land is not None:
        # cell areas (km²) on the stitched (y, x) grid, in an equal-area projection,
        # so the headline availability is area-weighted (large cells count more).
        area_ser = (cutout.grid.set_index(["y", "x"])
                    .to_crs(area_crs or equal_area_crs(cutout.grid)).area / 1e6)
        area_da = (area_ser.rename("area").to_xarray()
                   .reindex(y=stitch_land.y, x=stitch_land.x))

        # one stitched chart each: the combined availability map of all regions, with
        # region outlines overlaid. Title shows the area-weighted mean availability
        # over covered cells (sum(availability*area) / sum(area)).
        from mpl_toolkits.axes_grid1 import make_axes_locatable
        # colormap: 'color' lets the caller pick the high-availability colour (e.g.
        # a hex like '#004664' -> white->colour ramp), or a named matplotlib colormap.
        _cmap = _availability_cmap(color)
        # size the figure to the data's aspect so a wide, short map does not sit in a
        # square frame (which is what made the default colorbar look oversized).
        xext = float(stitch_land.x.max() - stitch_land.x.min())
        yext = float(stitch_land.y.max() - stitch_land.y.min())
        width = plot_size * plot_cols
        height = max(2.0, width * (yext / xext if xext else 1.0))
        _maps = [("Land (PV)", stitch_land), ("Rooftop area", stitch_roof)]
        if wind_excluder is not None:
            _maps.insert(1, ("Land (wind)", stitch_wind))
        for label, stitched in _maps:
            covered = stitched > 0
            w = area_da.where(covered)
            denom = float(w.sum())
            avg = float((stitched.where(covered) * w).sum() / denom) if denom > 0 else 0.0
            fig, ax = plt.subplots(figsize=(width, height))
            im = stitched.plot(ax=ax, cmap=_cmap, add_colorbar=False)
            shapes_all.boundary.plot(ax=ax, edgecolor="k", linewidth=0.5)
            # colorbar tied to the map axes -> same height as the chart, thin width
            cax = make_axes_locatable(ax).append_axes("right", size="3%", pad=0.1)
            fig.colorbar(im, cax=cax)
            ax.set_title(f"{label} availability: {avg * 100:.1f}%")
            if fig_dir:
                save_figure(fig, os.path.join(fig_dir, figure_name(_AVAIL_KINDS[label], fig_scope)))
                if close_figures:
                    plt.close(fig)

    if plot_regions and region_maps:
        # one map per region and layer, same colours/title form as the stitched maps;
        # cell areas from the same cutout grid and area CRS as the stitched titles
        _first = next(iter(region_maps.values()))["land"]
        _ser = (cutout.grid.set_index(["y", "x"])
                .to_crs(area_crs or equal_area_crs(cutout.grid)).area / 1e6)
        _area = _ser.rename("area").to_xarray().reindex(y=_first.y, x=_first.x)
        _layers = [("Land (PV)", "land"), ("Rooftop area", "rooftop")]
        if wind_excluder is not None:
            _layers.insert(1, ("Land (wind)", "wind"))
        for name, rm in region_maps.items():
            for label, key in _layers:
                _ax = plot_region_availability(
                    rm[key], name, shapes_all, label=label, area=_area, color=color,
                    plot_cols=plot_cols, plot_size=plot_size,
                    save_path=(os.path.join(fig_dir, figure_name(_AVAIL_KINDS[label], name))
                               if fig_dir else None))
                if fig_dir and close_figures:
                    plt.close(_ax.figure)

    if maps_out is not None:
        maps_out.update({"land": stitch_land, "wind": stitch_wind, "rooftop": stitch_roof,
                         "regions": region_maps})

    coords_onshore_usable =(pd.concat(usable_onshore_parts, ignore_index=True)
                             if usable_onshore_parts else coords_onshore.iloc[0:0].copy())
    coords_wind_usable = (pd.concat(usable_wind_parts, ignore_index=True)
                          if usable_wind_parts else coords_onshore.iloc[0:0].copy())
    coords_rooftop_usable = (pd.concat(usable_rooftop_parts, ignore_index=True)
                             if usable_rooftop_parts else coords_onshore.iloc[0:0].copy())

    # Attach a site-quality 'category' (inf/avg/opt) per cell so the usable-coords
    # CSVs carry it for later plotting/analysis. PV land uses the PV capacity factor;
    # wind land uses the onshore-wind capacity factor. Same q30/q70 split as the
    # timeseries. Rooftop has no such split (one tech per rooftop segment). CF
    # outputs go to a temp dir so no extra files are written.
    if add_category and pv_solar_panel is not None and len(coords_onshore_usable):
        import tempfile
        _tmp = tempfile.mkdtemp()
        *_drop, _on_cat = pv_capacity_factors(
            cutout, coords_onshore_usable, pv_solar_panel,
            pv_slope=pv_slope, pv_azimuth=pv_azimuth, optimal_tilt=optimal_tilt,
            timeframe="catcalc", filename="_catcalc", output_dir=_tmp,
            return_categories=True, pv_cf_max=pv_cf_max)
        # by (coords, region): an intersect-rule border cell has a class per region
        coords_onshore_usable = coords_onshore_usable.merge(
            _on_cat[["coords", "region", "category"]], on=["coords", "region"], how="left")
    if add_category and wind_turbine is not None and len(coords_wind_usable):
        import tempfile
        _tmpw = tempfile.mkdtemp()
        *_drop, _wd_cat = wind_onshore_capacity_factors(
            cutout, coords_wind_usable, wind_turbine,
            timeframe="catcalc", filename="_catcalc", output_dir=_tmpw,
            return_categories=True)
        coords_wind_usable = coords_wind_usable.merge(
            _wd_cat[["coords", "region", "category"]], on=["coords", "region"], how="left")

    # Split PV and onshore-wind potential into inf/avg/opt categories (q30/q70 site
    # quality) and append as columns on the combined per-region table. Rooftop is
    # split by segment share instead (rooftop_shares, already in `combined`).
    if not combined.empty and "category" in coords_onshore_usable.columns:
        _pv_split = _split_capacity_by_category(
            coords_onshore_usable, cutout, pv_cap_per_sqkm, pv_percent_land_available,
            "PV Capacity", area_crs=area_crs)
        if _pv_split is not None:
            combined = combined.merge(_pv_split.reset_index(), on="region", how="left")
    # wind uses its own usable set (categories need wind_turbine); the PV land set is
    # only a stand-in when both share one excluder, never when PV excludes more
    _wind_cat_src = (coords_wind_usable if ("category" in coords_wind_usable.columns
                                            or wind_excluder is not None)
                     else coords_onshore_usable)
    if not combined.empty and "category" in _wind_cat_src.columns:
        _wd_split = _split_capacity_by_category(
            _wind_cat_src, cutout, wind_cap_per_sqkm, wind_percent_land_available,
            "Wind Capacity", area_crs=area_crs)
        if _wd_split is not None:
            combined = combined.merge(_wd_split.reset_index(), on="region", how="left")

    combined.to_csv(os.path.join(potentials_dir, f"{filename}_potentials_combined.csv"), index=False)
    if write_run_info:
        _write_run_info(os.path.join(potentials_dir, f"{filename}_potentials_run_info.json"), {
            "filename": filename, "table": f"{filename}_potentials_combined.csv",
            "weather": _cutout_period(cutout),
            "site_quality_split": {
                "pv": bool("category" in coords_onshore_usable.columns),
                "wind": bool("category" in _wind_cat_src.columns),
                "rule": "per region, annual-mean capacity factor of the usable cells over the "
                        "cutout's weather period: <= 30th percentile inf, >= 70th opt, else avg"},
            "geo_file": geo_file, "regions": list(names),
            "pv_solar_panel": pv_solar_panel, "wind_turbine": wind_turbine,
            "pv_slope": pv_slope, "pv_azimuth": pv_azimuth, "optimal_tilt": optimal_tilt,
            "pv_cf_max": pv_cf_max,
            "land": {"pv_cap_per_sqkm": pv_cap_per_sqkm,
                     "pv_percent_land_available": pv_percent_land_available,
                     "wind_cap_per_sqkm": wind_cap_per_sqkm,
                     "wind_percent_land_available": wind_percent_land_available,
                     "rooftop_cap_per_sqkm": rooftop_cap_per_sqkm,
                     "rooftop_percent_area_available": rooftop_percent_area_available,
                     "rooftop_shares": rooftop_shares,
                     "usable_threshold": usable_threshold,
                     "usable_threshold_rooftop": usable_threshold_rooftop,
                     "area_crs": area_crs,
                     "onshore_cell_rule": onshore_cell_rule,
                     "pv_excluder": _excluder_info(excluder),
                     "wind_excluder": (_excluder_info(wind_excluder) if wind_excluder is not None
                                       else "same as pv_excluder"),
                     "rooftop_excluder": _excluder_info(cities)},
            "offshore": None if (coords_offshore is None and not has_zones) else {
                "cells": int(len(coords_offshore)) if coords_offshore is not None else 0,
                "usable_cells": (int(len(coords_offshore_usable))
                                 if coords_offshore_usable is not None else 0),
                "offshore_cap_per_sqkm": offshore_cap_per_sqkm,
                "offshore_percent_available": offshore_percent_available,
                "exclude_files": offshore_exclude_files, "exclude_layer": offshore_exclude_layer,
                "exclude_query": offshore_exclude_query, "exclude_buffer": offshore_exclude_buffer,
                "zones_file": (offshore_zone_coords.attrs.get("zones_file")
                               if has_zones else None),
                "zone_cells": int(len(offshore_zone_coords)) if has_zones else 0,
                "zone_percent_available": offshore_zone_percent_available,
                "targets_file": _targets_source(offshore_targets),
                "targets": offshore_targets,
                "headroom": offshore_headroom,
                "calibration": _calibration_info(
                    _calib, f"{filename}_offshore_calibration.csv")},
            "run_info": run_info or {}})

    coords_onshore_usable.to_csv(
        os.path.join(coords_dir, f"{filename}_coords_onshore_usable.csv"), index=False)
    coords_rooftop_usable.to_csv(
        os.path.join(coords_dir, f"{filename}_coords_rooftop_usable.csv"), index=False)
    # Wind usable coords are written only when wind has its own excluder (else they
    # equal the onshore/PV land set).
    if wind_excluder is not None:
        coords_wind_usable.to_csv(
            os.path.join(coords_dir, f"{filename}_coords_wind_usable.csv"), index=False)
    if coords_offshore_usable is not None:
        coords_offshore_usable.to_csv(
            os.path.join(coords_dir, f"{filename}_coords_offshore_usable.csv"), index=False)

    # Return signature kept at 6 for back-compatibility; the wind usable set (when a
    # separate wind_excluder is used) is written to {filename}_coords_wind_usable.csv
    # and returned as a 7th item with return_wind_coords=True.
    out = (combined, stitch_land, stitch_roof,
           coords_onshore_usable, coords_rooftop_usable, coords_offshore_usable)
    return out + (coords_wind_usable,) if return_wind_coords else out


def _cell_keys(x, y):
    """Lattice keys of cell centres: (x, y) rounded to 1e-6 deg, so the same ERA5 cell
    matches across tile cutouts whose coordinates differ in the last bits."""
    return list(zip(np.round(np.asarray(x, dtype=float), 6),
                    np.round(np.asarray(y, dtype=float), 6)))


def _sea_cells(cutout, gdf_polygons, eez):
    """Cells of a cutout inside the EEZ and outside every region polygon, with the EEZ
    'region' column as 'owner': the sea step of _get_coords_custom, without dropping
    cells of regions outside the run."""
    xy = cutout.data[["x", "y"]].to_dataframe().reset_index()[["x", "y"]]
    return _sea_points(xy, gdf_polygons, eez)


def _sea_points(xy, gdf_polygons, eez):
    """_sea_cells on a frame of cell centres (x, y) instead of a cutout."""
    polys = gdf_polygons.to_crs("EPSG:4326")[["geometry"]].copy()
    polys["_rid"] = range(len(polys))
    pts = gpd.GeoDataFrame(xy, geometry=gpd.points_from_xy(xy["x"], xy["y"]), crs="EPSG:4326")
    minx, miny, maxx, maxy = polys.total_bounds
    ex = eez.total_bounds
    pts = pts.cx[min(minx, ex[0]):max(maxx, ex[2]), min(miny, ex[1]):max(maxy, ex[3])]
    tagged = gpd.sjoin(pts, polys, how="left", predicate="within")
    sea = tagged[tagged["_rid"].isna()][["x", "y", "geometry"]].drop_duplicates(subset=["x", "y"])
    sea = gpd.sjoin(sea, eez[["region", "geometry"]], how="inner",
                    predicate="within").drop_duplicates(subset=["x", "y"])
    return pd.DataFrame({"x": sea["x"].values, "y": sea["y"].values,
                         "owner": sea["region"].values})


def _cat_rows(a, b):
    """Rows of a then b; an empty or missing frame is skipped (concatenating an empty,
    object-typed frame would turn x / y into objects)."""
    a = a if a is not None and len(a) else None
    b = b if b is not None and len(b) else None
    if a is None or b is None:
        return a if b is None else b.reset_index(drop=True)
    return pd.concat([a, b], ignore_index=True)


def _offshore_cells_in_no_cutout(held, dx, dy, gdf_polygons, eez_groups, zone_groups,
                                 bathymetry_files=None, share_col=None, threshold=0.01):
    """Offshore cells of the run's regions that no tile cutout holds (offshore_cross_tile
    can only add a cell some cutout holds; these are lost and recorded here).

    held: lattice keys (_cell_keys) of every tile cutout. eez_groups: [(EEZ frame in
    EPSG:4326 with 'region', regions)]; zone_groups: [(zones source, regions, area CRS)].
    Cells are the points of the cutouts' lattice (one held key + multiples of dx / dy):
    EEZ cells as in _sea_cells (centre in the region's EEZ, on no region polygon), zone
    cells as in offshore_zone_coords (zone area in the cell box / cell area, times
    share_col, >= threshold). Returns {region: {eez_cells, eez_cells_with_depth (inside a
    bathymetry_files grid; the others have no depth to classify), zone_cells,
    zone_cell_equivalents, zone_area_km2}}, or None when the cutouts are not on one
    lattice.
    """
    from shapely.geometry import box
    if not held:
        return {}
    ks = np.array(sorted(held), dtype=float)
    x_ref, y_ref = ks[0]
    fx, fy = (ks[:, 0] - x_ref) / dx, (ks[:, 1] - y_ref) / dy
    if max(np.abs(fx - np.round(fx)).max(), np.abs(fy - np.round(fy)).max()) > 1e-3:
        print("Warning: the tile cutouts are not on one lattice; offshore cells outside "
              "every cutout are not measured")
        return None

    def _lattice(b):
        kx = np.arange(np.floor((b[0] - x_ref) / dx) - 1, np.ceil((b[2] - x_ref) / dx) + 2)
        ky = np.arange(np.floor((b[1] - y_ref) / dy) - 1, np.ceil((b[3] - y_ref) / dy) + 2)
        X, Y = np.meshgrid(x_ref + kx * dx, y_ref + ky * dy)
        X, Y = np.round(X.ravel(), 6), np.round(Y.ravel(), 6)
        free = np.array([k not in held for k in _cell_keys(X, Y)], dtype=bool)
        return pd.DataFrame({"x": X[free], "y": Y[free]})

    res = {}

    def _r(reg):
        return res.setdefault(reg, {"eez_cells": 0, "eez_cells_with_depth": 0,
                                    "zone_cells": 0, "zone_cell_equivalents": 0.0,
                                    "zone_area_km2": 0.0})

    for eez, regs in eez_groups:
        e = eez[eez["region"].isin(regs)]
        if e.empty:
            continue
        sea = _sea_points(_lattice(e.total_bounds), gdf_polygons, e)
        if sea.empty:
            continue
        known = (np.isfinite(_sample_depth(list(bathymetry_files), sea["x"].values,
                                           sea["y"].values))
                 if bathymetry_files else np.zeros(len(sea), dtype=bool))
        for reg, n in sea["owner"].value_counts().items():
            _r(reg)["eez_cells"] += int(n)
            _r(reg)["eez_cells_with_depth"] += int(known[(sea["owner"] == reg).values].sum())

    for zones, regs, crs in zone_groups:
        z = _load_vector(zones)
        z = z[z["region"].isin(regs)].to_crs("EPSG:4326")
        if z.empty:
            continue
        cells = _lattice(z.total_bounds)
        if cells.empty:
            continue
        boxes = gpd.GeoDataFrame(cells, crs="EPSG:4326", geometry=[
            box(x - dx / 2, y - dy / 2, x + dx / 2, y + dy / 2)
            for x, y in zip(cells["x"], cells["y"])]).to_crs(crs)
        zz = z.to_crs(crs)
        zz["_w"] = zz[share_col].astype(float) if share_col else 1.0
        parts = gpd.overlay(boxes, zz[["_w", "region", "geometry"]], how="intersection",
                            keep_geom_type=True)
        if parts.empty:
            continue
        parts["_a"] = parts.area * parts["_w"]
        df = parts.groupby(["x", "y", "region"], as_index=False)["_a"].sum()
        cell_area = boxes.set_index(["x", "y"]).area
        df["availability"] = df["_a"].values / cell_area.loc[list(zip(df["x"], df["y"]))].values
        df = df[df["availability"] >= threshold]
        for reg, sub in df.groupby("region"):
            r = _r(reg)
            r["zone_cells"] += int(len(sub))
            r["zone_cell_equivalents"] = round(r["zone_cell_equivalents"]
                                               + float(sub["availability"].sum()), 4)
            r["zone_area_km2"] = round(r["zone_area_km2"] + float(sub["_a"].sum()) / 1e6, 1)
    return {k: res[k] for k in sorted(res)}


def _cross_tile_offshore(setups, geo_file, timeframe, filename, dx, dy, folder, module,
                         admin, offshore_turbine, share_col=None, with_cf=True):
    """Offshore cells of each tile's regions that lie outside the tile's own cutout
    (run_batch_by_tile with offshore_cross_tile=True).

    setups: one dict per tile in TILES order with tile, codes, nw, se, offshore_file,
    bathymetry_file, zones and area_crs, as the tile loop uses them. Rules:
      1. A cell is a point of the shared ERA5 lattice (_cell_keys). The owner region is
         the EEZ's (or zone's) 'region' column, as in a tile's own run; files without
         that column add nothing.
      2. A tile keeps every cell of its own cutout as before. A cell of one of its
         regions that its cutout does not hold is taken from the first tile in TILES
         order whose cutout holds it, once (EEZ part and zone part from that tile).
      3. Such a cell is built as the tile's own cells are: EEZ cells by centre in the
         EEZ and off every region polygon; zone cells by offshore_zone_coords with the
         owner's onshore cells, area CRS and zones; distance to the owner region's
         onshore cells. Depth (when the owner tile has a bathymetry grid) from the first
         of [holding tile, owner tile, other tiles in TILES order] whose grid contains
         the point; a point in no grid gets NaN and the depth filter drops the cell
         (counted as eez_cells_depth_unknown / zone_cells_depth_unknown). The per-tile
         grids end 0.2-0.5 deg inside the cutout boxes, and a cross cell sits in the
         holding cutout's margin, so an edge node could be tens of km from the cell.
      4. Its capacity factors come from the holding tile's cutout (_offshore_cell_cf),
         its cell geometry from that cutout's grid. The cells are read pointwise; the
         tile path filters a whole-cutout frame, which pandas evaluates with numexpr in
         float64 once it exceeds 1e6 rows, so a value can differ in the 4th decimal
         (baltics 2018 check: 20 of 175,200 cell-hours, by 1e-4).
      5. A cell that no tile cutout holds (a gap between the boxes, e.g. the North Sea
         between british_isles, france_bnl and nordics) cannot be added: there is no
         weather for it. It is measured (_offshore_cells_in_no_cutout), warned and
         returned, so the sidecars record what each region loses.
    Returns (out, missing). out = {owner tile: {"eez", "zones", "grid", "cf", "regions"}}
    for tiles with such cells: frames in the formats of get_coords (EEZ),
    offshore_zone_coords (zones), cutout.grid (x, y, geometry) and [time, y, x,
    capacity_factor]; "regions" counts the cells per region and holding tile. missing =
    _offshore_cells_in_no_cutout's {region: counts} (None if not measurable).
    """
    gdf_polygons = gpd.read_file(geo_file)
    print("\n=== Offshore cells across tiles: pre-pass over the tile cutouts ===")
    keys, onshore = {}, {}
    for st in setups:
        cut = get_cutout(f"{filename}_{st['tile']}", timeframe, module=module,
                         cutout_north_west=st["nw"], cutout_south_east=st["se"],
                         dx=dx, dy=dy, folder=folder)
        keys[st["tile"]] = set(_cell_keys(cut.grid["x"], cut.grid["y"]))
        # onshore cells only (the owner's coast, for the distance of its cells)
        onshore[st["tile"]], _ = get_coords(cut, st["codes"], geo_file, admin=admin,
                                            offshore_file=None)
        cut.data.close()
        del cut

    def _src_key(src):
        return id(src) if isinstance(src, gpd.GeoDataFrame) else str(src)

    eez_cache, zone_bounds = {}, {}
    owners = []
    for st in setups:
        if st["offshore_file"] is None or onshore[st["tile"]].empty:
            continue
        k = _src_key(st["offshore_file"])
        if k not in eez_cache:
            g = _as_gdf(st["offshore_file"]).to_crs("EPSG:4326")
            if "region" not in g.columns:
                print(f"Warning: offshore file {st['offshore_file']} has no 'region' column; "
                      f"its cells are not assigned across tiles")
                g = None
            eez_cache[k] = g
        zb = None
        if st["zones"] is not None:
            z = _load_vector(st["zones"])
            if "region" in z.columns:
                z = z[z["region"].isin(set(onshore[st["tile"]]["region"]))]
                zb = z.to_crs("EPSG:4326").total_bounds if len(z) else None
            else:
                print(f"Warning: zones file {st['zones']} has no 'region' column; "
                      f"its cells are not assigned across tiles")
        zone_bounds[st["tile"]] = zb
        owners.append(st)

    bathy_all = list(dict.fromkeys(st["bathymetry_file"] for st in setups
                                   if st["bathymetry_file"] is not None))
    taken = {ow["tile"]: set() for ow in owners}
    acc = {ow["tile"]: {"eez": [], "zones": [], "grid": [], "cf": [], "regions": {}}
           for ow in owners}
    for hb in setups:
        cut = get_cutout(f"{filename}_{hb['tile']}", timeframe, module=module,
                         cutout_north_west=hb["nw"], cutout_south_east=hb["se"],
                         dx=dx, dy=dy, folder=folder)
        grid = cut.grid
        gx0, gy0, gx1, gy1 = grid.total_bounds
        gkeys = _cell_keys(grid["x"], grid["y"])
        sea_cache = {}
        held = {}            # owner tile -> keys of the cells this holder gives it
        for ow in owners:
            A = ow["tile"]
            if A == hb["tile"]:
                continue
            con_A = onshore[A]
            codes_A = set(con_A["region"])
            excl = keys[A] | taken[A]
            bathy = None
            if ow["bathymetry_file"] is not None:
                bathy = list(dict.fromkeys([b for b in [hb["bathymetry_file"],
                                                        ow["bathymetry_file"]] + bathy_all
                                            if b is not None]))
            # EEZ cells of A's regions in this cutout, outside A's cutout
            e = None
            sk = _src_key(ow["offshore_file"])
            eez = eez_cache.get(sk)
            if eez is not None:
                if sk not in sea_cache:
                    sea_cache[sk] = _sea_cells(cut, gdf_polygons, eez)
                sea = sea_cache[sk]
                m = (sea["owner"].isin(codes_A).values
                     & np.array([k not in excl for k in _cell_keys(sea["x"], sea["y"])],
                                dtype=bool))
                if m.any():
                    e = sea[m].copy()
                    e["coords"] = e["y"].astype(str) + ", " + e["x"].astype(str)
                    e = _assign_offshore_region(e[["x", "y", "coords", "owner"]], con_A,
                                                owner_col="owner")
                    cols = ["x", "y", "coords", "region", "distance"]
                    if bathy:
                        e["depth"] = _sample_depth(bathy, e["x"].values, e["y"].values)
                        cols.append("depth")
                    e = e[cols]
            # zone cells of A's regions in this cutout, outside A's cutout
            z = None
            zb = zone_bounds.get(A)
            if (zb is not None and zb[0] <= gx1 and zb[2] >= gx0
                    and zb[1] <= gy1 and zb[3] >= gy0):
                zc = offshore_zone_coords(cut, ow["zones"], con_A, bathymetry_file=bathy,
                                          share_col=share_col, area_crs=ow["area_crs"])
                if len(zc):
                    zc = zc[np.array([k not in excl for k in _cell_keys(zc["x"], zc["y"])],
                                     dtype=bool)]
                    z = zc.reset_index(drop=True) if len(zc) else None
            new = set()
            for df, src in ((e, "eez"), (z, "zones")):
                if df is None:
                    continue
                acc[A][src].append(df)
                new |= set(_cell_keys(df["x"], df["y"]))
                for reg, n in df["region"].value_counts().items():
                    r = acc[A]["regions"].setdefault(reg, {"eez_cells": 0, "zone_cells": 0,
                                                           "eez_cells_depth_unknown": 0,
                                                           "zone_cells_depth_unknown": 0,
                                                           "from_tiles": {}})
                    r["eez_cells" if src == "eez" else "zone_cells"] += int(n)
                    if "depth" in df.columns:
                        r[f"{'eez' if src == 'eez' else 'zone'}_cells_depth_unknown"] += int(
                            df.loc[df["region"] == reg, "depth"].isna().sum())
            if new:
                pos_by_reg = {}
                for df in (e, z):
                    if df is None:
                        continue
                    for reg, sub in df.groupby("region"):
                        pos_by_reg.setdefault(reg, set()).update(_cell_keys(sub["x"], sub["y"]))
                for reg, pos in pos_by_reg.items():
                    ft = acc[A]["regions"][reg]["from_tiles"]
                    ft[hb["tile"]] = ft.get(hb["tile"], 0) + len(pos)
                taken[A] |= new
                held[A] = new
                acc[A]["grid"].append(grid.loc[[k in new for k in gkeys], ["x", "y", "geometry"]])
        if held and with_cf:
            pos = set().union(*held.values())
            sel = np.array([k in pos for k in gkeys], dtype=bool)
            xs, ys = grid["x"].values[sel], grid["y"].values[sel]
            sub = cut.data[["wnd100m", "roughness"]].sel(
                x=xr.DataArray(xs, dims="_cell"), y=xr.DataArray(ys, dims="_cell")).load()
            w = (sub.to_dataframe().reset_index()[["time", "y", "x", "wnd100m", "roughness"]]
                 .rename(columns={"wnd100m": "u100", "roughness": "z"}))
            cf = _offshore_cell_cf(w, offshore_turbine)
            ck = _cell_keys(cf["x"], cf["y"])
            for A, new in held.items():
                acc[A]["cf"].append(cf[np.array([k in new for k in ck], dtype=bool)])
            del sub, w, cf
        if held:
            print(f"tile '{hb['tile']}' holds offshore cells of other tiles' regions: "
                  + ", ".join(f"{A}: {len(v)}" for A, v in held.items()))
        cut.data.close()
        del cut, grid
        gc.collect()

    out = {}
    for A, a in acc.items():
        if not a["grid"]:
            continue
        out[A] = {"eez": pd.concat(a["eez"], ignore_index=True) if a["eez"] else None,
                  "zones": pd.concat(a["zones"], ignore_index=True) if a["zones"] else None,
                  "grid": gpd.GeoDataFrame(pd.concat(a["grid"], ignore_index=True),
                                           geometry="geometry", crs=a["grid"][0].crs),
                  "cf": pd.concat(a["cf"], ignore_index=True) if a["cf"] else None,
                  "regions": a["regions"]}
        for reg, r in sorted(a["regions"].items()):
            print(f"  {reg} ({A}): {r['eez_cells']} EEZ + {r['zone_cells']} zone rows "
                  f"from other tiles, cells by holding tile {r['from_tiles']}; depth "
                  f"unknown (in no bathymetry grid, dropped): {r['eez_cells_depth_unknown']} "
                  f"EEZ + {r['zone_cells_depth_unknown']} zone rows")

    # cells of the run's regions that no cutout holds: lost, measured and reported
    eez_groups, zone_groups = {}, []
    for ow in owners:
        regs = set(onshore[ow["tile"]]["region"])
        k = _src_key(ow["offshore_file"])
        if eez_cache.get(k) is not None:
            eez_groups.setdefault(k, (eez_cache[k], set()))[1].update(regs)
        if zone_bounds.get(ow["tile"]) is not None:
            zone_groups.append((ow["zones"], regs, ow["area_crs"]))
    missing = _offshore_cells_in_no_cutout(
        set().union(*keys.values()), dx, dy, gdf_polygons, list(eez_groups.values()),
        zone_groups, bathymetry_files=bathy_all, share_col=share_col)
    lost = {reg: m for reg, m in (missing or {}).items() if m["eez_cells"] or m["zone_cells"]}
    if lost:
        print("Warning: offshore cells in no tile cutout are not counted (no weather data "
              "for them):")
        for reg, m in lost.items():
            print(f"  {reg}: {m['eez_cells']} EEZ cells ({m['eez_cells_with_depth']} inside a "
                  f"bathymetry grid), {m['zone_cells']} zone cells = "
                  f"{m['zone_cell_equivalents']} cell-equivalents, {m['zone_area_km2']} km2 "
                  f"of zones")
    return out, missing


def run_batch_by_tile(tiles, geo_file, timeframe, filename,
                      dx=0.275, dy=0.275, bbox_buffer=1.0, folder="cutouts/", module="era5",
                      offshore_file=None, bathymetry_file=None, admin=0,
                      solar_panel=None, onshore_turbine='Vestas_V112_3MW',
                      offshore_turbine='Vestas_V112_3MW',
                      pv_slope=36.7, pv_azimuth=180, optimal_tilt=False,
                      rooftop_segments=None, rooftop_shares=None,
                      excluder=None, cities=None, wind_excluder=None,
                      tile_layers=None,
                      pv_cap_per_sqkm=PV_CAP_PER_SQKM, pv_percent_land_available=0.03,
                      wind_cap_per_sqkm=27, wind_percent_land_available=0.03,
                      rooftop_cap_per_sqkm=100, rooftop_percent_area_available=0.2,
                      offshore_cap_per_sqkm=5, offshore_percent_available=0.1,
                      offshore_exclude_files=None, offshore_exclude_layer=None,
                      offshore_exclude_query=None, offshore_exclude_buffer=0,
                      offshore_zones=None, offshore_zones_share_col=None,
                      offshore_targets=None, offshore_zone_percent_available=1.0,
                      offshore_headroom=2.0,
                      usable_threshold=0.01, usable_threshold_rooftop=None, usable_round_to=2,
                      run_pv=True, run_wind_onshore=True, run_wind_offshore=True,
                      run_temperature=True, run_potentials=True, full_area_cf=True,
                      estimate_only=False, skip_if_combined_exists=False,
                      keep_per_tile_files=True,
                      output_dir='output/', region_col='region', area_crs=None,
                      plot=False, verbose=False, color=None,
                      plot_regions=False, fig_dir=None, close_figures=None,
                      run_info=None, write_run_info=True,
                      onshore_cell_rule="centre", offshore_cross_tile=False,
                      pv_cf_max=PV_CF_MAX):
    """Batch a continent-scale region-geojson into country-group TILES.

    Splits a large area into disjoint country-group tiles, builds ONE small ERA5
    cutout per tile, runs the full pipeline (capacity factors + GIS potentials) on
    that tile, then frees the cutout before the next tile so peak RAM is bounded by
    the largest single tile — not the whole extent. After the loop, the per-tile
    results are combined into SINGLE combined outputs (one CSV per tech/category,
    one combined potentials table, and a list of per-tile maps for
    `combine_and_plot_tile_maps`). Per-tile files are intermediate byproducts.

    Region-agnostic (per CLAUDE.md): tiles, polygons, exclusion layers, capacity
    densities are all supplied by the caller. Requires the region-geojson workflow
    (a literal `region` column, no `iso_a2`), because it drives everything off
    `region` codes.

    `tiles` is a dict {tile_name: [region_code, ...]}. Every region must appear in
    exactly one tile (disjoint). Each tile's cutout bbox is computed from its member
    polygons (+ `bbox_buffer` degrees) and passed to `get_cutout` as explicit NW/SE
    corners — necessary because `get_cutout`/`_determine_cutout_bounds` ignore
    `regions=` for a region-geojson and would otherwise span the whole file. The
    ERA5 chunk cache (`cutouts/era5_cache/`) is shared, so overlapping tile bboxes
    reuse downloads.

    `tile_layers` optionally overrides the exclusion / offshore layers per tile, so
    one batch can mix land-cover sources (e.g. a CORINE raster for some tiles and an
    ESA WorldCover raster for others) and give each coastal tile its own bathymetry.
    It is `None` or a dict {tile_name: spec}; every key of `spec` is optional and
    falls back to the matching global argument when absent, so an unlisted tile (or
    an empty spec) behaves exactly as it does with `tile_layers=None`. Recognised
    (region-agnostic) keys:
      - land_raster            : this tile's land-cover raster; when set, the tile's
                                 land + rooftop excluders are BUILT here from the spec
                                 (else the global `excluder`/`cities` are used).
      - land_exclude_codes     : raster values to mark unavailable (land excluder).
      - rooftop_codes          : built-up raster values kept for the rooftop proxy.
      - raster_crs             : analysis CRS for the excluder. None -> the raster's
                                 native CRS (fast; use for an already-metre raster like
                                 CORINE/EPSG:3035). The sentinel "__equal_area__" ->
                                 `equal_area_crs(tile_shapes)` (use for a geographic
                                 raster like WorldCover/EPSG:4326, per the projected-CRS
                                 gotcha — a degrees CRS makes land availability zero).
      - raster_declared_crs    : CRS to assign a raster that declares none of its own
                                 (passed as make_land_excluder(raster_crs=...)).
      - protected_files / protected_query / protected_layer / protected_buffer :
                                 protected-area layer for this tile's excluders.
      - wind_extra_layers      : list of add_exclusion_layers() specs -> a wind-only
                                 excluder = land excluder + these extra no-build layers.
      - pv_exclude_codes       : extra raster values excluded for utility PV only
                                 (e.g. forest); wind keeps land_exclude_codes.
      - wind_exclude_codes     : extra raster values excluded for onshore wind only
                                 (e.g. cropland where PV may use it but wind may not).
      - pv_buffered_codes / pv_code_buffer : raster values (e.g. built-up) excluded
                                 for PV with a buffer in metres around them.
                                 Either PV key gives wind its own plain land excluder.
      - offshore_file / bathymetry_file : this tile's EEZ + bathymetry (set
                                 offshore_file to None to force a tile landlocked).
      - offshore_exclude_files / _layer / _query / _buffer : offshore exclusion for
                                 this tile's potentials.
      - offshore_zones         : this tile's designated offshore zones (None = none).
    Per-tile excluders are built lazily inside the loop and freed with the cutout.

    Offshore zones and targets: `offshore_zones` (a vector file of designated zones,
    ideally with a 'region' column) and `offshore_targets` (load_offshore_targets) size
    each region's usable offshore sites via calibrate_offshore_sites (see
    calculate_potentials_per_region); the usable offshore profiles are then weighted
    by the sited capacity. Each tile writes {tile file}_offshore_calibration.csv and
    the combined {filename}_offshore_calibration.csv lists all regions.

    Run record (write_run_info, default True): each tile's potentials get the
    calculate_potentials_per_region sidecar in potentials/tiles/, and the combined
    table gets '{filename}_potentials_run_info.json' (tool commit, timeframe, panel,
    turbines, densities, offshore settings incl. the zones file, the targets and
    their file, headroom and the combined per-region offshore calibration, and the
    tiles' weather periods). `run_info` (dict) is added as is. Numbers and other
    files are unchanged.

    onshore_cell_rule ("centre" default | "intersect"): passed to
    calculate_potentials_per_region for every tile; see there.

    offshore_cross_tile (default False): with potentials, also give each region its
    offshore cells (EEZ and designated zones, by the files' 'region' column) that lie
    outside its own tile's cutout box. Off, a tile keeps only the cells of its own
    regions inside its own box, and a region's sea beyond that box is lost. On, a
    pre-pass opens every tile cutout once more (_cross_tile_offshore): each such cell is
    taken once hub-wide from the first tile in TILES order whose cutout holds it, with
    depth, distance, zone share and cell area built as for the region's own cells and
    the capacity factors from that cutout. The owner tile then sizes the region once,
    over all its cells (calibrate_offshore_sites, same targets / zones / headroom), and
    its usable offshore series weight all of them by capacity. File names and columns
    are unchanged (the owner tile's files hold the cells); the full-area offshore
    series stay per cutout. A region with no cell outside its tile gets exactly the
    result it gets without the option. The run-info sidecars record the option and,
    per region, the cells taken from other tiles. Limits: a cross cell outside every
    bathymetry grid has no depth and is dropped; a cell no cutout holds (a gap between
    the boxes) cannot be added at all. Both are counted per region in the sidecars
    (cross_tile_cells: *_depth_unknown; cells_in_no_cutout) and printed.

    pv_cf_max (default PV_CF_MAX = 1.0; None = uncapped): cap of every PV series
    (full-area and usable pv_inf/avg/opt, rooftop), passed to pv_capacity_factors and
    pv_rooftop_capacity_factors for each tile and applied again to the combined PV
    families, so tiles read back from an earlier run (skip_if_combined_exists) are
    capped too. Recorded as 'pv_cf_max' in the sidecars.

    Rooftop PV: when potentials run, each tile's rooftop cells also get one CF
    series per `rooftop_segments` entry (default ROOFTOP_SEGMENTS), combined as
    family 'pv_rooftop_{segment}'; `rooftop_shares` splits the rooftop potential
    (one {segment: share}, or per region via load_rooftop_shares).

    Capacity factors: with potentials, PV / onshore wind / offshore wind / rooftop
    are also computed on each tile's USABLE sites (families 'usable_*', the ones a
    model should use). `full_area_cf=False` skips the all-cells PV/wind series.

    Files: per-tile series go to {output_dir}/tiles/, per-tile potentials and coords
    to output/potentials/tiles/ and output/coords/tiles/. The combined series are
    {output_dir}/{timeframe}_{filename}_{family}.csv (e.g. 2018_europe_usable_pv_avg,
    2018_europe_heating) and the combined potentials
    output/potentials/{filename}_potentials_combined.csv.

    Maps: `plot` draws each tile's stitched maps, `plot_regions` one map per region
    (see calculate_potentials_per_region); with `fig_dir` they are saved there as
    '<kind>__<tile>.png' and '<kind>__<region>.png' and, unless close_figures=False,
    closed after saving.

    Returns a dict:
      - "cf"                  : {family: combined (time x all-regions) DataFrame}
      - "potentials_combined" : one row per region (all tiles concatenated)
      - "maps"                : [(tile, stitch_land, stitch_roof, bounds), ...]; each
                                item is a TileMap (a 4-tuple as before) that also
                                carries the wind land map as `.wind`, for
                                combine_and_plot_tile_maps(which='wind')
      - "region_maps"         : {region: {'land', 'wind', 'rooftop'}} (y, x) arrays,
                                for plot_region_availability after the run
      - "estimates"           : {tile: size dict from estimate_cutout_size}
      - "tiles_run"/"tiles_skipped"/"missing_codes"
    """
    if close_figures is None:
        close_figures = fig_dir is not None
    region_maps = {}
    os.makedirs(output_dir, exist_ok=True)
    tiles_dir = os.path.join(output_dir, "tiles")
    potentials_dir = output_subdir(output_dir, "potentials")
    tile_potentials_dir = os.path.join(potentials_dir, "tiles")
    tile_coords_dir = os.path.join(output_subdir(output_dir, "coords"), "tiles")
    for d in (tiles_dir, tile_potentials_dir, tile_coords_dir):
        os.makedirs(d, exist_ok=True)

    gdf = gpd.read_file(geo_file).to_crs("EPSG:4326")
    if region_col not in gdf.columns or "iso_a2" in gdf.columns:
        raise ValueError(
            f"run_batch_by_tile needs the region-geojson workflow: geo_file must have "
            f"a '{region_col}' column and NO 'iso_a2' column. Got columns "
            f"{list(gdf.columns)}. Drop 'iso_a2' from the geojson first.")
    available = set(gdf[region_col])

    # Validate the TILES dict: disjoint (each region in exactly one tile), and warn
    # about codes that are missing from the geojson or regions no tile covers.
    seen = {}
    for tile, codes in tiles.items():
        for c in codes:
            if c in seen:
                raise ValueError(
                    f"Region '{c}' appears in both tile '{seen[c]}' and tile '{tile}'. "
                    f"Each region must be in exactly one tile (no double-counting).")
            seen[c] = tile
    missing_codes = sorted(c for c in seen if c not in available)
    if missing_codes:
        print(f"Warning: {len(missing_codes)} tile code(s) not in the geojson, skipped: {missing_codes}")
    uncovered = sorted(available - set(seen))
    if uncovered:
        print(f"Note: {len(uncovered)} region(s) in the geojson are in no tile: {uncovered}")

    # Per-family accumulators of per-tile (time x region) frames, concatenated at the
    # end. A family is the series part of the file name: {timeframe}_{name}_{family}.csv.
    cf_parts = {}
    potentials_parts = []
    maps = []
    estimates = {}
    tiles_run, tiles_skipped = [], []

    def _accum(family, frame):
        if frame is not None and not frame.empty:
            cf_parts.setdefault(family, []).append(frame)

    roof_fams = [f"pv_rooftop_{seg}" for seg in (rooftop_segments or ROOFTOP_SEGMENTS)]
    families = (_CF_FAMILIES + _HEAT_FAMILIES
                + [f"usable_{f}" for f in _CF_FAMILIES + roof_fams])

    def _series_path(folder, name, family):
        return os.path.join(folder, f"{timeframe}_{name}_{family}.csv")

    # Offshore cells across tiles: a pre-pass over every tile cutout finds each
    # region's cells that its own tile's cutout does not hold (offshore_cross_tile).
    cross, cross_stats, cross_missing = {}, {}, None
    if offshore_cross_tile and run_potentials and not estimate_only:
        _setups = []
        for _t, _codes in tiles.items():
            _tc = [c for c in _codes if c in available]
            if not _tc:
                continue
            _sh = gdf[gdf[region_col].isin(_tc)]
            _b = _sh.total_bounds
            _sp = (tile_layers or {}).get(_t, {})
            _off = _sp["offshore_file"] if "offshore_file" in _sp else offshore_file
            _setups.append({
                "tile": _t, "codes": _tc,
                "nw": (_b[3] + bbox_buffer, _b[0] - bbox_buffer),
                "se": (_b[1] - bbox_buffer, _b[2] + bbox_buffer),
                "offshore_file": _off,
                "bathymetry_file": (_sp["bathymetry_file"] if "bathymetry_file" in _sp
                                    else bathymetry_file),
                "zones": ((_sp["offshore_zones"] if "offshore_zones" in _sp else offshore_zones)
                          if _off is not None else None),
                "area_crs": area_crs or equal_area_crs(_sh)})
        cross, cross_missing = _cross_tile_offshore(
            _setups, geo_file, timeframe, filename, dx, dy, folder, module, admin,
            offshore_turbine, share_col=offshore_zones_share_col, with_cf=run_wind_offshore)

    for tile, codes in tiles.items():
        tile_codes = [c for c in codes if c in available]
        if not tile_codes:
            print(f"Tile '{tile}': no valid region codes, skipping.")
            tiles_skipped.append(tile)
            continue
        tile_filename = f"{filename}_{tile}"
        print(f"\n=== Tile '{tile}' -> {tile_codes} (filename={tile_filename}) ===")

        # Resume: if this tile's combined potentials CSV already exists, read the
        # per-tile results back instead of rebuilding the cutout.
        pot_csv = os.path.join(tile_potentials_dir, f"{tile_filename}_potentials_combined.csv")
        if skip_if_combined_exists and os.path.exists(pot_csv):
            print(f"Tile '{tile}': per-tile outputs exist, reading back and skipping build.")
            potentials_parts.append(pd.read_csv(pot_csv))
            for fam in families:
                p = _series_path(tiles_dir, tile_filename, fam)
                if os.path.exists(p):
                    _accum(fam, pd.read_csv(p, index_col=0))
            tiles_run.append(tile)
            continue

        # Tile bbox from its member polygons; explicit corners win over the
        # region-geojson branch in get_cutout/_determine_cutout_bounds.
        tile_shapes = gdf[gdf[region_col].isin(tile_codes)]
        minx, miny, maxx, maxy = tile_shapes.total_bounds
        nw = (maxy + bbox_buffer, minx - bbox_buffer)   # (lat, lon)
        se = (miny - bbox_buffer, maxx + bbox_buffer)   # (lat, lon)

        # Per-tile layer overrides (empty when this tile has no tile_layers entry, so
        # every lookup below falls back to the corresponding global argument).
        spec = (tile_layers or {}).get(tile, {})

        est = estimate_cutout_size(timeframe, cutout_north_west=nw, cutout_south_east=se,
                                   dx=dx, dy=dy)
        estimates[tile] = est
        if estimate_only:
            tiles_run.append(tile)
            continue

        cutout = get_cutout(tile_filename, timeframe, module=module,
                            cutout_north_west=nw, cutout_south_east=se,
                            dx=dx, dy=dy, folder=folder)

        # Per-tile EEZ / bathymetry override, else the global args. `in spec` is
        # checked so an explicit None (force landlocked) is honoured over the global.
        tile_offshore = spec["offshore_file"] if "offshore_file" in spec else offshore_file
        tile_bathymetry = spec["bathymetry_file"] if "bathymetry_file" in spec else bathymetry_file
        coords_onshore, coords_offshore = get_coords(
            cutout, tile_codes, geo_file, admin=admin,
            offshore_file=tile_offshore, bathymetry_file=tile_bathymetry)
        has_offshore = coords_offshore is not None and not coords_offshore.empty

        tile_area_crs = area_crs or equal_area_crs(tile_shapes)

        # --- capacity factors (each writes per-tile CSVs, returns time x region) ---
        def _cf_set(coords_on, coords_off, name, prefix, coords_wind=None, off_extra=None):
            # coords_wind: onshore-wind sites when they differ from the PV land set
            coords_wind = coords_on if coords_wind is None else coords_wind
            if run_pv and solar_panel is not None and len(coords_on):
                for cat, df in zip(("inf", "avg", "opt"), pv_capacity_factors(
                        cutout, coords_on, solar_panel,
                        pv_slope=pv_slope, pv_azimuth=pv_azimuth, optimal_tilt=optimal_tilt,
                        timeframe=timeframe, filename=name, output_dir=tiles_dir,
                        pv_cf_max=pv_cf_max)):
                    _accum(f"{prefix}pv_{cat}", df)
            if run_wind_onshore and len(coords_wind):
                for cat, df in zip(("inf", "avg", "opt"), wind_onshore_capacity_factors(
                        cutout, coords_wind, onshore_turbine,
                        timeframe=timeframe, filename=name, output_dir=tiles_dir)):
                    _accum(f"{prefix}wind_onshore_{cat}", df)
            if run_wind_offshore and coords_off is not None and len(coords_off):
                for cat, df in zip(("shallow", "transitional", "deep"), wind_offshore_capacity_factors(
                        cutout, coords_off, offshore_turbine,
                        timeframe=timeframe, filename=name, output_dir=tiles_dir,
                        extra_cf=off_extra)):
                    _accum(f"{prefix}wind_offshore_{cat}", df)

        if full_area_cf:
            _cf_set(coords_onshore, coords_offshore if has_offshore else None, tile_filename, "")

        if run_temperature:
            hp_ground, cooling, heating, hp_cop = temperature_timeseries(
                cutout, coords_onshore,
                timeframe=timeframe, filename=tile_filename, output_dir=tiles_dir)
            _accum("heatpump_ground_cop", hp_ground); _accum("cooling", cooling)
            _accum("heating", heating); _accum("heatpump_cop", hp_cop)
            # plain temperature is written to CSV but not returned; read it back.
            tpath = _series_path(tiles_dir, tile_filename, "temperature")
            if os.path.exists(tpath):
                _accum("temperature", pd.read_csv(tpath, index_col=0))

        # --- resolve this tile's exclusion layers (per-tile raster or globals) ---
        # When the spec names a land_raster, build the tile's land + rooftop (+ wind)
        # excluders here from its own codes/CRS; otherwise reuse the global ones. This
        # lets one batch mix land-cover sources (e.g. CORINE vs WorldCover) without any
        # region logic in this function — everything comes from the opaque spec dict.
        tile_excluder = excluder
        tile_cities = cities
        tile_wind_excluder = wind_excluder
        if spec.get("land_raster"):
            _crs = spec.get("raster_crs")
            if _crs == "__equal_area__":            # geographic raster -> per-tile LAEA
                _crs = equal_area_crs(tile_shapes)
            _declared = spec.get("raster_declared_crs")
            _land = dict(crs=_crs, raster_crs=_declared,
                         protected_files=spec.get("protected_files"),
                         protected_query=spec.get("protected_query"),
                         protected_layer=spec.get("protected_layer"),
                         protected_buffer=spec.get("protected_buffer", 0))
            # PV may exclude more than wind (pv_exclude_codes, a buffer around
            # pv_buffered_codes); wind then gets the plain land excluder.
            pv_only = bool(spec.get("pv_exclude_codes") or spec.get("wind_exclude_codes")
                           or (spec.get("pv_buffered_codes") and spec.get("pv_code_buffer")))
            tile_excluder = make_land_excluder(
                spec["land_raster"],
                list(spec["land_exclude_codes"]) + list(spec.get("pv_exclude_codes") or []),
                buffered_codes=spec.get("pv_buffered_codes"),
                code_buffer=spec.get("pv_code_buffer", 0), **_land)
            tile_cities = make_rooftop_excluder(
                spec["land_raster"], spec.get("rooftop_codes", [50]),
                crs=_crs, raster_crs=_declared)
            if pv_only or spec.get("wind_extra_layers"):
                tile_wind_excluder = make_land_excluder(
                    spec["land_raster"],
                    list(spec["land_exclude_codes"]) + list(spec.get("wind_exclude_codes") or []),
                    **_land)
                add_exclusion_layers(tile_wind_excluder, spec.get("wind_extra_layers"))

        # --- GIS potentials (memory-safe per region inside) ---
        if run_potentials and tile_excluder is not None and tile_cities is not None:
            tile_zones = spec["offshore_zones"] if "offshore_zones" in spec else offshore_zones
            zone_coords = None
            if tile_zones is not None and tile_offshore is not None:
                zone_coords = offshore_zone_coords(
                    cutout, tile_zones, coords_onshore, bathymetry_file=tile_bathymetry,
                    share_col=offshore_zones_share_col, area_crs=tile_area_crs)
            # this tile's regions' cells in other tiles' cutouts (offshore_cross_tile)
            _x = cross.get(tile)
            _coff_in = coords_offshore if has_offshore else None
            _grid = None
            if _x is not None:
                _coff_in = _cat_rows(_coff_in, _x["eez"])
                if _x["zones"] is not None:
                    _zf = (zone_coords.attrs.get("zones_file") if zone_coords is not None
                           else None)
                    zone_coords = _cat_rows(zone_coords, _x["zones"])
                    zone_coords.attrs["zones_file"] = _zf or (
                        "<GeoDataFrame>" if isinstance(tile_zones, gpd.GeoDataFrame)
                        else str(tile_zones))
                _grid = gpd.GeoDataFrame(
                    pd.concat([cutout.grid[["x", "y", "geometry"]], _x["grid"]],
                              ignore_index=True), geometry="geometry", crs=cutout.grid.crs)
            _tile_maps = {}
            (combined_df, stitch_land, stitch_roof,
             _con_u, _crf_u, _coff_u, _cwind_u) = calculate_potentials_per_region(
                cutout, geo_file, coords_onshore, tile_excluder, tile_cities,
                wind_excluder=tile_wind_excluder, regions=tile_codes, region_col=region_col,
                coords_offshore=_coff_in,
                pv_cap_per_sqkm=pv_cap_per_sqkm, pv_percent_land_available=pv_percent_land_available,
                wind_cap_per_sqkm=wind_cap_per_sqkm, wind_percent_land_available=wind_percent_land_available,
                rooftop_cap_per_sqkm=rooftop_cap_per_sqkm,
                rooftop_percent_area_available=rooftop_percent_area_available,
                offshore_cap_per_sqkm=offshore_cap_per_sqkm,
                offshore_percent_available=offshore_percent_available,
                offshore_exclude_files=spec.get("offshore_exclude_files", offshore_exclude_files),
                offshore_exclude_layer=spec.get("offshore_exclude_layer", offshore_exclude_layer),
                offshore_exclude_query=spec.get("offshore_exclude_query", offshore_exclude_query),
                offshore_exclude_buffer=spec.get("offshore_exclude_buffer", offshore_exclude_buffer),
                usable_threshold=usable_threshold,
                usable_threshold_rooftop=usable_threshold_rooftop,
                usable_round_to=usable_round_to,
                area_crs=tile_area_crs, output_dir=tiles_dir, filename=tile_filename,
                potentials_dir=tile_potentials_dir, coords_dir=tile_coords_dir,
                pv_solar_panel=solar_panel, wind_turbine=onshore_turbine,
                pv_slope=pv_slope, pv_azimuth=pv_azimuth, optimal_tilt=optimal_tilt,
                rooftop_shares=rooftop_shares, return_wind_coords=True,
                offshore_zone_coords=zone_coords, offshore_targets=offshore_targets,
                offshore_zone_percent_available=offshore_zone_percent_available,
                offshore_headroom=offshore_headroom,
                plot=plot, verbose=verbose, color=color,
                plot_regions=plot_regions, fig_dir=fig_dir, fig_scope=tile,
                close_figures=close_figures, maps_out=_tile_maps,
                write_run_info=write_run_info, onshore_cell_rule=onshore_cell_rule,
                offshore_grid=_grid, pv_cf_max=pv_cf_max,
                run_info={**(run_info or {}), "tile": tile, "timeframe": timeframe,
                          "offshore_file": tile_offshore,
                          "bathymetry_file": tile_bathymetry,
                          "offshore_zones": tile_zones,
                          **({"offshore_cross_tile": {
                              "enabled": True,
                              "cells_from_other_tiles": _x["regions"] if _x else {},
                              "cells_in_no_cutout": (
                                  {r: m for r, m in cross_missing.items() if r in tile_codes}
                                  if cross_missing is not None else None)}}
                             if offshore_cross_tile else {})})
            if _x is not None:
                # what the other tiles' cells became: usable sites and their capacity
                _xk = set(_cell_keys(_x["grid"]["x"], _x["grid"]["y"]))
                for _reg, _r in _x["regions"].items():
                    _rows = None
                    if _coff_u is not None and len(_coff_u):
                        _rows = _coff_u[(_coff_u["region"] == _reg).values & np.array(
                            [k in _xk for k in _cell_keys(_coff_u["x"], _coff_u["y"])],
                            dtype=bool)]
                    cross_stats[_reg] = {
                        **_r, "tile": tile,
                        "usable_rows": int(len(_rows)) if _rows is not None else 0,
                        "usable_gw": (round(float(_rows["capacity_gw"].sum()), 4)
                                      if _rows is not None and "capacity_gw" in _rows.columns
                                      else None)}
            region_maps.update(_tile_maps.get("regions", {}))
            potentials_parts.append(combined_df)
            # usable-site profiles: PV on the PV land set, onshore wind on its own
            # (wind-excluder) set, offshore on depth+exclusion-filtered sites
            _cf_set(_con_u, _coff_u, f"{tile_filename}_usable", "usable_", coords_wind=_cwind_u,
                    off_extra=_x["cf"] if _x is not None else None)
            if run_pv and solar_panel is not None and not _crf_u.empty:
                roof_cf = pv_rooftop_capacity_factors(
                    cutout, _crf_u, solar_panel, segments=rooftop_segments,
                    timeframe=timeframe, filename=f"{tile_filename}_usable",
                    output_dir=tiles_dir, area_crs=tile_area_crs, pv_cf_max=pv_cf_max)
                for seg, series in roof_cf.items():
                    _accum(f"usable_pv_rooftop_{seg}", series)
            maps.append(TileMap(tile, stitch_land, stitch_roof,
                                (minx - bbox_buffer, miny - bbox_buffer,
                                 maxx + bbox_buffer, maxy + bbox_buffer),
                                wind=_tile_maps.get("wind")))

        # --- free the cutout before the next tile (RAM discipline) ---
        cutout.data.close()
        del cutout, coords_onshore, coords_offshore
        if tile_excluder is not excluder:   # drop only the tile-local excluders
            del tile_excluder, tile_cities, tile_wind_excluder
        gc.collect()
        tiles_run.append(tile)

        if not keep_per_tile_files:
            # exact names only: a prefix glob on tile 'central' would also hit
            # 'central_asia'.
            import glob
            doomed = [_series_path(tiles_dir, tile_filename, f) for f in families]
            doomed += glob.glob(os.path.join(tile_potentials_dir, f"{tile_filename}_potentials_*.csv"))
            doomed.append(os.path.join(tile_potentials_dir,
                                       f"{tile_filename}_potentials_run_info.json"))
            doomed += glob.glob(os.path.join(tile_coords_dir, f"{tile_filename}_coords_*.csv"))
            for p in doomed:
                try:
                    os.remove(p)
                except OSError:
                    pass

    if estimate_only:
        total_gb = sum(e.get("raw_gb", 0) for e in estimates.values())
        peak_gb = max((e.get("raw_gb", 0) for e in estimates.values()), default=0)
        print(f"\nEstimate: {len(estimates)} tiles, sum ~{total_gb:.2f} GB uncompressed, "
              f"peak single tile ~{peak_gb:.2f} GB (bounds peak RAM). No download performed.")
        return {"cf": {}, "potentials_combined": None, "maps": [], "estimates": estimates,
                "tiles_run": tiles_run, "tiles_skipped": tiles_skipped,
                "missing_codes": missing_codes}

    # --- combine: one combined CSV per family under the BASE filename ---
    cf_combined = {}
    for fam, parts in cf_parts.items():
        # tiles are disjoint in region columns and share the hourly time index, so a
        # horizontal concat aligns on time and unions the region columns cleanly.
        # Tiles read back on resume carry string timestamps, freshly run ones
        # datetimes; parse all so they align instead of stacking.
        parts = [p.set_axis(pd.to_datetime(p.index), axis=0) for p in parts]
        lengths = {len(p) for p in parts}
        if len(lengths) > 1:
            print(f"Warning: family '{fam}' has tiles with different index lengths "
                  f"{lengths}; concat will align on the time index (NaN-fill mismatches).")
        combined = pd.concat(parts, axis=1)
        combined = combined.loc[:, ~combined.columns.duplicated()]
        if _is_pv_family(fam):
            combined = cap_pv_series(combined, pv_cf_max)
        cf_combined[fam] = combined
        combined.to_csv(_series_path(output_dir, filename, fam))

    potentials_combined = None
    if potentials_parts:
        potentials_combined = pd.concat(potentials_parts, ignore_index=True)
        # offshore columns absent for landlocked tiles -> outer-union NaN; fill 0.
        _off_cols = [c for c in potentials_combined.columns if "Offshore" in c]
        if _off_cols:
            potentials_combined[_off_cols] = potentials_combined[_off_cols].fillna(0)
        potentials_combined.to_csv(
            os.path.join(potentials_dir, f"{filename}_potentials_combined.csv"), index=False)
        calib = [os.path.join(tile_potentials_dir, f"{filename}_{t}_offshore_calibration.csv")
                 for t in tiles_run]
        calib = [pd.read_csv(p) for p in calib if os.path.exists(p)]
        calib_combined = pd.concat(calib, ignore_index=True) if calib else None
        _calib_hub = os.path.join(potentials_dir, f"{filename}_offshore_calibration.csv")
        if calib_combined is not None:
            calib_combined.to_csv(_calib_hub, index=False)
        elif os.path.exists(_calib_hub):
            os.remove(_calib_hub)     # a run without calibration leaves no earlier table
        if write_run_info:
            import json
            _tiles_info = {}
            for _t in tiles_run:
                _p = os.path.join(tile_potentials_dir, f"{filename}_{_t}_potentials_run_info.json")
                if os.path.exists(_p):
                    with open(_p, encoding="utf-8") as _f:
                        _ti = json.load(_f)
                    _tiles_info[_t] = {"sidecar": os.path.basename(_p), "weather": _ti.get("weather"),
                                       "tool_commit": _ti.get("tool_commit")}
                else:
                    _tiles_info[_t] = {"sidecar": None}
            _write_run_info(os.path.join(potentials_dir, f"{filename}_potentials_run_info.json"), {
                "filename": filename, "table": f"{filename}_potentials_combined.csv",
                "timeframe": timeframe, "tiles": tiles, "tiles_run": tiles_run,
                "tiles_read_back": bool(skip_if_combined_exists),
                "geo_file": geo_file, "dx": dx, "dy": dy, "bbox_buffer": bbox_buffer,
                "solar_panel": solar_panel, "onshore_turbine": onshore_turbine,
                "offshore_turbine": offshore_turbine, "pv_slope": pv_slope,
                "pv_azimuth": pv_azimuth, "optimal_tilt": optimal_tilt,
                "pv_cf_max": pv_cf_max,
                "land": {"pv_cap_per_sqkm": pv_cap_per_sqkm,
                         "pv_percent_land_available": pv_percent_land_available,
                         "wind_cap_per_sqkm": wind_cap_per_sqkm,
                         "wind_percent_land_available": wind_percent_land_available,
                         "rooftop_cap_per_sqkm": rooftop_cap_per_sqkm,
                         "rooftop_percent_area_available": rooftop_percent_area_available,
                         "rooftop_shares": rooftop_shares, "usable_threshold": usable_threshold,
                         "usable_threshold_rooftop": usable_threshold_rooftop,
                         "onshore_cell_rule": onshore_cell_rule,
                         "tile_layers": tile_layers},
                "offshore": {"offshore_file": offshore_file, "bathymetry_file": bathymetry_file,
                             "offshore_cap_per_sqkm": offshore_cap_per_sqkm,
                             "offshore_percent_available": offshore_percent_available,
                             "exclude_files": offshore_exclude_files,
                             "exclude_layer": offshore_exclude_layer,
                             "exclude_query": offshore_exclude_query,
                             "exclude_buffer": offshore_exclude_buffer,
                             "zones_file": offshore_zones,
                             "zones_share_col": offshore_zones_share_col,
                             "zone_percent_available": offshore_zone_percent_available,
                             "targets_file": _targets_source(offshore_targets),
                             "targets": offshore_targets,
                             "headroom": offshore_headroom,
                             "cross_tile": bool(offshore_cross_tile),
                             "cross_tile_cells": (cross_stats if offshore_cross_tile else None),
                             "cells_in_no_cutout": (cross_missing if offshore_cross_tile
                                                    else None),
                             "calibration": _calibration_info(
                                 calib_combined, f"{filename}_offshore_calibration.csv")},
                "per_tile": _tiles_info,
                "run_info": run_info or {}})

    print(f"\nBatch done: {len(tiles_run)} tiles run, {len(tiles_skipped)} skipped. "
          f"Combined CSVs written under base filename '{filename}'.")
    return {"cf": cf_combined, "potentials_combined": potentials_combined, "maps": maps,
            "region_maps": region_maps,
            "estimates": estimates, "tiles_run": tiles_run, "tiles_skipped": tiles_skipped,
            "missing_codes": missing_codes}


# Series names (the {family} in {timeframe}_{name}_{family}.csv) written by
# pivot_and_categorize and temperature_timeseries.
_CF_FAMILIES = ["pv_inf", "pv_avg", "pv_opt",
                "wind_onshore_inf", "wind_onshore_avg", "wind_onshore_opt",
                "wind_offshore_shallow", "wind_offshore_transitional", "wind_offshore_deep"]
_HEAT_FAMILIES = ["temperature", "heating", "cooling", "heatpump_cop", "heatpump_ground_cop"]


def _is_pv_family(family):
    """True for a PV series family (pv_inf, usable_pv_opt, usable_pv_rooftop_commercial,
    pv_horizontal, ...); False for wind and heat."""
    return family.startswith("pv_") or family.startswith("usable_pv_")


class TileMap(tuple):
    """One entry of run_batch_by_tile(...)["maps"]: the 4-tuple
    (tile, stitch_land, stitch_roof, bounds) it always was (indexing and unpacking
    unchanged), plus the tile's stitched wind land map as the attribute `.wind`."""

    def __new__(cls, tile, land, rooftop, bounds, wind=None):
        self = super().__new__(cls, (tile, land, rooftop, bounds))
        self.wind = wind
        return self


def _tile_array(m, which):
    """The (y, x) map of one map_list entry for `which` ('land'/'pv', 'wind',
    'rooftop'). Wind: TileMap.wind, a 5th tuple item, else None."""
    if which == "wind":
        w = getattr(m, "wind", None)
        if w is None and len(m) > 4:
            w = m[4]
        return w
    return m[1] if which in ("land", "pv") else m[2]


def mosaic_tile_maps(map_list, which="land"):
    """Merge the per-tile (y, x) maps of run_batch_by_tile into ONE DataArray.

    The tile grids must lie on one common lattice (same cell size, origins a whole
    number of cells apart: true for tiles cut from one ERA5 grid). Overlap rule: a
    cell covered by several tiles gets the SUM of the tiles' values - the same rule
    calculate_potentials_per_region uses to stitch the regions of one tile. atlite's
    value is the eligible share of the cell inside that tile's regions, and the
    regions of different tiles are disjoint, so a border cell gets the shares of both
    sides and a tile's empty (0) bbox margin adds nothing. Cells no tile covers are
    NaN. Returns None when the grids are not on one lattice.
    """
    arrays = [a for a in (_tile_array(m, which) for m in map_list)
              if a is not None and a.size]
    if not arrays:
        return None
    arrays = [a.transpose("y", "x") for a in arrays]

    def _step(v):
        v = np.sort(np.asarray(v, float))
        return float(np.median(np.diff(v))) if len(v) > 1 else None

    dx = next((s for s in (_step(a.x) for a in arrays) if s), None)
    dy = next((s for s in (_step(a.y) for a in arrays) if s), None)
    if not dx or not dy:
        return None
    x_ref, y_ref = float(arrays[0].x.min()), float(arrays[0].y.min())

    def _idx(v, ref, d):
        k = (np.asarray(v, float) - ref) / d
        return np.round(k).astype(int), np.allclose(k, np.round(k), atol=1e-3)

    pos = []
    for a in arrays:
        (ix, okx), (iy, oky) = _idx(a.x, x_ref, dx), _idx(a.y, y_ref, dy)
        sx, sy = _step(a.x), _step(a.y)
        if not (okx and oky) or (sx and abs(sx - dx) > 1e-6) or (sy and abs(sy - dy) > 1e-6):
            return None
        pos.append((ix, iy))
    i0 = min(ix.min() for ix, _ in pos); i1 = max(ix.max() for ix, _ in pos)
    j0 = min(iy.min() for _, iy in pos); j1 = max(iy.max() for _, iy in pos)
    grid = np.full((j1 - j0 + 1, i1 - i0 + 1), np.nan)
    for a, (ix, iy) in zip(arrays, pos):
        sel = np.ix_(iy - j0, ix - i0)
        old, val = grid[sel], a.values.astype(float)
        grid[sel] = np.where(np.isnan(old), val, np.where(np.isnan(val), old, old + val))
    return xr.DataArray(grid, dims=("y", "x"),
                        coords={"y": y_ref + np.arange(j0, j1 + 1) * dy,
                                "x": x_ref + np.arange(i0, i1 + 1) * dx},
                        name=f"{which}_availability")


def combine_and_plot_tile_maps(map_list, which="land", geo_file=None, color=None,
                               ax=None, plot_size=8, save_path=None):
    """Plot the per-tile availability maps from run_batch_by_tile on ONE axis.

    `which`: 'land' (PV land; alias 'pv'), 'wind' (wind land, from TileMap.wind) or
    'rooftop'. Region outlines from `geo_file` (path or GeoDataFrame) are overlaid.
    The tiles are merged with mosaic_tile_maps (one array over all tiles; a cell
    covered by several tiles gets the sum of their values, like the stitching of
    regions inside a tile; cells outside every tile stay blank) and drawn once, so
    every tile is shown and a later tile's empty margin never hides an earlier
    tile. Should the tile grids not share one lattice, each tile is drawn on its
    own with its zero cells left blank (where two tiles both have values, the later
    one is on top). The view spans all tiles; without `ax` the figure is sized to
    the map (width plot_size). save_path: optional PNG path. Returns the Axes.
    """
    arrays = [(m[0], _tile_array(m, which), m[3]) for m in map_list]
    arrays = [(t, a, b) for t, a, b in arrays if a is not None]
    if not arrays:
        print("No maps to plot.")
        return None

    cmap = _availability_cmap(color)
    mosaic = mosaic_tile_maps(map_list, which=which)
    if mosaic is not None:
        layers = [mosaic]
    else:
        print("Note: the tile grids do not share one lattice; drawing tile by tile.")
        layers = [a.where(a > 0) for _, a, _ in arrays]
    vmax = max((float(l.max()) for l in layers if l.size and l.notnull().any()),
               default=0.0) or 1.0

    def _half(v):
        v = np.sort(np.asarray(v, float))
        return float(np.median(np.diff(v))) / 2 if len(v) > 1 else 0.125

    x0 = min(float(l.x.min()) - _half(l.x) for l in layers)
    x1 = max(float(l.x.max()) + _half(l.x) for l in layers)
    y0 = min(float(l.y.min()) - _half(l.y) for l in layers)
    y1 = max(float(l.y.max()) + _half(l.y) for l in layers)
    aspect = 1 / np.cos(np.deg2rad((y0 + y1) / 2))

    if ax is None:
        height = max(2.0, plot_size * (y1 - y0) / (x1 - x0) * aspect)
        _, ax = plt.subplots(figsize=(plot_size, height))
    im = None
    for layer in layers:
        im = layer.plot(ax=ax, cmap=cmap, vmin=0, vmax=vmax, add_colorbar=False)

    if geo_file is not None:
        try:
            _as_gdf(geo_file).to_crs("EPSG:4326").boundary.plot(
                ax=ax, edgecolor="k", linewidth=0.4)
        except Exception as e:
            print(f"Could not overlay region outlines: {e}")
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect(aspect)

    if im is not None:
        _colorbar_beside(ax.figure, ax, im)
    label = {"land": "Land", "pv": "Land", "wind": "Land (wind)",
             "rooftop": "Rooftop"}.get(which, which.capitalize())
    ax.set_title(f"{label} availability (combined across {len(arrays)} tiles)")
    if save_path:
        save_figure(ax.figure, save_path)
    return ax


def usable_onshore_coords(availability_matrix, coords_onshore, threshold=0.01,
                          round_to=2):
    """Filter onshore coordinates to the cells that are actually usable.

    An availability matrix gives, per cutout cell, the share (0..1) of that cell
    that survives the exclusion layers. At coarse cutout resolution almost every
    cell has a tiny non-zero share, so a bare `> 0` test keeps nearly all cells.
    To avoid that, cells are kept only where the RAW share >= `threshold` (default
    0.01 = at least 1 % of the cell developable). `round_to` only rounds the value
    stored in the returned 'availability' column for readability; it does NOT
    affect which cells are kept (an earlier version rounded before thresholding,
    which bumped 0.005 up to 0.01 and effectively halved the threshold). Set
    threshold=0 to keep any non-zero cell.

    Rooftop note: the rooftop matrix is the built-up fraction of a cell, which is
    small even in populated cells, so it needs a higher threshold than land to
    drop near-empty cells - pass a larger `threshold` for rooftop.

    Feed the result into pv_capacity_factors / wind_onshore_capacity_factors to get
    a capacity-factor timeseries built ONLY from developable sites. Those functions
    still split the kept sites into opt/avg/inf by their own quantiles. Region-
    agnostic: the matrix's shape dimension is read from the data. Works on any
    availability matrix, e.g. pass a rooftop matrix to get rooftop-usable cells.
    """
    # collapse (shape, y, x) -> one availability value per (y, x) cell
    avail = (availability_matrix.to_dataframe(name="availability")
             .groupby(["y", "x"])["availability"].sum().reset_index())
    merged = coords_onshore.merge(avail, on=["y", "x"], how="inner")
    keep = merged[merged["availability"] >= threshold].copy()   # filter on RAW value
    if round_to is not None:
        keep["availability"] = keep["availability"].round(round_to)   # display only
    return keep.reset_index(drop=True)


def _drop_points_in_geometries(df, exclude_files, exclude_layer=None,
                               exclude_query=None, exclude_buffer=0):
    """Drop rows whose (x, y) point falls inside any exclusion polygon.

    Region-agnostic helper. exclude_files is a path or list of paths to vector
    files (shapefile/GeoJSON/GeoPackage/File-GDB layer). exclude_layer selects a
    layer in a multi-layer source; exclude_query pre-filters features; positive
    exclude_buffer (metres) grows the excluded polygons. Returns the kept rows.
    """
    files = exclude_files
    if isinstance(files, (str, os.PathLike, gpd.GeoDataFrame)):
        files = [files]

    pts = gpd.GeoDataFrame(df.copy(),
                           geometry=gpd.points_from_xy(df["x"], df["y"]),
                           crs="EPSG:4326")
    keep = pts
    for ef in files:
        gdf = _load_vector(ef, layer=exclude_layer if not isinstance(ef, gpd.GeoDataFrame) else None,
                           query=exclude_query)
        gdf = gdf.to_crs("EPSG:4326")
        # Sanitize: invalid polygons give wrong point-in-polygon answers. The PAD-US
        # Marine layer e.g. stores Papahanaumokuakea (Hawaii) as an invalid bowtie
        # crossing the antimeridian, which falsely 'contains' most of the globe and
        # silently wiped all Gulf/Atlantic offshore cells. Repair invalid geometries
        # and drop antimeridian-wrap artifacts (lon span >= 180 deg).
        gdf = gdf[gdf.geometry.notna() & ~gdf.geometry.is_empty].copy()
        invalid = ~gdf.geometry.is_valid
        if invalid.any():
            gdf.loc[invalid, "geometry"] = gdf.loc[invalid, "geometry"].make_valid()
        b = gdf.geometry.bounds
        wrap = (b["maxx"] - b["minx"]) >= 180
        if wrap.any():
            gdf = gdf[~wrap]
        if exclude_buffer:
            # buffer in metres via an equal-area projection centred on the data
            aea = equal_area_crs(keep)
            gdf = gdf.to_crs(aea).buffer(exclude_buffer).to_crs("EPSG:4326")
            gdf = gpd.GeoDataFrame(geometry=gdf, crs="EPSG:4326")
        inside = gpd.sjoin(keep, gdf[["geometry"]], how="left", predicate="within")
        keep = keep.loc[inside["index_right"].isna().groupby(level=0).all()]
    return keep.drop(columns="geometry").reset_index(drop=True)


def usable_offshore_coords(coords_offshore, shallow_max=30, transitional_max=60,
                           floating_max=1000, exclude_files=None,
                           exclude_layer=None, exclude_query=None, exclude_buffer=0):
    """Filter offshore coordinates to buildable sites.

    Two filters: (1) water depth within limits - keeps EEZ cells with
    0 < depth <= floating_max and tags depth_class (shallow / transitional / deep)
    matching the offshore timeseries; (2) optional exclusion of marine protected
    areas / other no-build zones via exclude_files (any vector source; for the US,
    the PAD-US 'PADUS4_1Marine' layer covers marine protected areas). Feed the
    result into wind_offshore_capacity_factors. Region-agnostic - all exclusion
    inputs are passed in.
    """
    if "depth" not in coords_offshore.columns:
        df = coords_offshore.copy()
    else:
        df = coords_offshore[(coords_offshore["depth"] > 0) &
                             (coords_offshore["depth"] <= floating_max)].copy()
        df["depth_class"] = pd.cut(df["depth"],
                                   bins=[0, shallow_max, transitional_max, floating_max],
                                   labels=["shallow", "transitional", "deep"])
    df = df.reset_index(drop=True)

    if exclude_files is not None and not df.empty:
        before = len(df)
        df = _drop_points_in_geometries(df, exclude_files, exclude_layer,
                                        exclude_query, exclude_buffer)
        print(f"offshore exclusion: dropped {before - len(df)} of {before} cells")
    return df.reset_index(drop=True)


def offshore_zone_coords(cutout, zones, coords_onshore, bathymetry_file=None,
                         zones_layer=None, zones_query=None, share_col=None,
                         threshold=0.01, area_crs=None):
    """Offshore cells from designated offshore wind zones instead of the whole EEZ.

    Every cutout cell a zone polygon overlaps becomes an offshore cell with
    'availability' = zone area inside the cell / cell area, times the zone's
    `share_col` value if given (e.g. the usable share of a coarse zone outline).
    calculate_offshore_potentials then counts only that part of the cell. Cells are
    taken from the grid, so zones in narrow bays whose cell centre lies on land
    still count. Region = the zone's 'region' column when the zones file has one
    (zones of regions outside the run are dropped), else the region of the nearest
    onshore cell; distance in nm, as in get_coords. Depth is sampled inside the zone
    part of the cell, not at the cell centre. Zones must not overlap. Cells below
    `threshold` are dropped.

    Returns get_coords' offshore columns plus 'availability'; use it as
    coords_offshore for the rest of the pipeline, or pass it as the zones of
    calibrate_offshore_sites (offshore_zone_coords= in the potentials functions).
    """
    empty = pd.DataFrame(columns=["x", "y", "coords", "region", "distance", "availability"])
    crs = area_crs or equal_area_crs(cutout.grid)
    grid = cutout.grid[["x", "y", "geometry"]].to_crs(crs)
    z = _load_vector(zones, layer=zones_layer, query=zones_query).to_crs(crs)
    z["_w"] = z[share_col].astype(float) if share_col else 1.0
    z["_owner"] = z["region"] if "region" in z.columns else None
    if "region" in z.columns:
        z = z[z["_owner"].isin(set(coords_onshore["region"]))]
    if z.empty:
        print("Note: no offshore zones for the regions of this run")
        return empty
    parts = gpd.overlay(grid, z[["_w", "_owner", "geometry"]], how="intersection",
                        keep_geom_type=True)
    if parts.empty:
        print("Warning: no cutout cell overlaps the offshore zones")
        return empty
    parts["_a"] = parts.area * parts["_w"]
    parts["_owner"] = parts["_owner"].astype(object).where(parts["_owner"].notna(), "")
    cell_area = grid.set_index(["x", "y"]).area
    df = parts.groupby(["x", "y", "_owner"], as_index=False)["_a"].sum()
    df["availability"] = df["_a"].values / cell_area.loc[list(zip(df["x"], df["y"]))].values
    df = df[df["availability"] >= threshold].drop(columns="_a").reset_index(drop=True)
    df["_owner"] = df["_owner"].where(df["_owner"] != "", None)

    df["coords"] = df["y"].astype(str) + ", " + df["x"].astype(str)
    df = _assign_offshore_region(df, coords_onshore, owner_col="_owner")
    cols = ["x", "y", "coords", "region", "distance"]
    if bathymetry_file is not None and not df.empty:
        # a point inside the largest zone part of each cell (per owning region)
        big = parts.loc[parts.groupby(["x", "y"])["_a"].idxmax()].set_index(["x", "y"])
        pts = big.geometry.representative_point().to_crs("EPSG:4326")
        pts = pts.loc[list(zip(df["x"], df["y"]))]
        df["depth"] = _sample_depth(bathymetry_file, pts.x.values, pts.y.values)
        cols.append("depth")
    print(f"offshore zones: {len(df)} cells, {df['availability'].sum():.2f} cell-equivalents")
    out = df[cols + ["availability"]]
    # the zones file, for the potentials run-info sidecar; never written to a CSV
    out.attrs["zones_file"] = ("<GeoDataFrame>" if isinstance(zones, gpd.GeoDataFrame)
                               else str(zones))
    return out


def _offshore_target(spec):
    """(gw, basis) from an offshore_targets entry: a number (a 2050 target) or a
    dict {'gw': .., 'basis': '2050' | 'latest'}; (None, None) for no target."""
    if spec is None:
        return None, None
    if isinstance(spec, dict):
        gw = spec.get("gw")
        if gw is None or pd.isna(gw):
            return None, None
        return float(gw), str(spec.get("basis", "2050"))
    return float(spec), "2050"


def calibrate_offshore_sites(cutout, coords_eez, coords_zones=None, targets=None,
                             cap_per_sqkm=5, percent_available=0.1,
                             zone_percent_available=1.0, headroom=2.0, area_crs=None):
    """Size each region's offshore sites to a capacity target, zones first.

    coords_eez   : usable EEZ cells (usable_offshore_coords output, with depth_class).
    coords_zones : usable designated-zone cells (offshore_zone_coords, then the depth
                   filter), 'availability' = zone share of the cell. Optional.
    targets      : {region: target}; a target is a number (a 2050 target in GW) or
                   {'gw': .., 'basis': '2050' | 'latest'} ('latest' = the latest
                   official target before 2050). load_offshore_targets builds it.

    Per region, the potential T is
      - the 2050 target, where there is one;
      - else max(`headroom` x latest target, zone capacity);
      - else, with zones but no target, `headroom` x zone capacity;
      - else unchanged: the whole-EEZ potential (cell area x percent_available).
    Zone capacity = zone area x cap_per_sqkm x zone_percent_available. If T is below
    it, every zone is scaled down by T / zone capacity. Otherwise the zones are used
    in full and the rest goes to the EEZ cells outside the zones, in proportion to
    their whole-EEZ potential and at most each cell's free area x cap_per_sqkm. A
    target above even that is capped, with a warning.

    Returns (sites, summary). sites: one row per (cell, source) with 'source'
    ('zone' / 'eez'), 'capacity_gw' and 'availability' (share of the cell used);
    calculate_offshore_potentials sums 'capacity_gw' and the offshore profiles are
    weighted by it. A cell can have a zone row and an eez row. summary: one row per
    region with the target, zone and EEZ capacity, and the result.
    """
    targets = targets or {}
    area = (cutout.grid.set_index(["y", "x"])
            .to_crs(area_crs or equal_area_crs(cutout.grid)).area / 1e6).rename("_area")

    def _lookup(value, c):
        return value.get(c, 0) if isinstance(value, dict) else value

    def _prep(df):
        if df is None or len(df) == 0:
            return None
        df = df.merge(area.reset_index(), on=["y", "x"], how="inner").reset_index(drop=True)
        if "depth_class" not in df.columns:
            df["depth_class"] = "all"
        df["_cap"] = [_lookup(cap_per_sqkm, str(c)) for c in df["depth_class"]]
        df["_pct"] = [_lookup(percent_available, str(c)) for c in df["depth_class"]]
        return df

    eez = _prep(coords_eez)
    zon = _prep(coords_zones)
    regions = sorted(set(eez["region"] if eez is not None else [])
                     | set(zon["region"] if zon is not None else []))
    sites, rows = [], []
    for reg in regions:
        e = eez[eez["region"] == reg].copy() if eez is not None else None
        z = zon[zon["region"] == reg].copy() if zon is not None else None
        if z is not None and len(z):
            z["capacity_gw"] = z["_area"] * z["availability"] * z["_cap"] * zone_percent_available / 1000
            # zone share of each cell, so the EEZ headroom only uses the rest
            zshare = z.groupby(["x", "y"])["availability"].sum()
        else:
            z, zshare = None, pd.Series(dtype=float)
        Z = float(z["capacity_gw"].sum()) if z is not None else 0.0
        if e is not None and len(e):
            free = 1 - zshare.reindex(list(zip(e["x"], e["y"]))).fillna(0).clip(0, 1).values
            e["_whole"] = e["_area"] * e["_cap"] * e["_pct"] * free / 1000
            e["_max"] = e["_area"] * e["_cap"] * free / 1000
        else:
            e = None
        E = float(e["_whole"].sum()) if e is not None else 0.0
        Emax = float(e["_max"].sum()) if e is not None else 0.0

        gw, basis = _offshore_target(targets.get(reg))
        if basis == "2050":
            T, rule = gw, "2050 target"
        elif basis is not None:
            T, rule = max(headroom * gw, Z), f"max({headroom:g} x latest target, zones)"
        elif Z > 0:
            T, rule = headroom * Z, f"{headroom:g} x zones"
        else:
            T, rule = E, "whole EEZ"

        note = ""
        if T <= Z and Z > 0:
            z["capacity_gw"] *= T / Z
            if e is not None:
                e["capacity_gw"] = 0.0
        else:
            R = T - Z if rule != "whole EEZ" else E
            if e is None or R <= 0:
                if e is not None:
                    e["capacity_gw"] = 0.0
                if R > 1e-6:
                    note = f"no EEZ cells for the remaining {R:.1f} GW"
            elif rule == "whole EEZ":
                e["capacity_gw"] = e["_whole"]
            else:
                if R > Emax:
                    note = (f"target needs {R:.1f} GW beyond the zones but the free EEZ "
                            f"holds {Emax:.1f} GW at {cap_per_sqkm} MW/km2; capped")
                    R = Emax
                # water-filling: share R in proportion to _whole, each cell at most _max
                alloc = np.zeros(len(e))
                w, cap_ = e["_whole"].values, e["_max"].values
                open_ = w > 0
                rem = R
                for _ in range(len(e) + 1):
                    if rem <= 1e-9 or not open_.any():
                        break
                    s = rem / w[open_].sum()
                    trial = np.where(open_, alloc + s * w, alloc)
                    over = open_ & (trial >= cap_)
                    if not over.any():
                        alloc = trial
                        break
                    alloc[over] = cap_[over]
                    open_ &= ~over
                    rem = R - alloc.sum()
                e["capacity_gw"] = alloc
        if note:
            print(f"Warning ({reg}): {note}")

        for df, src in ((z, "zone"), (e, "eez")):
            if df is None:
                continue
            df = df[df["capacity_gw"] > 1e-9].copy()
            df["source"] = src
            df["availability"] = df["capacity_gw"] * 1000 / (df["_area"] * df["_cap"])
            sites.append(df)
        used = {s: float(d["capacity_gw"].sum()) for d, s in ((z, "zone"), (e, "eez"))
                if d is not None}
        rows.append({"region": reg, "rule": rule, "target_gw": gw,
                     "target_basis": basis, "zones_gw": round(Z, 2),
                     "whole_eez_gw": round(E, 2), "potential_gw": round(sum(used.values()), 2),
                     "from_zones_gw": round(used.get("zone", 0), 2),
                     "from_eez_gw": round(used.get("eez", 0), 2), "note": note})

    drop = ["_area", "_cap", "_pct", "_whole", "_max"]
    out = (pd.concat(sites, ignore_index=True).drop(columns=drop, errors="ignore")
           if sites else pd.DataFrame(columns=list(coords_eez.columns if coords_eez is not None
                                                   else []) + ["source", "capacity_gw"]))
    summary = pd.DataFrame(rows)
    if len(summary):
        print(summary[["region", "rule", "target_gw", "zones_gw", "whole_eez_gw",
                       "potential_gw"]].to_string(index=False))
    return out, summary


def load_offshore_targets(path="geodata/config/offshore_targets.csv", hub=None,
                          regions=None, region_of=None):
    """Offshore wind targets as calibrate_offshore_sites' `targets` dict.

    The CSV has one row per code (a country, or a state for sub-national targets) with
    target_2050_gw and latest_target_gw (+ year, source). A row with a 2050 target
    gives {'gw': target_2050_gw, 'basis': '2050'}, else one with a latest target
    {'gw': latest_target_gw, 'basis': 'latest'}; rows with neither are skipped.
    The model region of a row is region_of[code] if given, else the CSV's 'region'
    column, else the code itself (e.g. US states carry their RTO region). Targets of
    one region are summed: '2050' when every row has a 2050 target, else 'latest'
    with each row's latest-or-2050 figure. `hub` keeps the rows of that hub (codes
    repeat across hubs: ME is Montenegro and Maine); `regions` keeps those regions.
    """
    t = pd.read_csv(path, comment="#")
    if hub is not None and "hub" in t.columns:
        t = t[t["hub"] == hub]
    out = {}
    for _, r in t.iterrows():
        code = r["code"]
        csv_reg = r.get("region")
        reg = (region_of or {}).get(code, csv_reg if isinstance(csv_reg, str) and csv_reg else code)
        if regions is not None and reg not in regions:
            continue
        t50, tl = r.get("target_2050_gw"), r.get("latest_target_gw")
        if pd.notna(t50):
            item = (float(t50), "2050")
        elif pd.notna(tl):
            item = (float(tl), "latest")
        else:
            continue
        out.setdefault(reg, []).append(item)
    res = _OffshoreTargets()
    for reg, items in out.items():
        bases = {b for _, b in items}
        basis = "2050" if bases == {"2050"} else "latest"
        res[reg] = {"gw": sum(g for g, _ in items), "basis": basis}
    res.source = {"path": str(path), "hub": hub}
    return res


class _OffshoreTargets(dict):
    """The targets dict of load_offshore_targets; `.source` = the file it came from
    (recorded in the potentials run-info sidecar). Behaves as a plain dict."""
    source = None


_DEPTH_COLORS = {"shallow": "#86b6ef", "transitional": "#2a78d6", "deep": "#104281"}
_ZONE_COLOR = "#eb6834"      # designated zones (orange)
_EEZ_CELL_COLOR = "#eda100"  # EEZ cells outside the zones (yellow, dashed)


def plot_offshore_map(coords_offshore, shapes=None, offshore_file=None,
                      color_by="depth_class", size=8, point_size=6, zones=None,
                      save_path=None):
    """Map the usable offshore cells, coloured by depth class (or region).

    coords_offshore : offshore cells from get_coords / usable_offshore_coords /
                      calibrate_offshore_sites (needs x, y and the color_by column).
    shapes          : optional onshore region polygons to draw for context.
    offshore_file   : optional EEZ geojson to outline the offshore zone.
    color_by        : 'depth_class' (default) or 'region'.
    zones           : optional designated-zone polygons, drawn filled in orange.
    With a 'source' column (calibrated sites), cells sited in a designated zone are
    filled markers and cells sited on the EEZ outside the zones hollow ones, sized by
    their capacity. offshore_file / shapes may be paths or GeoDataFrames.
    save_path       : optional PNG path (save_figure). Returns the Axes.
    """
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    df = coords_offshore.copy()
    if color_by == "depth_class" and "depth_class" not in df.columns and "depth" in df.columns:
        df = usable_offshore_coords(df)

    pts = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df["x"], df["y"]),
                           crs="EPSG:4326")

    fig, ax = plt.subplots(figsize=(size, size))
    handles = []
    if offshore_file is not None:
        _as_gdf(offshore_file).to_crs("EPSG:4326").boundary.plot(
            ax=ax, edgecolor="#8a8984", linewidth=0.6, linestyle="--")
        handles.append(Line2D([], [], color="#8a8984", linewidth=0.6, linestyle="--",
                              label="EEZ boundary"))
    if shapes is not None:
        shapes.to_crs("EPSG:4326").boundary.plot(ax=ax, edgecolor="grey", linewidth=0.5)
    if zones is not None:
        _load_vector(zones).to_crs("EPSG:4326").plot(ax=ax, color=_ZONE_COLOR, alpha=0.35,
                                                     edgecolor=_ZONE_COLOR, linewidth=0.6)
        handles.append(Patch(facecolor=_ZONE_COLOR, alpha=0.35, edgecolor=_ZONE_COLOR,
                             label="designated zones"))

    has_src = "source" in pts.columns
    if has_src and "capacity_gw" in pts.columns and len(pts):
        c = pts["capacity_gw"].astype(float)
        pts["_ms"] = point_size * (0.5 + 3.5 * (c / c.max()) ** 0.5)
    else:
        pts["_ms"] = point_size
    if color_by in pts.columns:
        keys = ([k for k in _DEPTH_COLORS if k in set(pts[color_by].astype(str))]
                if color_by == "depth_class"
                else sorted(pts[color_by].dropna().astype(str).unique()))
        for key in keys:
            grp = pts[pts[color_by].astype(str) == key]
            col = _DEPTH_COLORS.get(key) if color_by == "depth_class" else None
            if has_src:
                z, e = grp[grp["source"] == "zone"], grp[grp["source"] != "zone"]
                if len(e):
                    e.plot(ax=ax, markersize=e["_ms"], facecolor="none",
                           edgecolor=col or "#52514e", linewidth=0.5, zorder=3)
                if len(z):
                    z.plot(ax=ax, markersize=z["_ms"], color=col, edgecolor="#0b0b0b",
                           linewidth=0.3, zorder=4)
            else:
                grp.plot(ax=ax, markersize=grp["_ms"], color=col, zorder=4)
            handles.append(Line2D([], [], marker="o", linestyle="", color=col or "#52514e",
                                  label=str(key)))
        if has_src:
            handles += [Line2D([], [], marker="o", linestyle="", color="#52514e",
                               label="sited in a zone (filled)"),
                        Line2D([], [], marker="o", linestyle="", markerfacecolor="none",
                               markeredgecolor="#52514e", label="sited on the EEZ (hollow)")]
    elif len(pts):   # an empty frame cannot be drawn (geopandas: no aspect)
        pts.plot(ax=ax, markersize=pts["_ms"])
    if handles:
        ax.legend(handles=handles, fontsize=8, loc="best")
    if len(pts):
        # frame the sites, not the whole EEZ (a hub EEZ reaches Greenland)
        x0, y0, x1, y1 = pts.total_bounds
        pad = max(1.0, 0.05 * max(x1 - x0, y1 - y0))
        ax.set_xlim(x0 - pad, x1 + pad)
        ax.set_ylim(y0 - pad, y1 + pad)
        ax.set_aspect(1 / np.cos(np.deg2rad((y0 + y1) / 2)))
    title = f"Usable offshore cells by {color_by}"
    if has_src and "capacity_gw" in pts.columns:
        zgw = pts.loc[pts["source"] == "zone", "capacity_gw"].sum()
        egw = pts.loc[pts["source"] != "zone", "capacity_gw"].sum()
        title += f"\n{zgw:.1f} GW in zones, {egw:.1f} GW on the EEZ (marker size ~ capacity)"
    ax.set_title(title, fontsize=10)
    if save_path:
        save_figure(fig, save_path)
    return ax


def plot_offshore_bathymetry(offshore_file, bathymetry_file, geo_file=None, regions=None,
                             cutout_north_west=None, cutout_south_east=None,
                             dx=0.25, dy=0.25, zones=None, shallow_max=30,
                             transitional_max=60, floating_max=1000, extent=None,
                             size=10, natural_earth_dataset="admin_0_map_units",
                             show_eez_cells=True, offshore_query=None, save_path=None):
    """Map water depth, the EEZ and the offshore cells before the cutout is downloaded.

    Takes the same extent/resolution arguments as estimate_cutout_size. Sea is shaded
    by depth, in bands that include the depth-class limits, and faded outside the
    EEZ (offshore_file). The dashed box is the
    cutout extent: EEZ waters outside it get no offshore cells. Available cells, drawn
    at cell size, are the cells get_coords + usable_offshore_coords keep (centre in the
    EEZ and off the region polygons, 0 < depth <= floating_max), outlined dashed in
    yellow. With `zones` (the offshore_zone_coords input) the zones are drawn filled
    in orange with the cells they overlap outlined solid; the yellow dashed EEZ cells
    are then the ones outside the zones, where calibrate_offshore_sites puts any
    capacity beyond the zones (show_eez_cells=False hides them). `extent` =
    (minx, miny, maxx, maxy) zooms in; default: cutout + EEZ.

    Several maps in a row (e.g. one per region): pass offshore_file and geo_file as
    GeoDataFrames read once (gpd.read_file) instead of paths, so the large EEZ file
    is not re-read on every call. offshore_query: optional pandas query on the EEZ
    rows (python engine), e.g. "name.str.contains('German')" for one country's EEZ;
    the cells, the EEZ shading and the 'outside the cutout' share then refer to that
    EEZ only (with `regions`, an EEZ 'region' column already limits the cells to
    those regions' waters). Frame one region with `extent`. save_path: optional PNG
    path. Returns the Axes.
    """
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    from shapely.geometry import box
    from rasterio import features
    from rasterio.transform import from_bounds
    import textwrap

    minx, miny, maxx, maxy = _determine_cutout_bounds(
        regions=regions, geo_file=geo_file, cutout_north_west=cutout_north_west,
        cutout_south_east=cutout_south_east, natural_earth_dataset=natural_earth_dataset)
    g = atlite_get_coords(x=slice(minx, maxx), y=slice(miny, maxy), time="2013-01-01",
                          dx=dx, dy=dy)
    gx, gy = g["x"].values, g["y"].values
    xx, yy = np.meshgrid(gx, gy)
    pts = gpd.GeoDataFrame({"x": xx.ravel(), "y": yy.ravel()},
                           geometry=gpd.points_from_xy(xx.ravel(), yy.ravel()),
                           crs="EPSG:4326")

    def cells(df):
        return gpd.GeoSeries([box(x - dx / 2, y - dy / 2, x + dx / 2, y + dy / 2)
                              for x, y in zip(df["x"], df["y"])], crs="EPSG:4326")

    eez = _as_gdf(offshore_file).to_crs("EPSG:4326")
    if offshore_query:
        eez = eez.query(offshore_query, engine="python")
    shapes = _as_gdf(geo_file).to_crs("EPSG:4326") if geo_file is not None else None
    # EEZ / zones carrying a 'region' column: only the selected regions' parts count
    eez_run = eez
    if regions and "region" in eez.columns:
        eez_run = eez[eez["region"].isin(regions) | eez["region"].isna()]

    sea = gpd.sjoin(pts, eez_run[["geometry"]], how="inner", predicate="within")
    sea = sea[~sea.index.duplicated()][["x", "y", "geometry"]]
    if shapes is not None:
        on_land = gpd.sjoin(sea, shapes[["geometry"]], how="inner", predicate="within")
        sea = sea.drop(on_land.index.unique())
    sea["depth"] = _sample_depth(bathymetry_file, sea["x"].values, sea["y"].values)
    sea = sea[(sea["depth"] > 0) & (sea["depth"] <= floating_max)]
    eez_cells = gpd.GeoDataFrame(sea[["x", "y"]], geometry=cells(sea).values, crs="EPSG:4326")

    zone_cells = None
    if zones is not None:
        z = _load_vector(zones).to_crs("EPSG:4326")
        if regions and "region" in z.columns:
            z = z[z["region"].isin(regions)]
        if z.empty:   # no zone in the selected regions: map as without zones
            zones = None
    if zones is not None:
        zb = z.total_bounds
        cand = pts.cx[zb[0] - dx:zb[2] + dx, zb[1] - dy:zb[3] + dy]
        cand = gpd.GeoDataFrame(cand[["x", "y"]], geometry=cells(cand).values, crs="EPSG:4326")
        zone_cells = cand.loc[gpd.sjoin(cand, z[["geometry"]],
                                        predicate="intersects").index.unique()]
        zkeys = set(zip(zone_cells["x"], zone_cells["y"]))
        eez_cells = eez_cells[[k not in zkeys for k in zip(eez_cells["x"], eez_cells["y"])]]

    # share of the EEZ outside the cutout: the selected regions' waters (eez_run), not
    # the whole hub EEZ (with regions=["SG"] the APAC EEZ is ~100 % outside)
    if len(eez_run):
        acrs = equal_area_crs(eez_run)
        eez_area = eez_run.to_crs(acrs).area.sum()
        inside = eez_run.clip(box(gx.min() - dx / 2, gy.min() - dy / 2,
                                  gx.max() + dx / 2, gy.max() + dy / 2)).to_crs(acrs).area.sum()
        outside = 1 - inside / eez_area if eez_area > 0 else 0.0
    else:
        outside = 0.0

    if extent is None:
        e = eez.total_bounds
        extent = (min(minx, e[0]) - 0.5, min(miny, e[1]) - 0.5,
                  max(maxx, e[2]) + 0.5, max(maxy, e[3]) + 0.5)
    x0, y0, x1, y1 = extent

    # depth bands: the class limits plus a few for the open ocean
    bounds = sorted({0, shallow_max, transitional_max, 200, 500, floating_max, 2000, 4000})
    ramp = ["#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec", "#5598e7",
            "#3987e5", "#2a78d6", "#256abf", "#1c5cab", "#184f95", "#104281"]
    n = len(bounds) - 1
    cmap = ListedColormap([ramp[i] for i in np.linspace(0, len(ramp) - 1, n).round().astype(int)])
    cmap.set_over("#0d366b")
    norm = BoundaryNorm(bounds, n)

    fig, ax = plt.subplots(figsize=(size, size))
    ax.set_facecolor("#fcfcfb")
    land = gpd.read_file(shpreader.natural_earth(resolution="110m", category="cultural",
                                                 name="admin_0_countries"))
    land.plot(ax=ax, color="#e6e4df", edgecolor="none", zorder=1)

    with xr.open_dataset(bathymetry_file) as bds:
        zname, latname, lonname = _bathymetry_names(bds)
        elev = bds[zname].transpose(latname, lonname)
        lat = elev[latname].values
        blon = elev[lonname].values
        res = abs(blon[1] - blon[0])
        gap = (blon.min() - res > x0 or blon.max() + res < x1 or
               lat.min() - res > y0 or lat.max() + res < y1)
        elev = elev.sel(**{latname: slice(y0, y1) if lat[0] < lat[-1] else slice(y1, y0),
                           lonname: slice(x0, x1)})
        step = max(1, int(np.ceil(max(elev.shape) / 1500)))
        elev = elev[::step, ::step].load()
    depth = -elev.values.astype(float)
    lon, lat = elev[lonname].values, elev[latname].values
    # EEZ mask on the bathymetry grid: full colour inside, faded outside
    h, w = depth.shape
    hx, hy = (lon.max() - lon.min()) / max(w - 1, 1) / 2, (lat.max() - lat.min()) / max(h - 1, 1) / 2
    in_eez = features.geometry_mask(
        eez.geometry, (h, w),
        from_bounds(lon.min() - hx, lat.min() - hy, lon.max() + hx, lat.max() + hy, w, h),
        invert=True)
    if lat[0] < lat[-1]:
        in_eez = in_eez[::-1]
    sea = depth > 0
    mesh = ax.pcolormesh(lon, lat, np.ma.masked_where(~(sea & in_eez), depth), cmap=cmap,
                         norm=norm, shading="nearest", zorder=2, rasterized=True)
    ax.pcolormesh(lon, lat, np.ma.masked_where(~(sea & ~in_eez), depth), cmap=cmap,
                  norm=norm, shading="nearest", alpha=0.35, zorder=2, rasterized=True)

    if shapes is not None:
        shapes.cx[x0:x1, y0:y1].boundary.plot(ax=ax, color="#8a8984", linewidth=0.4, zorder=3)
    eez_label = (f"EEZ cells outside the zones ({len(eez_cells)})" if zones is not None
                 else f"EEZ cells, 0-{floating_max} m deep ({len(eez_cells)})")
    if show_eez_cells and len(eez_cells):
        eez_cells.plot(ax=ax, facecolor="none", edgecolor=_EEZ_CELL_COLOR, linewidth=0.6,
                       linestyle=(0, (2, 1.5)), zorder=5)
    handles = ([Patch(facecolor="none", edgecolor=_EEZ_CELL_COLOR, linestyle="--",
                      label=eez_label)] if show_eez_cells else [])
    if zones is not None:
        z.plot(ax=ax, color=_ZONE_COLOR, edgecolor="none", zorder=6)
        if len(zone_cells):   # an empty frame cannot be drawn (geopandas: no aspect)
            zone_cells.plot(ax=ax, facecolor="none", edgecolor="#0b0b0b", linewidth=0.7,
                            zorder=7)
        handles += [Patch(color=_ZONE_COLOR, label="designated zones"),
                    Patch(facecolor="none", edgecolor="#0b0b0b",
                          label=f"cells overlapping a zone ({len(zone_cells)})")]
        what = (f"{len(zone_cells)} cells overlap the designated zones; "
                f"{len(eez_cells)} further EEZ cells 0-{floating_max} m deep")
    else:
        what = f"{len(eez_cells)} available cells (in the EEZ, 0-{floating_max} m deep)"
    ax.add_patch(Rectangle((gx.min() - dx / 2, gy.min() - dy / 2),
                           gx.max() - gx.min() + dx, gy.max() - gy.min() + dy,
                           facecolor="none", edgecolor="#0b0b0b", linewidth=1.2,
                           linestyle="--", zorder=7))
    handles = [Patch(color="#3987e5", label="EEZ (faded outside)"),
               Line2D([], [], color="#0b0b0b", linewidth=1.2, linestyle="--",
                      label=f"cutout extent ({len(gx)} x {len(gy)} cells)")] + handles
    if gap:
        handles.append(Patch(facecolor="#fcfcfb", edgecolor="#8a8984", linewidth=0.5,
                             label="no bathymetry data"))
    ax.legend(handles=handles, loc="lower left", fontsize=8, framealpha=0.9)

    cb = fig.colorbar(mesh, ax=ax, extend="max", ticks=bounds, shrink=0.6, pad=0.02)
    cb.set_label("water depth [m]", fontsize=8)
    cb.ax.tick_params(labelsize=8)

    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect(1 / np.cos(np.deg2rad((y0 + y1) / 2)))
    ax.tick_params(labelsize=8, colors="#52514e")
    ax.set_xlabel("lon", fontsize=8); ax.set_ylabel("lat", fontsize=8)
    sub = textwrap.fill(
        f"Cutout {len(gx)} x {len(gy)} cells at {dx} x {dy} deg; {outside:.0%} of the EEZ "
        f"lies outside it. {what[0].upper() + what[1:]}. Depth classes: shallow <= "
        f"{shallow_max} m, transitional <= {transitional_max} m, deep (floating) <= "
        f"{floating_max} m.", width=int(size * 11))
    ax.set_title("Offshore: water depth, EEZ and available cells", loc="left",
                 fontsize=11, pad=8 + 11 * (sub.count("\n") + 1))
    ax.text(0, 1.01, sub, transform=ax.transAxes, fontsize=8, color="#52514e",
            va="bottom")

    print(f"cutout: {len(gx)} x {len(gy)} cells at {dx} x {dy} deg")
    print(f"offshore: {what}")
    if outside > 0.005:
        print(f"Note: {outside:.0%} of the EEZ area lies outside the cutout and gets no cells")
    if save_path:
        save_figure(fig, save_path)
    return ax



































def plot_usable_coords(coords, shapes=None, boundary_file=None, color_by="availability",
                       categories=None, title=None, size=8, point_size=6, cmap="viridis",
                       regions=None, region_col="region", extent=None, pad=0.5,
                       boundary_query=None, mark_outside_boundary=False,
                       exclusion=None, exclusion_layer=None, exclusion_query=None,
                       exclusion_label="excluded areas", boundary_label=None,
                       save_path=None):
    """Map usable cells (onshore / rooftop / offshore) colour-coded.

    Generic version of plot_offshore_map for any usable-coords frame returned by
    the GIS step (coords_onshore_usable, coords_rooftop_usable, coords_offshore_usable).

    coords        : DataFrame with x, y and the color_by column.
    shapes        : optional region polygons drawn as grey outlines for context.
    boundary_file : optional vector file (e.g. EEZ geojson) outlined in blue; a path or
                    an already loaded GeoDataFrame.
    color_by      : column to colour by. Continuous (e.g. 'availability') -> colourbar;
                    categorical (e.g. 'category', 'depth_class', 'region') -> legend.
    categories    : optional [coords, category] DataFrame (from a CF function called
                    with return_categories=True). Merged on 'coords' and used as the
                    colour column; pass color_by='category' to colour inf/avg/opt.
    title         : plot title (auto-generated if None).

    Framing one region (all optional; without them the map is drawn as before):
    regions       : region code or list; keeps only the cells whose `region_col` is in
                    it and frames the map on those regions' polygons (from `shapes`,
                    indexed by region or with a `region_col` column), their cells and
                    the selected boundary, +- `pad` degrees. All `shapes` are still
                    outlined for context.
    extent        : (lon_min, lat_min, lon_max, lat_max); overrides the frame.
    boundary_query: pandas query (python engine) on the boundary rows, e.g.
                    "name.str.contains('Singapor')" to outline one country's EEZ.
                    The other boundary rows stay as thin light outlines.
    boundary_label: legend name of the selected boundary, e.g. 'Singaporean EEZ'.
    mark_outside_boundary : cells whose centre lies outside the (selected) boundary
                    are drawn as grey crosses, with their count in the legend.
    exclusion     : optional exclusion polygons (path or GeoDataFrame; with
                    exclusion_layer / exclusion_query as in usable_offshore_coords)
                    shaded light red in the frame, labelled `exclusion_label`.
    save_path     : optional PNG path (save_figure).
    An empty selection draws the frame with the note 'no usable cells'.
    Returns the Axes.
    """
    import pandas as pd
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    df = coords.copy()
    if categories is not None and "coords" in df.columns:
        df = df.merge(categories[["coords", "category"]], on="coords", how="left")
    if regions is not None:
        regions = [regions] if isinstance(regions, str) else list(regions)
        if region_col in df.columns:
            df = df[df[region_col].isin(regions)]
    if color_by not in df.columns:
        # fall back to a sensible default per coord type
        for alt in ("availability", "depth_class", "region"):
            if alt in df.columns:
                color_by = alt
                break
    pts = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df["x"], df["y"]),
                           crs="EPSG:4326")

    boundary = boundary_rest = None
    if boundary_file is not None:
        boundary = _as_gdf(boundary_file).to_crs("EPSG:4326")
        if boundary_query:
            _all = boundary
            boundary = _all.query(boundary_query, engine="python")
            boundary_rest = _all.drop(index=boundary.index)
    shp = shapes.to_crs("EPSG:4326") if shapes is not None else None

    # frame: explicit extent, else the selected regions (+ their cells and boundary)
    frame = None
    if extent is not None:
        frame = tuple(float(v) for v in extent)
    elif regions is not None:
        parts = []
        if shp is not None:
            sel = (shp[shp[region_col].isin(regions)] if region_col in shp.columns
                   else shp.loc[shp.index.intersection(regions)])
            if len(sel):
                parts.append(sel.total_bounds)
        if len(pts):
            parts.append(pts.total_bounds)
        if boundary is not None and boundary_query and len(boundary):
            parts.append(boundary.total_bounds)
        if parts:
            parts = np.array(parts)
            frame = (parts[:, 0].min() - pad, parts[:, 1].min() - pad,
                     parts[:, 2].max() + pad, parts[:, 3].max() + pad)

    fig, ax = plt.subplots(figsize=(size, size))
    extra_handles = []
    if exclusion is not None:
        excl = _load_vector(exclusion, layer=(exclusion_layer if not isinstance(
            exclusion, gpd.GeoDataFrame) else None), query=exclusion_query).to_crs("EPSG:4326")
        if frame is not None:
            excl = excl.cx[frame[0]:frame[2], frame[1]:frame[3]]
        if len(excl):
            excl.plot(ax=ax, facecolor="#d73027", edgecolor="#d73027", alpha=0.25,
                      linewidth=0.3)
        extra_handles.append(Patch(facecolor="#d73027", edgecolor="#d73027", alpha=0.25,
                                   label=f"{exclusion_label} ({len(excl)})"))
    if boundary_rest is not None and len(boundary_rest):
        _rest = (boundary_rest.cx[frame[0]:frame[2], frame[1]:frame[3]]
                 if frame is not None else boundary_rest)
        if len(_rest):
            _rest.boundary.plot(ax=ax, edgecolor="#9ecae1", linewidth=0.4)
    if boundary is not None and len(boundary):
        boundary.boundary.plot(ax=ax, edgecolor="steelblue", linewidth=0.6)
    if shp is not None:
        shp.boundary.plot(ax=ax, edgecolor="grey", linewidth=0.5)

    outside = pts.iloc[0:0]
    if mark_outside_boundary and boundary is not None and len(pts):
        inside = (pts.within(boundary.union_all()) if len(boundary)
                  else pd.Series(False, index=pts.index))
        outside, pts = pts[~inside], pts[inside]

    if len(pts) == 0:
        pass
    elif color_by in pts.columns and pd.api.types.is_numeric_dtype(pts[color_by]):
        pts.plot(ax=ax, column=color_by, cmap=cmap, markersize=point_size,
                 legend=True, legend_kwds={"label": color_by, "shrink": 0.5})
    elif color_by in pts.columns:
        # fixed colour + order for the inf/avg/opt site quality classes
        cat_colors = {"inf": "#d73027", "avg": "#fee090", "opt": "#1a9850"}
        keys = (["inf", "avg", "opt"] if color_by == "category"
                else sorted(pts[color_by].dropna().astype(str).unique()))
        for key in keys:
            grp = pts[pts[color_by].astype(str) == key]
            if len(grp):
                grp.plot(ax=ax, markersize=point_size, label=str(key),
                         color=cat_colors.get(key))
        if not (mark_outside_boundary or extra_handles or boundary_label):
            ax.legend(title=color_by, fontsize=8)
    else:
        pts.plot(ax=ax, markersize=point_size)

    if len(outside):
        outside.plot(ax=ax, marker="x", color="#7f7f7f", markersize=point_size * 3,
                     linewidth=0.8)
    if mark_outside_boundary or extra_handles or boundary_label:
        handles, _labels = ax.get_legend_handles_labels()
        if boundary_label and boundary is not None:
            handles.append(Line2D([], [], color="steelblue", linewidth=0.8,
                                  label=boundary_label))
        if mark_outside_boundary and boundary is not None:
            handles.append(Line2D([], [], marker="x", color="#7f7f7f", linestyle="none",
                                  label=f"outside {boundary_label or 'the boundary'} "
                                        f"({len(outside)})"))
        handles += extra_handles
        if handles:
            ax.legend(handles=handles, title=color_by, fontsize=8)

    if frame is not None:
        ax.set_xlim(frame[0], frame[2])
        ax.set_ylim(frame[1], frame[3])
    n_cells = len(pts) + len(outside)
    if n_cells == 0:
        ax.text(0.5, 0.04, "no usable cells", transform=ax.transAxes, ha="center",
                va="bottom", fontsize=11, color="#52514e")
    ax.set_title(title or f"Usable cells ({n_cells}) by {color_by}")
    ax.set_xlabel("lon"); ax.set_ylabel("lat")
    if save_path:
        save_figure(fig, save_path)
    return ax


def plot_offshore_constraints(cells, offshore_file, region, shapes=None, owner_col="region",
                              owner_labels=None, extent=None, dx=None, dy=None,
                              exclusion=None, exclusion_layer=None, exclusion_query=None,
                              exclusion_label="marine protected areas (excluded)",
                              context=None, context_layer=None, context_query=None,
                              context_label="other protected areas (not excluded)",
                              title=None, size=9, save_path=None):
    """Map where offshore cells lie relative to a region's own waters.

    Ownership comes from the EEZ file's `owner_col` column ('region', as written by
    build_eez_europe.py / build_eez_apac.py), the same column get_coords uses to give
    each offshore cell to its owner.

    cells        : offshore cells with x, y (e.g. get_coords' coords_offshore, the
                   usable / calibrated sites, or any candidate cells), drawn at cell
                   size and coloured by the owner of the EEZ polygon their centre is in.
    region       : the region whose waters are outlined thick (its EEZ polygons).
    owner_labels : optional {owner code: label} for the legend, e.g. {"MY": "Malaysia"}.
    shapes       : optional region polygons, drawn as land (light grey).
    exclusion    : optional excluded areas (path or GeoDataFrame, with _layer/_query as
                   in usable_offshore_coords), shaded red; cells whose centre lies in
                   them are not counted as allowed.
    context      : optional further areas to show but not exclude (outlined, hatched).
    extent       : (lon_min, lat_min, lon_max, lat_max); default: the cells +- 0.5 deg.
    The line under the title states the allowed cells: centre in the region's own
    waters and not in `exclusion`, with their depth classes when the cells carry
    'depth_class'. save_path: optional PNG path. Returns the Axes.
    """
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    from shapely.geometry import box

    eez = _as_gdf(offshore_file).to_crs("EPSG:4326")
    if owner_col not in eez.columns:
        raise ValueError(f"EEZ file has no owner column {owner_col!r} (build it with "
                         "build_eez_<hub>.py, which writes 'region')")
    labels = dict(owner_labels or {})
    df = pd.DataFrame(cells).copy()
    xs, ys = np.sort(df["x"].unique()), np.sort(df["y"].unique())
    dx = dx or (float(np.min(np.diff(xs))) if len(xs) > 1 else 0.25)
    dy = dy or (float(np.min(np.diff(ys))) if len(ys) > 1 else dx)
    if extent is None:
        extent = (df["x"].min() - 0.5, df["y"].min() - 0.5, df["x"].max() + 0.5, df["y"].max() + 0.5)
    x0, y0, x1, y1 = (float(v) for v in extent)
    frame = box(x0, y0, x1, y1)

    pts = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df["x"], df["y"]), crs="EPSG:4326")
    hit = gpd.sjoin(pts[["geometry"]],
                    eez[[owner_col, "geometry"]].rename(columns={owner_col: "_owner"}),
                    how="left", predicate="within")
    pts["_owner"] = hit[~hit.index.duplicated(keep="first")]["_owner"].reindex(pts.index).values
    excl = None
    if exclusion is not None:
        excl = _load_vector(exclusion, layer=(exclusion_layer if not isinstance(
            exclusion, gpd.GeoDataFrame) else None), query=exclusion_query).to_crs("EPSG:4326")
        excl = excl[excl.intersects(frame)]
    in_excl = (pts.within(excl.union_all()) if excl is not None and len(excl)
               else pd.Series(False, index=pts.index))
    in_own = pts["_owner"] == region
    allowed = pts[in_own & ~in_excl]

    fig, ax = plt.subplots(figsize=(size, size))
    ax.set_facecolor("#fcfcfb")
    handles = []
    if shapes is not None:
        shp = _as_gdf(shapes).to_crs("EPSG:4326")
        shp = shp[shp.intersects(frame)]
        if len(shp):
            shp.plot(ax=ax, color="#e6e4df", edgecolor="#8a8984", linewidth=0.4, zorder=1)
            handles.append(Patch(facecolor="#e6e4df", edgecolor="#8a8984",
                                 label="land (region polygons)"))
    if excl is not None and len(excl):
        excl.plot(ax=ax, facecolor="#d73027", edgecolor="#d73027", alpha=0.25, linewidth=0.3,
                  zorder=2)
    if excl is not None:
        handles.append(Patch(facecolor="#d73027", edgecolor="#d73027", alpha=0.25,
                             label=f"{exclusion_label} ({len(excl)})"))
    if context is not None:
        ctx = _load_vector(context, layer=(context_layer if not isinstance(
            context, gpd.GeoDataFrame) else None), query=context_query).to_crs("EPSG:4326")
        ctx = ctx[ctx.intersects(frame)]
        if len(ctx):
            ctx.plot(ax=ax, facecolor="none", edgecolor="#7f7f7f", hatch="///", linewidth=0.5,
                     zorder=2)
        handles.append(Patch(facecolor="none", edgecolor="#7f7f7f", hatch="///",
                             label=f"{context_label} ({len(ctx)})"))

    # cells coloured by the owner of their EEZ polygon; own waters in the zone orange
    palette = ["#1f77b4", "#2ca02c", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22"]
    others = sorted(o for o in pts["_owner"].dropna().unique() if o != region)
    colors = {o: palette[i % len(palette)] for i, o in enumerate(others)}
    colors[region] = _ZONE_COLOR
    groups = ([region] if in_own.any() else []) + others
    groups += [None] if pts["_owner"].isna().any() else []
    for o in groups:
        g = pts[pts["_owner"] == o] if o is not None else pts[pts["_owner"].isna()]
        sq = gpd.GeoSeries([box(x - dx / 2, y - dy / 2, x + dx / 2, y + dy / 2)
                            for x, y in zip(g["x"], g["y"])], crs="EPSG:4326")
        c = colors.get(o, "#bdbdbd")
        sq.plot(ax=ax, facecolor=c, edgecolor="white", linewidth=0.3, alpha=0.75, zorder=3)
        lab = labels.get(o, o) if o is not None else "no EEZ polygon (land or outside the file)"
        handles.append(Patch(facecolor=c, edgecolor="white", alpha=0.75,
                             label=f"cells in waters of {lab} ({len(g)})"))

    near = eez[eez.intersects(frame)]
    rest = near[near[owner_col] != region]
    if len(rest):
        rest.boundary.plot(ax=ax, edgecolor="#4f6d8a", linewidth=0.6, linestyle="--", zorder=4)
        handles.append(Line2D([], [], color="#4f6d8a", linewidth=0.6, linestyle="--",
                              label="other EEZ polygons"))
    mine = near[near[owner_col] == region]
    if len(mine):
        mine.boundary.plot(ax=ax, edgecolor="#0b0b0b", linewidth=1.6, zorder=5)
    own_label = labels.get(region, region)
    handles.append(Line2D([], [], color="#0b0b0b", linewidth=1.6,
                          label=f"own waters: {own_label}"))
    for owner, grp in near.groupby(owner_col):
        part = grp.union_all().intersection(frame)
        if part.is_empty:
            continue
        p = part.representative_point()
        ax.annotate(labels.get(owner, owner), (p.x, p.y), fontsize=8, ha="center",
                    color="#0b0b0b" if owner == region else "#4f6d8a", zorder=6,
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none",
                              alpha=0.7))

    by_cls = ""
    if "depth_class" in allowed.columns and len(allowed):
        vc = allowed["depth_class"].astype(str).value_counts()
        by_cls = " (" + ", ".join(f"{vc[k]} {k}" for k in ["shallow", "transitional", "deep"]
                                  if k in vc.index) + ")"
    line = (f"Allowed cells in the waters of {own_label}: {len(allowed)}{by_cls} of {len(pts)} "
            f"cells shown; {int((in_own & in_excl).sum())} of the own-water cells lie in "
            f"excluded areas.")
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect(1 / np.cos(np.deg2rad((y0 + y1) / 2)))
    ax.tick_params(labelsize=8, colors="#52514e")
    ax.set_xlabel("lon", fontsize=8); ax.set_ylabel("lat", fontsize=8)
    ax.set_title(title or f"Offshore cells and EEZ owners, {region}", loc="left",
                 fontsize=11, pad=22)
    ax.text(0, 1.01, line, transform=ax.transAxes, fontsize=8, color="#52514e", va="bottom")
    ax.legend(handles=handles, loc="lower left", fontsize=7.5, framealpha=0.9)
    print(line)
    if save_path:
        save_figure(fig, save_path)
    return ax


# ---------------------------------------------------------------------------
# Transfer archive for GENeSYS-MOD
# ---------------------------------------------------------------------------

# PV unit text of the manifest: one text for every PV file of every zip (a consumer
# requires it to be identical). The series are capped at PV_CF_MAX = 1 per region and
# hour (cap_pv_series); create_transfer_zip caps again what it packs.
_PV_CF_UNIT = ("capacity factor (0-1; output per unit of rated capacity, hourly values "
               "above 1 capped at 1 per region)")
_SERIES_INFO = {
    "pv_inf": (_PV_CF_UNIT, "Utility-scale PV, usable sites, lowest-yield 30% of cells"),
    "pv_avg": (_PV_CF_UNIT, "Utility-scale PV, usable sites, middle 40% of cells"),
    "pv_opt": (_PV_CF_UNIT, "Utility-scale PV, usable sites, highest-yield 30% of cells"),
    "pv_rooftop_residential": (_PV_CF_UNIT,
                               "Rooftop PV, residential mix of orientations (P_PV_Rooftop_Residential)"),
    "pv_rooftop_commercial": (_PV_CF_UNIT,
                              "Rooftop PV, commercial flat roofs at optimal tilt (P_PV_Rooftop_Commercial)"),
    "wind_onshore_inf": ("capacity factor (0-1)", "Onshore wind, usable sites, lowest-yield 30% of cells"),
    "wind_onshore_avg": ("capacity factor (0-1)", "Onshore wind, usable sites, middle 40% of cells"),
    "wind_onshore_opt": ("capacity factor (0-1)", "Onshore wind, usable sites, highest-yield 30% of cells"),
    "wind_offshore_shallow": ("capacity factor (0-1)", "Offshore wind, usable sites, 0-30 m depth (fixed)"),
    "wind_offshore_transitional": ("capacity factor (0-1)", "Offshore wind, usable sites, 30-60 m depth (fixed)"),
    "wind_offshore_deep": ("capacity factor (0-1)", "Offshore wind, usable sites, 60-1000 m depth (floating)"),
    "temperature": ("degC", "Air temperature, mean over the region's onshore cells"),
    "heating": ("index (regional mean = 1)",
                "Heating profile: ((20 degC - T)+ / regional mean + 0.25) / 1.25"),
    "cooling": ("K (degree-hours)", "Cooling profile: (T - 22 degC)+"),
    "heatpump_cop": ("ratio", "Air-source heat pump: (T_supply - T_air) / T_supply with "
                     "T_supply = 55 degC, i.e. the INVERSE Carnot COP (electricity per unit heat)"),
    "heatpump_ground_cop": ("ratio", "Ground-source heat pump: as heatpump_cop with soil "
                            "temperature instead of air temperature (inverse Carnot COP)"),
}


def create_transfer_zip(filename, timeframe, output_root="output", rooftop_segments=None,
                        strict=False, run_info=None):
    """Bundle one run's GENeSYS-MOD inputs into output/zip_transfer/ for the data repo.

    Picks up, for run `filename` and weather year `timeframe`:
      heat/       {timeframe}_{filename}_{temperature|heating|cooling|heatpump_cop|
                  heatpump_ground_cop}.csv
      profiles/   {timeframe}_{filename}_usable_{pv_*|pv_rooftop_*|wind_onshore_*|
                  wind_offshore_*}.csv   (usable sites only)
      potentials/ {filename}_potentials_combined.csv   (usable-area potentials, GW)
    plus manifest.json describing every file (unit, meaning, regions, tool commit).
    `run_info` (dict, optional) is stored in the manifest as is, e.g. the turbine
    and panel models the run used.
    For a tiled run the combined files are taken, never the per-tile ones in tiles/.
    Missing files are listed in the manifest and printed; strict=True raises instead
    (offshore profiles are legitimately absent for a landlocked run).
    PV profiles are always packed capped at PV_CF_MAX (1.0), the cap the manifest's one
    PV unit text states: a file written uncapped (before the cap, or with
    pv_cf_max=None) goes into the zip as cap_pv_series_file would make it, the file on
    disk is not changed, and a file without a value above the cap is packed as is. The
    manifest records 'pv_cf_max'. Returns the zip path.
    """
    import zipfile
    from datetime import datetime, timezone

    ts_dir = os.path.join(output_root, timeframe)
    roof = [f"pv_rooftop_{seg}" for seg in (rooftop_segments or ROOFTOP_SEGMENTS)]
    wanted = ([("heat", ts_dir, f"{timeframe}_{filename}_{f}.csv", f) for f in _HEAT_FAMILIES]
              + [("profiles", ts_dir, f"{timeframe}_{filename}_usable_{f}.csv", f)
                 for f in _CF_FAMILIES[:3] + roof + _CF_FAMILIES[3:]]
              + [("potentials", os.path.join(output_root, "potentials"),
                  f"{filename}_potentials_combined.csv", "potentials_combined")])

    found, missing, regions = [], [], set()
    for folder, src_dir, name, series in wanted:
        path = os.path.join(src_dir, name)
        if not os.path.exists(path):
            missing.append(f"{folder}/{name}")
            continue
        if folder == "potentials":
            unit, desc = ("GW / km2", "Capacity potential per region and technology on "
                          "usable areas (onshore PV, wind, rooftop by segment, offshore "
                          "by depth class)")
            regions.update(pd.read_csv(path, usecols=["region"])["region"].astype(str))
        else:
            unit, desc = _SERIES_INFO[series]
            regions.update(pd.read_csv(path, index_col=0, nrows=0).columns.astype(str))
        found.append((f"{folder}/{name}", path,
                      {"path": f"{folder}/{name}", "series": series, "unit": unit,
                       "description": desc}))
    if not found:
        raise FileNotFoundError(f"no outputs for filename={filename!r}, timeframe={timeframe!r} "
                                f"under {output_root}/")
    # optional: how the offshore potentials were sized (calibrate_offshore_sites)
    calib = os.path.join(output_root, "potentials", f"{filename}_offshore_calibration.csv")
    if os.path.exists(calib):
        name = os.path.basename(calib)
        found.append((f"potentials/{name}", calib,
                      {"path": f"potentials/{name}", "series": "offshore_calibration",
                       "unit": "GW", "description": "Offshore potential per region: rule "
                       "(2050 target / max(2 x latest target, zones) / 2 x zones / whole EEZ), "
                       "target, designated-zone and whole-EEZ capacity, and the capacity "
                       "sited in zones and on the EEZ"}))
    if missing:
        msg = f"{len(missing)} expected file(s) missing: " + ", ".join(missing)
        if strict:
            raise FileNotFoundError(msg)
        print("Warning:", msg)

    commit, dirty = _tool_commit()

    manifest = {
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "tool": "GENeSYS-MOD GIS & Timeseries Tool (functions.create_transfer_zip)",
        "tool_commit": commit, "tool_uncommitted_changes": dirty,
        "filename": filename, "weather_year": timeframe,
        "pv_cf_max": PV_CF_MAX,
        "run_info": run_info or {},
        "regions": sorted(regions),
        "conventions": "Timeseries: hourly, ERA5 timestamps (UTC), index 'time', one "
                       "column per region. Profiles cover usable sites only. Offshore "
                       "profiles sized to targets (offshore_calibration) are weighted by "
                       "the capacity sited in each cell (designated zones first).",
        "files": [f[2] for f in found],
        "missing": missing,
    }

    zip_dir = output_subdir(ts_dir, "zip_transfer")
    zip_path = os.path.join(zip_dir, f"{timeframe}_{filename}_genesys_inputs.zip")
    capped = {}
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for arcname, path, entry in found:
            if entry["unit"] == _PV_CF_UNIT:
                with open(path, "rb") as f:
                    data, n = _cap_pv_csv_bytes(f.read(), PV_CF_MAX)
                if n:
                    capped[arcname] = n
                    z.writestr(zipfile.ZipInfo.from_file(path, arcname), data,
                               compress_type=zipfile.ZIP_DEFLATED)
                    continue
            z.write(path, arcname)
        z.writestr("manifest.json", json.dumps(manifest, indent=2))
    if capped:
        print(f"PV values above {PV_CF_MAX} capped while packing (files on disk unchanged): "
              + ", ".join(f"{a} {n}" for a, n in capped.items()))
    print(f"wrote {zip_path}: {len(found)} files, {len(regions)} regions"
          + (f", {len(missing)} missing" if missing else ""))
    return zip_path
