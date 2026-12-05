"""Build the APAC-hub offshore wind zones, for calibrate_offshore_sites.

Writes geodata/offshore/offshore_zones_apac.geojson (EPSG:4326), one polygon per zone,
with columns: region, name, status, area_km2, source, geometry.

Australia (region AU): the six declared offshore renewable energy infrastructure areas
(Gippsland, Hunter, Southern Ocean, Bass Strait off Northern Tasmania, Illawarra,
Bunbury) under the Offshore Electricity Infrastructure Act 2021, layer
"Declared Offshore Renewable Energy Infrastructure Regions" (Geoscience Australia /
DCCEEW), served without auth on the Tasmanian Department of State Growth ArcGIS server
(the Geoscience Australia service itself refuses anonymous access). Cached in
geodata/_cache/au_oei/. The legal boundaries are the declaration instruments on
legislation.gov.au.

Japan (region JP): the 13 promotion zones (促進区域) designated 2019-2025 under the Act on
Promoting the Utilization of Sea Areas for Renewable Energy (Act No. 89 of 2018). Each
has a designation notice (公告) PDF on MLIT's page
https://www.mlit.go.jp/kowan/kowan_tk6_000048.html with a vertex table in
degrees-minutes-seconds written in kanji numerals (JGD2011, taken as WGS84). The zone
is the sea enclosed by the lines through the listed points and the coast (陸岸), or by a
closed ring of the points where the notice says so. The lines are closed against the
tool's land polygon (geodata/regions/fel_APAC_regions.geojson, region JP, Natural Earth
based, with straight coastal segments of several km) and the result is then clipped to
Japan's EEZ (geodata/offshore/eez_apac.geojson, region JP), whose landward edge follows
the real coast, so no zone reaches onto land (before the clip ~61 km2, 5.7 %, did). The
notices' exclusions of port, fishing-port and coastal-protection areas are not applied
(no data), so a coast-closed zone can stay larger than MLIT's published area (Aomori
south +24 %). PDFs cached in
geodata/_cache/jp_promotion_zones/; needs pypdf.

No other hub country publishes downloadable official zones (checked Nov 2026): Korea has
not designated zones yet (Offshore Wind Special Act, in force Mar 2026), and Vietnam's
and the Philippines' zone layers are World Bank roadmap studies, not designations. Those
countries are calibrated on their EEZ and their targets alone.
"""
import json
import os
import re
import unicodedata
import urllib.parse
import urllib.request

import geopandas as gpd
import pandas as pd
import shapely
from shapely.geometry import LineString, Point, Polygon, box
from shapely.ops import nearest_points, split, unary_union

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "geodata", "_cache", "au_oei")
OUT = os.path.join(HERE, "geodata", "offshore", "offshore_zones_apac.geojson")
AU_URL = ("https://data.stategrowth.tas.gov.au/ags/rest/services/"
          "REAP_Case_Management_System/MapServer/5/query")
AU_SOURCE = "Geoscience Australia / DCCEEW declared OEI areas (via Tas. State Growth ArcGIS)"

JP_CACHE = os.path.join(HERE, "geodata", "_cache", "jp_promotion_zones")
JP_LAND = os.path.join(HERE, "geodata", "regions", "fel_APAC_regions.geojson")
EEZ = os.path.join(HERE, "geodata", "offshore", "eez_apac.geojson")
# Designation notices, from https://www.mlit.go.jp/kowan/kowan_tk6_000048.html (Nov 2026).
# (name, year designated, notice URL, point ranges of the boundary lines, closed by coast)
# coast=True: "the lines through these points and the coast enclose the zone"; with two
# ranges the zone is what the lines and the coast enclose with odd parity (a second line
# inside the first one's area cuts that part out; two separate lines give two parts).
# coast=False: the notice closes the ring with a line from the last point to the first.
_MLIT = "https://www.mlit.go.jp"
JP_ZONES = [
    ("Nagasaki Goto", 2019, _MLIT + "/common/001322506.pdf", [(1, 21)], False),
    ("Akita Noshiro, Mitane and Oga", 2020, _MLIT + "/common/001354918.pdf", [(1, 9)], True),
    ("Akita Yurihonjo (north)", 2020, _MLIT + "/common/001358695.pdf", [(1, 5)], True),
    ("Akita Yurihonjo (south)", 2020, _MLIT + "/common/001358696.pdf", [(1, 4)], True),
    ("Chiba Choshi", 2020, _MLIT + "/common/001354921.pdf", [(1, 6)], False),
    ("Akita Happo and Noshiro", 2021, _MLIT + "/kowan/content/001423634.pdf", [(1, 7)], True),
    ("Nagasaki Saikai Enoshima", 2022, _MLIT + "/kowan/content/001515778.pdf", [(1, 7)], False),
    ("Niigata Murakami and Tainai", 2022, _MLIT + "/kowan/content/001514935.pdf", [(1, 10)], True),
    ("Akita Oga, Katagami and Akita", 2022, _MLIT + "/kowan/content/001515779.pdf",
     [(1, 7), (8, 11)], True),
    ("Yamagata Yuza", 2023, _MLIT + "/kowan/content/001633206.pdf", [(1, 6)], True),
    ("Aomori Sea of Japan (south)", 2023, _MLIT + "/kowan/content/001633207.pdf", [(1, 15)], True),
    ("Hokkaido Matsumae", 2025, _MLIT + "/kowan/content/001903217.pdf", [(1, 15)], True),
    ("Hokkaido Hiyama", 2025, _MLIT + "/kowan/content/001903218.pdf", [(1, 15), (16, 26)], True),
]
JP_LAEA = "+proj=laea +lat_0=38 +lon_0=138 +datum=WGS84 +units=m"

_KANJI_DIGITS = {c: i for i, c in enumerate("〇一二三四五六七八九")}
_KANJI_DIGITS.update({"○": 0, "零": 0, "◯": 0})
_NUM = "[0-9〇○◯零一二三四五六七八九十百.・半]+"
_VERTEX = re.compile(rf"北緯({_NUM})度({_NUM})分({_NUM})秒東経({_NUM})度({_NUM})分({_NUM})秒の地点\((\d+)\)")


def kanji_number(s):
    """'三二' -> 32, '四十二' -> 42, '一二八' -> 128, '三四・五' -> 34.5, '12' -> 12."""
    s = unicodedata.normalize("NFKC", s).replace("・", ".")
    half = 0.5 if s.endswith("半") else 0.0
    s = s.rstrip("半")
    whole, _, frac = s.partition(".")

    def integer(t):
        if not t:
            return 0
        if t.isdigit():                      # Arabic digits
            return int(t)
        if "十" in t or "百" in t:            # positional: 百二十八
            total, cur = 0, 0
            for ch in t:
                if ch == "百":
                    total, cur = total + (cur or 1) * 100, 0
                elif ch == "十":
                    total, cur = total + (cur or 1) * 10, 0
                else:
                    cur = _KANJI_DIGITS[ch]
            return total + cur
        return int("".join(str(_KANJI_DIGITS[ch]) for ch in t))   # digit by digit: 一二八

    value = float(integer(whole))
    if frac:
        digits = "".join(str(_KANJI_DIGITS.get(ch, ch)) for ch in frac)
        value += float("0." + digits)
    return value + half


def _dms(d, m, s):
    return kanji_number(d) + kanji_number(m) / 60 + kanji_number(s) / 3600


def parse_jp_notice(path):
    """Vertices {point number: (lon, lat)} from a promotion zone notice PDF."""
    from pypdf import PdfReader
    text = "".join(page.extract_text() or "" for page in PdfReader(path).pages)
    text = re.sub(r"\s+", "", unicodedata.normalize("NFKC", text))
    pts = {}
    for m in _VERTEX.finditer(text):
        lat, lon = _dms(*m.group(1, 2, 3)), _dms(*m.group(4, 5, 6))
        pts[int(m.group(7))] = (lon, lat)
    return pts, "陸岸" in text


def _enclosed_by_coast(line_pts, land):
    """Sea enclosed by a line whose two ends lie on the coast."""
    pts = [Point(p) for p in line_pts]
    for end in (0, -1):                      # run each end onto the land polygon
        p = pts[end]
        if land.contains(p):
            continue
        q = nearest_points(land.boundary, p)[0]
        d = (q.x - p.x, q.y - p.y)
        norm = max((d[0] ** 2 + d[1] ** 2) ** 0.5, 1e-9)
        ext = [q]
        for step in (0.002, 0.005, 0.01, 0.02, 0.05):
            r = Point(q.x + d[0] / norm * step, q.y + d[1] / norm * step)
            if land.contains(r):
                ext.append(r)
                break
        pts = pts + ext if end == -1 else ext[::-1] + pts
    line = LineString(pts)
    frame = box(*line.buffer(0.5).bounds)
    sea = frame.difference(land)
    parts = sea.geoms if sea.geom_type == "MultiPolygon" else [sea]
    faces = []
    for part in parts:
        if not part.intersects(line):
            continue
        for face in split(part, line).geoms:
            if not face.intersects(frame.exterior) and face.distance(line) < 1e-9:
                faces.append(face)
    return unary_union(faces)


def jp_zone_geometry(pts, ranges, coast, land):
    if not coast:
        (a, b), = ranges
        ring = shapely.make_valid(Polygon([pts[i] for i in range(a, b + 1)]))
        return ring.difference(land)
    geom = None
    for a, b in ranges:
        part = _enclosed_by_coast([pts[i] for i in range(a, b + 1)], land)
        geom = part if geom is None else geom.symmetric_difference(part)
    return geom


def fetch_japan():
    land = gpd.read_file(JP_LAND)
    land = land.loc[land["region"] == "JP"].to_crs("EPSG:4326").union_all()
    eez = gpd.read_file(EEZ)
    eez = eez.loc[eez["region"] == "JP"].to_crs("EPSG:4326").union_all()
    os.makedirs(JP_CACHE, exist_ok=True)
    rows = []
    for name, year, url, ranges, coast in JP_ZONES:
        path = os.path.join(JP_CACHE, os.path.basename(url))
        if not os.path.exists(path):
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=120) as r, open(path + ".part", "wb") as f:
                f.write(r.read())
            os.replace(path + ".part", path)
        pts, says_coast = parse_jp_notice(path)
        n = ranges[-1][1]
        if sorted(pts) != list(range(1, n + 1)):
            raise ValueError(f"{name}: parsed points {sorted(pts)}, expected 1..{n} ({path})")
        if says_coast != coast:
            raise ValueError(f"{name}: notice {'does' if says_coast else 'does not'} close "
                             f"the zone by the coast, JP_ZONES says otherwise")
        geom = jp_zone_geometry(pts, ranges, coast, land).intersection(eez)
        if geom.is_empty:
            raise ValueError(f"{name}: empty zone polygon")
        rows.append({"region": "JP", "name": name, "status": f"Promotion zone (designated {year})",
                     "source": f"MLIT/METI promotion zone notice {url}", "n_points": n,
                     "geometry": geom})
    jp = gpd.GeoDataFrame(rows, geometry="geometry", crs="EPSG:4326")
    jp["area_km2"] = (jp.to_crs(JP_LAEA).area / 1e6).round(1)
    print(jp[["name", "n_points", "area_km2"]].to_string(index=False))
    return jp.drop(columns="n_points")


def fetch_au():
    path = os.path.join(CACHE, "au_declared_oei_areas.geojson")
    if not os.path.exists(path):
        os.makedirs(CACHE, exist_ok=True)
        q = urllib.parse.urlencode({"where": "1=1", "outFields": "*", "outSR": 4326,
                                    "f": "geojson"})
        with urllib.request.urlopen(f"{AU_URL}?{q}", timeout=300) as r:
            data = json.load(r)
        with open(path + ".part", "w", encoding="utf-8") as f:
            json.dump(data, f)
        os.replace(path + ".part", path)
    return gpd.read_file(path)


def main():
    au = fetch_au().to_crs("EPSG:4326")
    print("AU layer columns:", list(au.columns))
    name = next(c for c in au.columns if c.lower() in ("name", "area_name", "title", "region_name"))
    status = next((c for c in au.columns if c.lower() == "status"), None)
    au = au.dissolve(by=name, as_index=False, aggfunc="first")
    # name = the area's name plus its declaration part, e.g. "Gippsland (OEI-01-2022 Part 1)"
    label = (au["Region"] + " (" + au[name] + ")") if "Region" in au.columns else au[name]
    out = gpd.GeoDataFrame({
        "region": "AU",
        "name": label.values,
        "status": au[status].values if status else "Declared",
        "source": AU_SOURCE,
    }, geometry=au.geometry.values, crs="EPSG:4326")
    laea = "+proj=laea +lat_0=-30 +lon_0=135 +datum=WGS84 +units=m"
    out["area_km2"] = (out.to_crs(laea).area / 1e6).round(1)
    out = pd.concat([out, fetch_japan()], ignore_index=True)
    out = out[["region", "name", "status", "area_km2", "source", "geometry"]]
    if os.path.exists(OUT):
        os.remove(OUT)
    out.to_file(OUT, driver="GeoJSON")
    print(f"wrote {OUT}: {len(out)} zones, {out['area_km2'].sum():.0f} km2")
    print(out[["region", "name", "status", "area_km2"]].to_string(index=False))


if __name__ == "__main__":
    main()
