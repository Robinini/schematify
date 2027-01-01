"""Fetch the River Thames centreline through central London from OpenStreetMap (Overpass).

Writes ``london_thames.geojson`` (one LineString, lon/lat). Data © OpenStreetMap contributors, ODbL.

    python data/london/fetch_thames.py
"""
import json
import os

import requests
from shapely.geometry import LineString, MultiLineString, mapping
from shapely.ops import linemerge

HERE = os.path.dirname(os.path.abspath(__file__))
OVERPASS = "https://overpass-api.de/api/interpreter"
BBOX = (51.42, -0.36, 51.52, 0.12)        # Richmond .. Woolwich (S, W, N, E)
QUERY = f"""[out:json][timeout:120];
way["waterway"="river"]["name"="River Thames"]({BBOX[0]},{BBOX[1]},{BBOX[2]},{BBOX[3]});
out geom;"""


def main():
    r = requests.post(OVERPASS, data={"data": QUERY},
                      headers={"User-Agent": "schematify-data-fetch/0.1"}, timeout=300)
    r.raise_for_status()
    ways = [LineString([(p["lon"], p["lat"]) for p in e["geometry"]])
            for e in r.json()["elements"] if e["type"] == "way" and len(e.get("geometry", [])) > 1]
    merged = linemerge(MultiLineString(ways))
    line = max(merged.geoms, key=lambda g: g.length) if merged.geom_type == "MultiLineString" else merged
    fc = {"type": "FeatureCollection",
          "attribution": "© OpenStreetMap contributors, ODbL",
          "features": [{"type": "Feature", "properties": {"name": "River Thames", "ways": len(ways)},
                        "geometry": mapping(line)}]}
    out = os.path.join(HERE, "london_thames.geojson")
    json.dump(fc, open(out, "w", encoding="utf-8"))
    print(f"{len(ways)} ways -> {len(line.coords)} vertices -> {out}")


if __name__ == "__main__":
    main()
