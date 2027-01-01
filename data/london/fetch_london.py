"""Build the London Underground station/line graph from OpenStreetMap (Overpass API).

    python data/london/fetch_london.py

Writes ``london_underground.geojson`` next to this script: Point features for stations
(``kind=station``) and LineString features for station-to-station links (``kind=link``)
with the list of lines using them. Coordinates WGS84.

Data (c) OpenStreetMap contributors, ODbL 1.0 - https://www.openstreetmap.org/copyright
Edited for the schematify demo: one point per station, straight links, and the links in
SKIP_LINKS dropped (routes that skip a station in OpenStreetMap).
"""
import collections
import json
import os
import re

import requests

OVERPASS = "https://overpass-api.de/api/interpreter"
QUERY = """
[out:json][timeout:180];
rel["route"="subway"]["network"="London Underground"];
out body;
node(r:"stop");
out body;
node(r:"stop_entry_only");
out body;
node(r:"stop_exit_only");
out body;
"""
STOP_ROLES = {"stop", "stop_entry_only", "stop_exit_only"}
HERE = os.path.dirname(os.path.abspath(__file__))
# Links that only exist because an OSM route relation lacks a stop; each one would
# draw a triangle around the skipped station. (The Northern line triangle
# Camden Town - Euston - Mornington Crescent is real: two branches.)
SKIP_LINKS = {("Marble Arch", "Oxford Circus"),   # Central, skips Bond Street
              ("Mansion House", "Temple")}        # District, skips Blackfriars


def station_name(tags):
    """Normalise a stop_position name to its station (drop line/platform suffixes)."""
    n = tags.get("name") or tags.get("official_name") or ""
    n = re.sub(r"\s*\((?:[^)]*line[^)]*|[^)]*platforms?[^)]*)\)$", "", n, flags=re.I)
    n = re.sub(r"\s+(?:Underground|Tube)?\s*Station$", "", n, flags=re.I)
    return n.strip()


def main():
    r = requests.post(OVERPASS, data={"data": QUERY},
                      headers={"User-Agent": "schematify-data-fetch/0.1"}, timeout=300)
    r.raise_for_status()
    els = r.json()["elements"]
    nodes = {e["id"]: e for e in els if e["type"] == "node"}
    rels = [e for e in els if e["type"] == "relation"]

    pts = collections.defaultdict(list)          # station -> [(lon, lat)]
    links = collections.defaultdict(set)         # (a, b) sorted -> {line}
    for rel in rels:
        line = rel["tags"].get("name:line") or rel["tags"].get("ref") or rel["tags"].get("name")
        line = re.sub(r"^London Underground\s*", "", line or "")
        line = re.sub(r"\s*:.*$|\s+line.*$", "", line, flags=re.I).strip() or "?"
        seq = []
        for m in rel["members"]:
            if m["type"] == "node" and m["role"] in STOP_ROLES and m["ref"] in nodes:
                nd = nodes[m["ref"]]
                s = station_name(nd.get("tags", {}))
                if not s:
                    continue
                pts[s].append((nd["lon"], nd["lat"]))
                if not seq or seq[-1] != s:
                    seq.append(s)
        for a, b in zip(seq, seq[1:]):
            if tuple(sorted((a, b))) not in SKIP_LINKS:
                links[tuple(sorted((a, b)))].add(line)

    xy = {s: (sum(p[0] for p in v) / len(v), sum(p[1] for p in v) / len(v))
          for s, v in pts.items()}
    feats = [{"type": "Feature", "properties": {"kind": "station", "name": s},
              "geometry": {"type": "Point", "coordinates": list(c)}} for s, c in sorted(xy.items())]
    feats += [{"type": "Feature",
               "properties": {"kind": "link", "a": a, "b": b, "lines": sorted(ls)},
               "geometry": {"type": "LineString", "coordinates": [list(xy[a]), list(xy[b])]}}
              for (a, b), ls in sorted(links.items())]
    out = os.path.join(HERE, "london_underground.geojson")
    with open(out, "w", encoding="utf-8") as f:
        json.dump({"type": "FeatureCollection",
                   "attribution": "(c) OpenStreetMap contributors, ODbL 1.0",
                   "note": "Derived from OpenStreetMap and edited for the schematify demo "
                           "(see fetch_london.py).",
                   "features": feats}, f, ensure_ascii=False, indent=0)
    lines = sorted({l for ls in links.values() for l in ls})
    print(f"{len(xy)} stations, {len(links)} links, {len(rels)} route relations")
    print("lines:", ", ".join(lines))


if __name__ == "__main__":
    main()
