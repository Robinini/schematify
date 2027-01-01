"""London Underground -> octilinear schema.

    python examples/london.py [--directions 8] [--time 120] [--lines Victoria,Jubilee]
"""
import argparse
import json
import math
import os
import sys

import networkx as nx

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from schematify import schematize  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "data", "london", "london_underground.geojson")
THAMES = os.path.join(HERE, "..", "data", "london", "london_thames.geojson")
TFL = {"Bakerloo": "#B36305", "Central": "#E32017", "Circle": "#FFD300", "District": "#00782A",
       "Hammersmith & City": "#F3A9BB", "Jubilee": "#A0A5A9", "Metropolitan": "#9B0056",
       "Northern": "#000000", "Piccadilly": "#003688", "Victoria": "#0098D4",
       "Waterloo & City": "#95CDBA", "Thames": "#9ECAE1"}
LAT0 = math.radians(51.5)


def proj(c):
    return (c[0] * 111320 * math.cos(LAT0), c[1] * 110540)


def load(lines=None):
    fc = json.load(open(SRC, encoding="utf-8"))
    pts = {f["properties"]["name"]: f["geometry"]["coordinates"]
           for f in fc["features"] if f["properties"]["kind"] == "station"}
    G = nx.MultiDiGraph()
    for f in fc["features"]:
        p = f["properties"]
        if p["kind"] != "link":
            continue
        ls = set(p["lines"]) & set(lines) if lines else set(p["lines"])
        if not ls:
            continue
        for s in (p["a"], p["b"]):
            x, y = proj(pts[s])
            G.add_node(s, x=x, y=y, label=s)
        G.add_edge(p["a"], p["b"], line=frozenset(ls),
                   coords=[proj(pts[p["a"]]), proj(pts[p["b"]])])
    return G


def add_thames(G, tol=250.0, clip=1500.0):
    """River Thames as a context line: no stations, a few kept shape points (Douglas-Peucker),
    clipped to the network extent. Crossings with tube links become crossing nodes."""
    from shapely.geometry import LineString, box
    fc = json.load(open(THAMES, encoding="utf-8"))
    line = LineString([proj(c) for c in fc["features"][0]["geometry"]["coordinates"]])
    xs = [d["x"] for _, d in G.nodes(data=True)]
    ys = [d["y"] for _, d in G.nodes(data=True)]
    line = line.intersection(box(min(xs) - clip, min(ys) - clip, max(xs) + clip, max(ys) + clip))
    if line.geom_type != "LineString":
        line = max(line.geoms, key=lambda g: g.length)
    pts = list(line.simplify(tol).coords)
    for i, p in enumerate(pts):
        # every 3rd shape point is kept; those between collapse into chains with free bend points
        G.add_node(f"~T{i}", x=p[0], y=p[1], label=None,
                   kind="river" if i % 3 == 0 or i == len(pts) - 1 else "river_pt")
    for i in range(len(pts) - 1):
        G.add_edge(f"~T{i}", f"~T{i + 1}", line=frozenset({"Thames"}), coords=[pts[i], pts[i + 1]])
    return len(pts)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--directions", default="8", help="count, preset (hex_v, y, comb ...) or angles 270,210,330")
    ap.add_argument("--time", type=float, default=120)
    ap.add_argument("--lines")
    ap.add_argument("--thames", action="store_true", help="add the River Thames as a context line")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "out"))
    a = ap.parse_args()
    G = load(a.lines.split(",") if a.lines else None)
    keep = None
    if a.thames:
        print("Thames points:", add_thames(G))
        keep = lambda n, d: d.get("kind") == "river"  # noqa: E731
    S = schematize(G, directed=False, keep=keep, directions=a.directions, time_limit=a.time,
                   colors=TFL, coords="normalized")
    print(S.info)
    tag = f"london_d{str(a.directions).replace(",", "_")}" + ("_thames" if a.thames else "") + ("_" + a.lines.replace(",", "_").replace(" ", "") if a.lines else "")
    S.save(os.path.join(a.out, tag + ".png"), title=f"London Underground, {a.directions} directions" + (" + Thames" if a.thames else ""),
           figsize=(14, 11), fontsize=5, parallel=True)
    S.save(os.path.join(a.out, tag + ".svg"), parallel=True)
    S.save(os.path.join(a.out, tag + ".geojson"))
