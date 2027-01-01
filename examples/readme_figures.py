"""Figures for the README: geographic input next to the schematic.

    python examples/readme_figures.py [--time 120]

Writes docs/river.png, docs/london.png and docs/london_blocks.png.
"""
import argparse
import os
import sys

import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
from schematify import schematize  # noqa: E402

DOCS = os.path.join(HERE, "..", "docs")


def river():
    """A made-up river with tributaries and gauging stations, wiggly like a real one."""
    import math
    G = nx.MultiDiGraph()
    pts = {"Source": (0.0, 9.0), "Mill": (0.8, 7.4), "Bridge": (0.4, 5.6), "Weir": (1.3, 3.9),
           "Town": (1.0, 2.0), "Mouth": (1.8, 0.0), "Fen": (-2.2, 7.9), "Moor": (-1.6, 6.1),
           "Brook": (3.6, 6.6), "Hill": (3.2, 4.8), "Wood": (-1.9, 3.1), "Lake": (3.9, 2.3)}
    for n, (x, y) in pts.items():
        G.add_node(n, x=x * 1000, y=y * 1000, label=n)
    reaches = [("Source", "Mill", "River"), ("Mill", "Bridge", "River"), ("Bridge", "Weir", "River"),
               ("Weir", "Town", "River"), ("Town", "Mouth", "River"), ("Fen", "Moor", "West brook"),
               ("Moor", "Bridge", "West brook"), ("Brook", "Hill", "East brook"),
               ("Hill", "Weir", "East brook"), ("Wood", "Town", "Wood creek"),
               ("Lake", "Mouth", "Lake outflow")]
    for u, v, ln in reaches:
        x0, y0, x1, y1 = G.nodes[u]["x"], G.nodes[u]["y"], G.nodes[v]["x"], G.nodes[v]["y"]
        c = [(x0 + (x1 - x0) * t + 180 * math.sin(7 * t) * (1 - t) * t * 4,
              y0 + (y1 - y0) * t) for t in (i / 12 for i in range(13))]
        G.add_edge(u, v, line=ln, coords=c)
    S = schematize(G, directed=True, directions="comb", flow="down", time_limit=20,
                   coords="normalized", keep=lambda n, d: bool(d.get("label")),
                   colors={"River": "#1f5fa8"})
    side_by_side(G, S, os.path.join(DOCS, "river.png"),
                 ("Geographic input", 'directions="comb", flow="down"'), figsize=(10, 5.2))


def london(seconds):
    from london import TFL, load
    G = load()
    S = schematize(G, directed=False, directions=8, time_limit=seconds, colors=TFL,
                   coords="normalized")
    print({k: S.info[k] for k in ("status", "conflicts_left", "seconds")})
    side_by_side(G, S, os.path.join(DOCS, "london.png"),
                 ("London Underground (OpenStreetMap)", "directions=8"), colors=TFL,
                 figsize=(16, 7.5), labels=False)


def london_blocks(seconds):
    """4 directions: big interchanges become station blocks; the Thames as context line."""
    from london import TFL, add_thames, load
    G = load()
    add_thames(G)
    S = schematize(G, directed=False, directions=4, time_limit=seconds, colors=TFL,
                   coords="normalized")
    print({k: S.info.get(k) for k in ("status", "conflicts_left", "seconds", "block_nodes")})
    side_by_side(G, S, os.path.join(DOCS, "london_blocks.png"),
                 ("London Underground and the Thames",
                  "directions=4: interchanges as blocks, Thames as context"),
                 figsize=(16, 7.5), labels=False)


def side_by_side(G, S, path, titles, colors=None, figsize=(12, 6), labels=True):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = S.color                          # the schematic's colours (given, else from the name)
    fig, (a, b) = plt.subplots(1, 2, figsize=figsize)
    for u, v, d in G.edges(data=True):
        lines = sorted(d["line"]) if isinstance(d["line"], (set, frozenset)) else [d["line"]]
        xs, ys = zip(*d["coords"])
        ctx = d.get("context")
        a.plot(xs, ys, color=col(lines[0]), lw=1.0 if ctx else 1.6, alpha=0.6 if ctx else 1,
               solid_capstyle="round", zorder=1 if ctx else 2)
    for n, d in G.nodes(data=True):
        if d.get("label"):
            a.plot(d["x"], d["y"], "o", ms=3 if not labels else 4, mfc="white", mec="k", mew=0.6)
            if labels:
                a.annotate(d["label"], (d["x"], d["y"]), xytext=(4, 2), textcoords="offset points",
                           fontsize=7)
    for r in S.edge_records():
        xs, ys = zip(*r["coords"])
        ctx = r["context"]
        b.plot(xs, ys, color=col(S.main_line(r["lines"])), lw=1.3 if ctx else 2.2,
               alpha=0.6 if ctx else 1, solid_capstyle="round", zorder=1 if ctx else 2)
    for (x0, y0), (x1, y1) in S.blocks.values():                 # station blocks
        b.plot([x0, x1], [y0, y1], color="k", lw=5.5, solid_capstyle="round", zorder=5)
        b.plot([x0, x1], [y0, y1], color="white", lw=3.7, solid_capstyle="round", zorder=6)
    src = {str(n): d for n, d in S.source.nodes(data=True)}
    for r in S.node_records():
        if r["symbol"] == "via" and src.get(r["id"], {}).get("label"):
            b.plot(r["x"], r["y"], "o", ms=1.8, mfc="white", mec="k", mew=0.5)   # station in a chain
        if r["symbol"] == "station" and not r["block"]:
            b.plot(r["x"], r["y"], "o", ms=3 if not labels else 5, mfc="white", mec="k", mew=0.7)
            if labels:
                b.annotate(r["label"], (r["x"], r["y"]), xytext=(5, 2), textcoords="offset points",
                           fontsize=7)
    for ax, t in zip((a, b), titles):
        ax.set_title(t, fontsize=10)
        ax.set_aspect("equal")
        ax.set_axis_off()
    fig.tight_layout()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    print("->", path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--time", type=float, default=120, help="seconds for the London layout")
    ap.add_argument("--only", choices=["river", "london", "blocks"])
    a = ap.parse_args()
    if a.only != "london":
        river()
    if a.only in (None, "london"):
        london(a.time)
    if a.only in (None, "blocks"):
        london_blocks(a.time)
