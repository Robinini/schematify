"""Figures for the README: geographic input next to the schematic.

    python examples/readme_figures.py [--time 120]

Writes two SVGs per figure into docs/: ``<name>_geo.svg`` (the geographic input, matplotlib)
and ``<name>.svg`` (schematify's own SVG output, lines side by side).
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
# metro look: ticks for stations between junctions, interchange rings, rounded bends
METRO = dict(width=1600, show_via="tick", interchange=True, radius=10)
STATS = ("status", "conflicts_left", "label_conflicts_left", "block_nodes", "objective",
         "bound", "seconds")


def solve(G, improve, **kw):
    """schematize, then ``improve`` continuations of the same length (long runs)."""
    S = schematize(G, **kw)
    print("  run", {k: S.info.get(k) for k in STATS if k in S.info}, flush=True)
    for _ in range(improve):
        S = S.improve()
        print("  improve", {k: S.info.get(k) for k in STATS if k in S.info}, flush=True)
    return S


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
    figure(G, S, "river", ("Geographic input", 'Schematic: directions="comb", flow="down"'),
           figsize=(5, 5.2), svg={"width": 480})


def london(seconds, improve=0):
    """Flagship: 8 directions, names at interchanges and line ends, ticks for the rest."""
    from london import TFL, load
    G = load()
    S = solve(G, improve, directed=False, directions=8, time_limit=seconds, colors=TFL,
              coords="normalized", labels="place", label_gap=0.3, seed=1)
    figure(G, S, "london", ("London Underground, geographic (OpenStreetMap, edited)",
                            "Schematic: directions=8"), labels=False, svg=METRO)


def london_all(seconds, improve=0):
    """Every station named; the ones between junctions in smaller type."""
    from london import TFL, load
    G = load()
    S = solve(G, improve, directed=False, directions=8, time_limit=seconds, colors=TFL,
              coords="normalized", labels="place", label_gap=0.3, via_labels=True,
              via_len=1.5, via_label_height=0.22, seed=1)
    figure(G, S, "london_all", (None, "Schematic: directions=8, every station named"),
           svg=dict(METRO, width=2400))


def london_blocks(seconds, improve=0):
    """4 directions: big interchanges become station blocks; the Thames as context line.
    No names and one line per edge, to show a plainer style."""
    from london import TFL, add_thames, load
    G = load()
    add_thames(G)
    S = solve(G, improve, directed=False, directions=4, time_limit=seconds, colors=TFL,
              coords="normalized", seed=1)
    figure(G, S, "london_blocks", ("London Underground and the Thames, geographic",
                                   "Schematic: directions=4, blocks, Thames as context"),
           labels=False, svg=dict(width=1600, labels=False, parallel=False, radius=10))


def figure(G, S, name, titles, figsize=(8, 6), labels=True, svg=None):
    # labels: names in the geographic panel; svg: keyword arguments for S.save (to_svg)
    """``docs/<name>_geo.svg``: the input as drawn from its coordinates (skipped when
    ``titles[0]`` is None); ``docs/<name>.svg``: the schematic exactly as ``S.save`` writes it."""
    out = os.path.join(DOCS, name + ".svg")
    os.makedirs(DOCS, exist_ok=True)
    S.save(out, **{"title": titles[1], "parallel": True, **(svg or {})})
    print("->", out)
    if titles[0] is None:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    matplotlib.rcParams["svg.fonttype"] = "none"      # keep text as text
    col = S.color                          # the schematic's colours (given, else from the name)
    fig, a = plt.subplots(figsize=figsize)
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
    a.set_title(titles[0], fontsize=10)
    a.set_aspect("equal")
    a.set_axis_off()
    fig.tight_layout()
    os.makedirs(DOCS, exist_ok=True)
    geo = os.path.join(DOCS, name + "_geo.svg")
    fig.savefig(geo)
    plt.close(fig)
    print("->", geo)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--time", type=float, default=120, help="seconds per London solve")
    ap.add_argument("--improve", type=int, default=0, help="continuations of --time each")
    ap.add_argument("--only", choices=["river", "london", "all", "blocks"])
    a = ap.parse_args()
    if a.only in (None, "river"):
        river()
    if a.only in (None, "london"):
        london(a.time, a.improve)
    if a.only in (None, "all"):
        london_all(a.time, a.improve)
    if a.only in (None, "blocks"):
        london_blocks(a.time, a.improve)
