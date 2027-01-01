"""Network reduction: collapse chains of pass-through nodes into single edges.

This is both the classic metro-map preprocessing step (Noellenburg & Wolff 2011, §5.1:
contract degree-2 stations between interchanges) and the way a wastewater
*Stammkarte* is derived from the detailed pipe network (manholes between special
structures disappear, the trunk remains).

Graph convention (networkx ``MultiDiGraph``):

* node attrs: ``x``, ``y`` (projected or lon/lat), optional ``kind``, ``label``,
  ``keep=True`` (never collapsed, like the ``keep`` function)
* edge attrs: ``coords`` (list of (x, y), oriented u -> v), ``line`` (hashable key
  that must match for two edges to merge: e.g. Nutzungsart, set of metro lines),
  optional ``members`` (source ids)
* edge attr ``context=True``: a context line (e.g. a river next to a sewer network), see
  :func:`add_context`
* edge direction = flow direction for directed networks (rivers, sewers). For
  undirected networks (metro) pass ``directed=False``: orientation is then ignored.
"""
from __future__ import annotations

import math
from typing import Callable, Hashable

import networkx as nx

KeepFn = Callable[[Hashable, dict], bool]


def _pass_through(G: nx.MultiDiGraph, n, directed: bool):
    """Return (e_in, e_out) if ``n`` is a pass-through node, else None.

    Each edge is (u, v, key, data). Directed: exactly one inflow, one outflow.
    Undirected: exactly two incident edges, no self-loop.
    """
    ins = list(G.in_edges(n, keys=True, data=True))
    outs = list(G.out_edges(n, keys=True, data=True))
    if directed:
        if len(ins) == 1 and len(outs) == 1 and ins[0][0] != n:
            return ins[0], outs[0]
        return None
    inc = ins + outs
    if len(inc) != 2 or any(u == v for u, v, *_ in inc):
        return None
    a, b = inc
    # orient both so the chain reads a.u -> n -> b.v
    if a[1] != n:
        a = _flip(a)
    if b[0] != n:
        b = _flip(b)
    return a, b


def _flip(e):
    u, v, k, d = e
    # everything ordered along the edge turns round with it
    d = dict(d, coords=list(reversed(d.get("coords", []))))
    for key in ("via", "members"):
        if key in d:
            d[key] = list(reversed(d[key]))
    return v, u, k, d


def contract(G: nx.MultiDiGraph, keep: KeepFn | None = None, directed: bool = True,
             merge_lines: bool = False) -> nx.MultiDiGraph:
    """Return a copy of ``G`` with pass-through nodes removed.

    ``keep(node, attrs)`` marks nodes that must survive (special structures,
    stations, measuring points). Edges only merge when their ``line`` keys are
    equal, unless ``merge_lines`` is set. Merged edges concatenate ``coords``
    and ``members`` and sum ``length``.
    """
    H = G.copy()
    user_keep = keep or (lambda n, d: False)
    keep = lambda n, d: bool(d.get("keep")) or user_keep(n, d)  # noqa: E731
    changed = True
    while changed:
        changed = False
        for n in list(H.nodes):
            if keep(n, H.nodes[n]):
                continue
            pt = _pass_through(H, n, directed)
            if pt is None:
                continue
            (u, _, k1, d1), (_, v, k2, d2) = pt
            if u == v:            # would create a self-loop (ring); keep the node
                continue
            if not merge_lines and d1.get("line") != d2.get("line"):
                continue
            c1, c2 = d1.get("coords", []), d2.get("coords", [])
            d = dict(d1)
            d["coords"] = c1 + c2[1:] if c1 and c2 else c1 or c2
            d["members"] = list(d1.get("members", [])) + list(d2.get("members", []))
            d["length"] = d1.get("length", 0) + d2.get("length", 0)
            d["via"] = list(d1.get("via", [])) + [n] + list(d2.get("via", []))
            # an edge label survives on the merged edge, text and box size together; if both
            # parts have one, the downstream part's (it sits next to the node it belongs to)
            if d2.get("label") or (d2.get("label_size") and not d1.get("label")):
                d["label"], d["label_size"] = d2.get("label"), d2.get("label_size")
            H.remove_node(n)
            H.add_edge(u, v, **d)
            changed = True
    return H


def prune_stubs(G: nx.MultiDiGraph, min_length: float = math.inf, keep: KeepFn | None = None,
                rounds: int | None = None, directed: bool = True) -> nx.MultiDiGraph:
    """Remove dead-end branches that do not end at an important node.

    Parameters
    ----------
    G : reduced graph (run :func:`contract` first, so that ``length`` covers whole chains).
    min_length : a dead-end edge is removed only if its ``length`` attribute is below this
        (source units, e.g. metres). Default ``inf``: prune every dead end back until each
        remaining end is a kept node, i.e. the map starts and ends at important nodes.
    keep : ``keep(node, attrs) -> bool``; kept nodes are never removed (and stop pruning).
    rounds : passes; ``None`` = until nothing changes. Each pass re-contracts the graph, so
        a junction left with two edges merges them before the next pass measures lengths.
    directed : passed to :func:`contract`.
    """
    H = G.copy()
    keep = keep or (lambda n, d: False)
    r = 0
    while rounds is None or r < rounds:
        r += 1
        drop = [n for n in H if H.degree(n) == 1 and not keep(n, H.nodes[n])
                and not H.nodes[n].get("keep")
                and not next(iter(_incident(H, n)))[3].get("context")       # context stays whole
                and next(iter(_incident(H, n)))[3].get("length", 0) < min_length]
        if not drop:
            break
        H.remove_nodes_from(drop)
        H.remove_nodes_from([n for n in list(H) if H.degree(n) == 0])
        H = contract(H, keep=keep, directed=directed)
    return H


def _incident(H, n):
    yield from H.in_edges(n, keys=True, data=True)
    yield from H.out_edges(n, keys=True, data=True)


def add_source_stubs(G: nx.MultiDiGraph, where: KeepFn | None = None, length: float | None = None,
                     directed: bool = True) -> list:
    """Add a short edge *above* every source node, so that it has an upstream edge to carry
    an edge label (e.g. the catchment of a station at a river's source).

    Source = no incoming edge (``directed``) or degree 1 (undirected). ``where(node, attrs)``
    limits it to some nodes (default: all labelled ones). The stub continues the direction of
    the node's edge backwards, ``length`` long (default: half the median edge length), keeps
    its ``line`` and gets ``stub=True``; the new node is ``("stub", n)`` with ``kind='stub'``.
    Changes ``G`` in place; returns the new edges (u, v, key).
    """
    import math
    import statistics
    where = where or (lambda n, d: bool(d.get("label")))
    if length is None:
        lens = [d.get("length") or math.dist(*(d["coords"][0], d["coords"][-1]))
                for *_, d in G.edges(data=True) if d.get("coords")]
        length = 0.5 * statistics.median(lens) if lens else 1.0
    new = []
    for n, nd in list(G.nodes(data=True)):
        src = G.in_degree(n) == 0 if directed else G.degree(n) == 1
        if not src or not where(n, nd) or G.degree(n) == 0:
            continue
        u, v, k, d = next(iter(_incident(G, n)))
        c = d.get("coords") or [(G.nodes[u]["x"], G.nodes[u]["y"]), (G.nodes[v]["x"], G.nodes[v]["y"])]
        p, q = (c[0], c[1]) if u == n else (c[-1], c[-2])       # n and the next vertex along its edge
        L = math.dist(p, q) or 1.0
        s = (p[0] + (p[0] - q[0]) / L * length, p[1] + (p[1] - q[1]) / L * length)
        t = ("stub", n)
        G.add_node(t, x=s[0], y=s[1], kind="stub", label=None,
                   **{a: nd[a] for a in ("system",) if a in nd})
        attrs = {a: d[a] for a in ("line", "system") if a in d}
        k2 = G.add_edge(t, n, coords=[s, tuple(p)], length=length, stub=True, members=[], **attrs)
        new.append((t, n, k2))
    return new


def add_context(G: nx.MultiDiGraph, geometry, line: str, snap: float = 0.0,
                simplify: float | None = None, keep_every: int = 3, clip: float | None = None,
                prefix: str = "ctx") -> list:
    """Add a context line (e.g. a river next to a sewer network, a coastline next to a
    railway) to ``G``: drawn and laid out with the network, so sides and crossings stay
    right, but cheaper to bend or shorten (``w_context``), free of ``flow``, never pruned,
    and drawn lighter (CSS class ``context``).

    Parameters
    ----------
    geometry : shapely (Multi)LineString or list of (x, y), in the CRS of ``G``; its
        vertex order is the edge direction (e.g. downstream).
    line : line key, e.g. the river's name (colour, CSS class ``line-<name>``).
    snap : network nodes closer than this to the line become points on it, so the line
        passes through them (e.g. outfalls on a river). 0 = crossings only.
    simplify : Douglas-Peucker tolerance for the shape (default: none).
    keep_every : keep every n-th shape point (node attr ``keep=True``) so the line keeps its
        rough shape; the points between collapse into chains with free bends. 0 = ends only.
    clip : cut the line to the network's extent plus this margin (default: no clip).
    prefix : node ids are ``(prefix, line, i)``.

    Changes ``G`` in place; returns the new and snapped nodes in line order. Crossings with
    network edges become crossing nodes during the layout (``planarize``).
    """
    from shapely.geometry import LineString, MultiLineString, Point, box
    from shapely.ops import linemerge
    g = geometry if hasattr(geometry, "geom_type") else LineString(geometry)
    if clip is not None and G.number_of_nodes():
        xs = [d["x"] for _, d in G.nodes(data=True)]
        ys = [d["y"] for _, d in G.nodes(data=True)]
        g = g.intersection(box(min(xs) - clip, min(ys) - clip, max(xs) + clip, max(ys) + clip))
    if isinstance(g, MultiLineString):
        g = linemerge(g)
    parts = list(getattr(g, "geoms", [g]))
    parts = [p for p in parts if p.geom_type == "LineString" and not p.is_empty]
    if not parts:
        return []
    net = [(n, Point(d["x"], d["y"])) for n, d in G.nodes(data=True)]
    out = []
    for pi, ls in enumerate(parts):
        shape = ls.simplify(simplify) if simplify else ls
        pts = [(ls.project(Point(c)), tuple(c[:2]), None) for c in shape.coords]
        if snap:
            pts += [(ls.project(p), (p.x, p.y), n) for n, p in net if ls.distance(p) <= snap]
        pts.sort(key=lambda t: t[0])
        seq, i = [], 0
        for k, (t, xy, n) in enumerate(pts):
            if n is None:
                if seq and seq[-1][1] is not None and abs(t - seq[-1][0]) < 1e-9:
                    continue                          # shape point on a snapped node
                n = (prefix, line, f"{pi}.{i}") if len(parts) > 1 else (prefix, line, i)
                end = k == 0 or k == len(pts) - 1
                G.add_node(n, x=xy[0], y=xy[1], kind="context", label=None,
                           keep=end or (keep_every and i % keep_every == 0))
                i += 1
                seq.append((t, None, n))
            else:
                seq = [s for s in seq if not (abs(s[0] - t) < 1e-9 and s[1] is None)]
                seq.append((t, n, n))
        nodes = [s[2] for s in seq]
        for a, b in zip(nodes, nodes[1:]):
            pa, pb = (G.nodes[a]["x"], G.nodes[a]["y"]), (G.nodes[b]["x"], G.nodes[b]["y"])
            G.add_edge(a, b, line=line, context=True, coords=[pa, pb],
                       length=((pa[0] - pb[0]) ** 2 + (pa[1] - pb[1]) ** 2) ** 0.5)
        out += nodes
    return out


def add_start_layout(G: nx.MultiDiGraph, seed: int = 0, scale: float = 1000.0) -> str:
    """Give nodes without ``x``/``y`` invented positions, for networks without geometry.

    Schematify lays out from positions (edge order around nodes, start directions), so a
    pure graph first gets a drawing from networkx: a planar graph starts from
    ``planar_layout`` (no crossings) and is relaxed with a spring layout, which is kept
    only if it stays free of crossings; a non-planar graph gets the spring layout. Each
    connected component is laid out on its own and placed in a row. Nodes that already
    have ``x``/``y`` keep them (if all have, nothing changes). Deterministic for a given
    ``seed``. Edge ``coords`` of touched nodes are dropped (straight edges). Works in
    place; returns the method used: ``'given'``, ``'planar'``, ``'spring'`` or
    ``'planar+spring'``.
    """
    missing = [n for n, d in G.nodes(data=True) if "x" not in d or "y" not in d]
    if not missing:
        return "given"
    U = nx.Graph()
    U.add_nodes_from(G.nodes)
    U.add_edges_from((u, v) for u, v in G.edges() if u != v)
    pos, used, x0 = {}, set(), 0.0
    for comp in sorted(nx.connected_components(U), key=lambda c: (-len(c), str(min(c, key=str)))):
        H = U.subgraph(comp)
        p, how = _component_layout(H, seed)
        xs, ys = [q[0] for q in p.values()], [q[1] for q in p.values()]
        w = max(xs) - min(xs) or 1.0
        h = max(ys) - min(ys) or 1.0
        k = 1.0 / max(w, h)
        for n, (x, y) in p.items():
            pos[n] = (x0 + (x - min(xs)) * k, (y - min(ys)) * k)
        x0 += w * k + 0.3
        used.add(how)
    # unit: median edge about `scale`
    ls = sorted(math.dist(pos[u], pos[v]) for u, v in U.edges) or [1.0]
    f = scale / (ls[len(ls) // 2] or 1.0)
    touched = set(missing)
    for n in missing:
        G.nodes[n]["x"], G.nodes[n]["y"] = pos[n][0] * f, pos[n][1] * f
    for u, v, d in G.edges(data=True):
        if u in touched or v in touched:
            d.pop("coords", None)
    return "+".join(sorted(used, key=["planar", "spring"].index)) if len(used) > 1 else used.pop()


def _component_layout(H, seed):
    """Positions for one connected component and how they were made."""
    if H.number_of_nodes() <= 2:
        return {n: (float(i), 0.0) for i, n in enumerate(sorted(H.nodes, key=str))}, "planar"
    planar, _ = nx.check_planarity(H)
    start = nx.planar_layout(H) if planar else None
    try:
        sp = nx.spring_layout(H, pos=start, seed=seed, iterations=200)
    except ImportError:                    # very large graphs need scipy for the spring layout
        sp = None
    if planar:
        if sp is not None and not _crosses(H, sp):
            return sp, "spring"
        return start, "planar"
    if sp is None:
        sp = nx.circular_layout(H)
    return sp, "spring"


def _crosses(H, pos):
    """Do two non-adjacent edges of H cross in this drawing?"""
    from shapely.geometry import LineString
    from shapely.strtree import STRtree
    edges = list(H.edges)
    geoms = [LineString([pos[u], pos[v]]) for u, v in edges]
    tree = STRtree(geoms)
    for i, g in enumerate(geoms):
        for j in tree.query(g, predicate="intersects"):
            if j > i and not set(edges[i]) & set(edges[j]):
                return True
    return False
