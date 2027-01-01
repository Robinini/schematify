"""Schematic layout by mixed-integer programming (after Noellenburg & Wolff 2011).

Generalised to any set of edge angles (see :class:`Directions`): a count ``D``
(4 = orthogonal, 6 = triangular, 8 = octilinear, 12 ...), a preset ('hex_v', 'y',
'comb', ...) or an explicit list such as ``(270, 210, 330)``. Each angle gets an
integer lattice step, so "edge (a, b) points at angle i" is the linear constraint
``b - a = len * step_i`` - the same model serves every direction set. Sets without
the opposite angles are one-way and apply to directed (flow) networks.

Hard constraints
    H1  each edge takes one of its candidate directions (near its geographic one,
        optionally restricted to a flow half-plane for directed networks)
    H2  the cyclic order of edges around every node is preserved (``order='soft'``:
        a very heavy penalty instead, so a layout is always returned and the nodes
        where the order could not be kept are reported)
    H3  minimum edge length
    H4  non-incident edges keep a minimum distance - added lazily: solve, check
        the drawing, add separation constraints for violating pairs, re-solve
    L   (``labels=True``) a box per labelled node in one of 8 positions, clear of lines
        and other boxes (own edges and nearby labels up front, the rest lazily like H4)

Soft objectives (weighted sum)
    bends     direction change where a line continues through a node
    position  deviation (in direction steps) from the geographic direction
    length    total edge length (L-infinity), i.e. compactness
    labels    box off its line's common side; box away from the line's perpendicular

Chains of pass-through nodes are expected to be contracted beforehand (see
:mod:`schematify.reduce`); :func:`layout` subdivides each contracted chain into a
path of three segments (two free bend points) and re-inserts the original nodes
evenly along it afterwards.
"""
from __future__ import annotations

import math
import time
from dataclasses import dataclass, field, replace

import networkx as nx
from shapely.geometry import LineString, Point

FLOW_PRESETS = {"down": -90.0, "up": 90.0, "right": 0.0, "left": 180.0}


@dataclass
class Options:
    """Layout settings. Pass them as keyword arguments to :func:`schematify.schematize`.
    Lengths are in grid units (1 = the shortest edge) unless noted.

    Directions and flow
        directions : 8 | 4 | 6 | 12 | preset | angles. A count (regular angles from 0 deg), a
            preset (``quad``, ``octi``, ``hex``, ``hex_v``, ``dodeca``, one-way: ``y``,
            ``y_octi``, ``comb``) or a tuple of angles in degrees (0 = east, 90 = north).
        candidates : directions per edge nearest its geographic one; ``None`` = 3, widened to
            5 and then all if no layout is found.
        flow : for directed networks, ``'down'``/``'up'``/``'left'``/``'right'`` or an angle:
            edges may only point within ``flow_spread`` degrees of it.
        flow_spread : degrees either side of ``flow`` (default 90).
        rotate : rotate the geography first (degrees CCW); ``'auto'`` turns the mean flow
            direction onto ``flow``.
        edge attribute ``dirs`` : fixed allowed angles for one edge, e.g. ``[-90]`` for a
            vertical main stem.

    Costs (objective weights; a 45 deg bend costs like 3 units of edge length)
        w_bend : bend where a line continues through a node (per 15 deg).
        w_pos : edge direction away from its geographic direction (per 15 deg).
        w_len : total edge length, i.e. compactness.
        w_context : factor on all three for context edges (edge attribute ``context=True``,
            e.g. a river drawn next to a sewer network): they bend and shorten more freely
            and ignore ``flow``.

    Geometry
        min_len : minimum edge length.
        via_len : extra minimum length per collapsed pass-through node (1 keeps room for
            metro stations; 0 for manholes that are not drawn).
        min_dist : closest two non-adjacent edges may come before it counts as a conflict.
        subdivide : draw each collapsed chain as 3 segments (2 free bend points).
        split_edges : one bend point on direct edges; ``None`` = when fewer than 8 directions.
        planarize : turn geographic crossings into crossing nodes.
        order : ``'soft'`` (default) or ``'hard'`` cyclic order of the edges around a node.
        presep : add separation constraints up front for edge pairs closer than this many
            median edges (0 = all lazily, usually faster).
        hint_cap : the solver starts from the geography with edges longer than this many
            median edges shortened to it (0 = plain geography).

    Labels
        labels : ``False``; ``True``/``'model'`` = label boxes are part of the layout;
            ``'place'`` = layout first, boxes placed greedily afterwards (large networks).
            Every label gets a box either way; colliding ones are flagged, not dropped.
        label_size / edge_label_size : fixed box (w, h) for all node / edge labels (e.g. a
            data block); per element via the ``label_size`` attribute; else from the text.
        label_height : text line height for sizes from text.
        label_gap : gap between node and box, and box and other features.
        label_side : ``'line'`` = one common side per line, ``'all'`` = one for the network.
        via_labels : also label collapsed pass-through nodes that have a ``label`` (e.g. the
            stations along a line between two junctions); placed greedily after the layout.
        via_label_height : text line height for those labels (None = ``label_height``),
            e.g. smaller names for minor stations.
        w_side, w_lpos : cost of a box off its line's side / away from the perpendicular.
        label_warm, label_warm_scale, label_all_pairs : warm start for the label model
            (share of time, stretch of the start layout, up to how many labels all box
            pairs are separated up front).

    Station blocks
        blocks : a node with more edges than directions (e.g. 6 edges with 4 directions)
            becomes a block: a straight bar of attachment points, like an interchange on a
            metro map. ``blocks=5`` makes blocks from degree 5 on even where not needed; node
            attribute ``block=True`` forces one.
        block_angle : direction of the bar (deg); ``None`` = across ``flow``, else horizontal.

    Page
        page : ``'A4'``, ``'A4L'`` (landscape) or ``(w, h)``: minimise the page height needed
            at that aspect ratio, so the drawing fills one sheet at the largest scale.
        w_page : weight per grid unit of page height.

    Solver
        time_limit : seconds for the whole solve, including lazy rounds. With
            ``deterministic=True`` these are CP-SAT work units ("deterministic seconds",
            roughly seconds on a fast machine, independent of load).
        max_rounds : lazy separation rounds at most.
        workers : CP-SAT threads.
        seed : CP-SAT random seed. Another seed gives another, equally valid variant.
        deterministic : same input, options, seed and workers give the same map on every
            run, with the same OR-Tools version (interleaved search, limits in work units
            instead of wall time).
            Usually somewhat slower to reach the same quality.
        verbose : print progress.
        stats : filled with run statistics (also returned as ``Schema.info``).
    """
    directions: int | str | tuple = 8  # count, preset name or list of angles (deg), see Directions
    candidates: int | None = None   # nearest directions per edge; None = 3, widened if infeasible
    flow: str | float | None = None  # 'down'/'up'/'left'/'right' or angle (deg): directed
    flow_spread: float = 90.0       # edges may point within +- this of the flow angle
    w_bend: float = 3.0
    w_pos: float = 2.0
    w_len: float = 1.0
    w_context: float = 0.3          # cost factor for context edges (edge attr context=True)
    min_len: float = 1.0            # grid units
    hint_cap: float = 8.0           # start layout: edges longer than this many median edges are
                                    # shortened to it (directions kept), so one long collector
                                    # does not start (and stay) stretched; 0 = plain geography
    via_len: float = 1.0            # extra min length per collapsed node (stations: 1, manholes: 0)
    min_dist: float = 0.5           # H4 conflict threshold (grid units) between edges
    subdivide: bool = True          # chains -> 3 segments with two bend points
    planarize: bool = True          # geographic crossings -> crossing nodes
    split_edges: bool | None = None  # one bend point on direct edges; None = when < 8 directions
    rotate: float | str = 0.0       # rotate geography (deg CCW) first; 'auto': mean flow -> flow angle
    order: str = "soft"             # H2 cyclic order: 'soft' (heavy penalty) or 'hard'
    presep: float = 0.0             # H4 up front for edge pairs closer than presep * median edge
                                    # (geographic); 0 = all lazy (default: up-front pairs made
                                    # the first solution much harder to find on large sewer / transit networks)
    # label space: a box per labelled node, in one of 8 positions around it, kept clear of
    # lines and other boxes (lazy, like H4). Size: node attr 'label_size' (w, h), else
    # label_size, else from the text ('label') at label_height per text line.
    # labels=True / 'model': boxes in the model; 'place': layout without label space, boxes
    # placed greedily afterwards (big networks). Either way every label gets a box, colliding
    # ones are flagged (info['label_conflicts']) so they can be moved by hand.
    labels: bool | str = False
    label_warm: float = 0.3          # share of time_limit for a first solve without labels (0 = off)
    label_warm_scale: float | None = None  # stretch of that first layout as start (None = auto)
    label_all_pairs: int = 40        # up to this many labels: all box pairs separated up front
    label_size: tuple | None = None  # (w, h) grid units for every node label, e.g. a fixed data block
    edge_label_size: tuple | None = None  # same for edge labels (edge attr 'label' / 'label_size')
    label_height: float = 0.35       # text line height (grid units) for sizes from text
    label_gap: float = 0.15          # gap node -> box and box -> other features (grid units)
    via_labels: bool = False         # also label collapsed labelled nodes (greedy, after the layout)
    via_label_height: float | None = None  # their text height; None = label_height
    label_side: str = "line"         # common label side per 'line' (river, sewer type) or 'all'
    w_side: float = 4.0              # label off its line's common side (per node; 45-deg bend = 3)
    w_lpos: float = 1.0              # label away from the perpendicular of its line (per 45 deg)
    # page fit: minimise the page height needed at the paper's aspect ratio (incl. label boxes),
    # i.e. the largest scale on one sheet; a slender drawing pays, spreading sideways is free
    # up to the page shape. 'A4' = portrait, 'A4L' = landscape, or (w, h) in any unit.
    page: str | tuple | None = None
    w_page: float = 1.0              # per grid unit of page height (1 = one unit of edge length)
    blocks: int | None = None       # station blocks from this node degree; None = only where needed
    block_angle: float | None = None  # bar direction (deg); None = across the flow, else 0
    time_limit: float = 60.0        # seconds, whole solve incl. lazy rounds
    max_rounds: int = 30
    workers: int = 8
    seed: int = 0                   # CP-SAT random seed (another seed, another variant)
    deterministic: bool = False     # repeatable: interleaved search, limits in work units
    verbose: bool = False
    stats: dict = field(default_factory=dict)


# --------------------------------------------------------------------------- prepare

def _angle(p, q):
    return math.atan2(q[1] - p[1], q[0] - p[0])


def _rot(p, deg):
    if not deg:
        return tuple(p[:2])
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return (c * p[0] - s * p[1], s * p[0] + c * p[1])


def _layout_graph(G: nx.MultiDiGraph, directed: bool, subdivide: bool, planarize: bool = True,
                  rotate: float = 0.0, split_edges: bool = False, lbox: dict | None = None):
    """Simple undirected working graph W for the MIP.

    * parallel edges merged (line sets united),
    * contracted chains subdivided into 3 segments (two free bend points),
    * geographic crossings replaced by crossing nodes (``kind='crossing'``) so the
      cyclic order around nodes describes a planar embedding.

    Returns (W, paths): ``paths[(u, v, k)]`` is the W-node sequence drawing edge
    (u, v, k) of ``G``.
    """
    W = nx.Graph()
    for n, d in G.nodes(data=True):
        W.add_node(n, pos=_rot((d["x"], d["y"]), rotate), kind="node", label_box=(lbox or {}).get(n),
                   block=bool(d.get("block")))
    paths = {}
    for i, (u, v, k, d) in enumerate(G.edges(keys=True, data=True)):
        lines = d.get("line")
        lines = frozenset(lines) if isinstance(lines, (set, frozenset, list, tuple)) \
            else frozenset([lines])
        via = list(d.get("via", []))
        coords = [_rot(c, rotate) for c in d["coords"]] if d.get("coords") \
            else [W.nodes[u]["pos"], W.nodes[v]["pos"]]
        if subdivide and via and len(coords) >= 2:
            ls = LineString(coords)
            d1, d2 = ("~", i, 1), ("~", i, 2)
            W.add_node(d1, pos=tuple(ls.interpolate(1 / 3, normalized=True).coords[0]), kind="bend")
            W.add_node(d2, pos=tuple(ls.interpolate(2 / 3, normalized=True).coords[0]), kind="bend")
            path = [u, d1, d2, v]
        elif split_edges:
            ls = LineString(coords)
            d1 = ("~", i, 1)
            W.add_node(d1, pos=tuple(ls.interpolate(0.5, normalized=True).coords[0]), kind="bend")
            path = [u, d1, v]
        else:
            path = [u, v]
        paths[(u, v, k)] = path
        src = LineString(coords) if len(coords) >= 2 else None
        for a, b in zip(path, path[1:]):
            ctx = bool(d.get("context"))
            if W.has_edge(a, b):               # parallel edge: merge line sets
                W[a][b]["lines"] |= lines
                W[a][b]["context"] = W[a][b]["context"] and ctx
                continue
            W.add_edge(a, b, lines=set(lines), flow=(a, b) if directed and not ctx else None,
                       context=ctx,
                       nvia=len(via) / (len(path) - 1), src=src,
                       dirs=(tuple(d["dirs"]), (a, b)) if d.get("dirs") else None)
    if planarize:
        _planarize(W, paths)
    for (u, v, k), path in paths.items():          # edge label: on the middle segment of its path
        sz = (lbox or {}).get(("E", u, v, k))
        if sz:
            i = (len(path) - 1) // 2
            W.edges[path[i], path[i + 1]].update(label_box=sz, label_of=(u, v, k))
    return W, paths


_TIE = math.radians(0.5)   # edges leaving a node closer than this are ordered by where they go


def _later(W: nx.Graph, n, o) -> float:
    """How far (radians, counter-clockwise positive) the geographic line of edge n-o turns
    away from the edge's own direction by its far end. Orders edges leaving ``n`` at the same
    angle: the one turning clockwise later lies clockwise."""
    p, q = W.nodes[n]["pos"], W.nodes[o]["pos"]
    src = W[n][o].get("src")
    if src is None:
        return 0.0
    s0, s1 = src.coords[0], src.coords[-1]
    far = s1 if math.dist(p, s0) <= math.dist(p, s1) else s0
    if math.dist(p, far) < 1e-9:
        return 0.0
    return (_angle(p, far) - _angle(p, q) + math.pi) % (2 * math.pi) - math.pi


def _make_blocks(W: nx.Graph, paths: dict, ds, opt, rot=0.0) -> dict:
    """Replace high-degree nodes by station blocks: a straight bar of sub-nodes
    ``("block", n, j)`` joined by edges with a fixed direction (``kind='bar'``), the node's
    edges spread over the sub-nodes per side of the bar in geographic order. Changes ``W``
    and ``paths`` in place; returns {node: [sub-nodes from one end to the other]}."""
    lim = ds.K if opt.blocks is None else min(opt.blocks - 1, ds.K)
    todo = [n for n, d in W.nodes(data=True)
            if d.get("kind") == "node" and (W.degree(n) > lim or d.get("block"))]
    if not todo:
        return {}
    if opt.block_angle is not None:
        want = opt.block_angle
    elif opt.flow is not None:
        want = (FLOW_PRESETS.get(opt.flow, opt.flow) if isinstance(opt.flow, str) else opt.flow) + 90
    else:
        want = 0.0
    ai = min(range(ds.K), key=lambda i: _angdist(ds.angles[i], want))
    ang = math.radians(ds.angles[ai])
    ux, uy = math.cos(ang), math.sin(ang)
    lens = sorted(math.dist(W.nodes[a]["pos"], W.nodes[b]["pos"]) for a, b in W.edges) or [1.0]
    sp = 0.2 * lens[len(lens) // 2]
    cap = max((ds.K - 2) // 2, 1)                   # free slots per side at an inner sub-node
    out = {}
    for n in todo:
        p = W.nodes[n]["pos"]
        sides = {1: [], -1: []}
        for o in W.neighbors(n):
            q = W.nodes[o]["pos"]
            dx, dy = q[0] - p[0], q[1] - p[1]
            L = math.hypot(dx, dy) or 1.0
            t = (dx * ux + dy * uy) / L                 # along the bar: +1 = towards sub-node 0
            side = 1 if ux * dy - uy * dx >= 0 else -1
            sides[side].append((t, o))
        m = max(2, *(math.ceil(len(v) / cap) for v in sides.values()))
        subs = [("block", n, j) for j in range(m)]
        for j, sn in enumerate(subs):
            off = ((m - 1) / 2 - j) * sp
            W.add_node(sn, pos=(p[0] + ux * off, p[1] + uy * off), kind="block", block_of=n)
        owner = {}
        for side, v in sides.items():
            v.sort(key=lambda x: -x[0])
            # same direction (lines sharing a track for a while): the one turning towards the
            # sub-node-0 end later goes nearer that end, so the two need not cross
            for _ in range(len(v)):
                done = True
                for k in range(len(v) - 1):
                    (ta, a), (tb, b) = v[k], v[k + 1]
                    if ta - tb < 1e-4 and \
                            side * (_later(W, n, a) - _later(W, n, b)) > _TIE:
                        v[k], v[k + 1] = v[k + 1], v[k]
                        done = False
                if done:
                    break
            for i, (_, o) in enumerate(v):
                owner[o] = subs[min(m - 1, i * m // len(v))]
        for o, sn in owner.items():
            d = dict(W[n][o])
            fx = lambda e: None if e is None else tuple(sn if x == n else x for x in e)  # noqa: E731
            d["flow"] = fx(d.get("flow"))
            if d.get("dirs"):
                d["dirs"] = (d["dirs"][0], fx(d["dirs"][1]))
            W.add_edge(sn, o, **d)
        for a, b in zip(subs, subs[1:]):                # bar: sub-node j -> j+1 along -u
            W.add_edge(a, b, lines=set(), flow=None, nvia=0, src=None, kind="bar", context=False,
                       dirs=((ds.angles[ds.opp(ai)],), (a, b)))
        W.remove_node(n)
        for e, path in paths.items():
            if path[0] == n:
                path[0] = owner[path[1]]
            if path[-1] == n:
                path[-1] = owner[path[-2]]
        out[n] = subs
    return out


def _really_cross(si: LineString, sj: LineString, rel: float = 0.01) -> bool:
    """Does line ``si`` pass from one side of ``sj`` to the other?

    Only the parts of ``si`` clearly away from ``sj`` (more than ``rel`` times the shorter
    length) count; a crossing is two such parts in a row on opposite sides. Lines that merely
    touch or run along each other for a while (a station a few metres off the other line's
    track) do not cross, whatever the floating-point intersection says."""
    tol = max(rel * min(si.length, sj.length), 1e-9)
    away = si.difference(sj.buffer(tol))
    sides = []
    for part in getattr(away, "geoms", [away]):
        if part.is_empty or part.length <= 0:
            continue
        # the end of the part next to sj: where si leaves sj, so it lies beside sj, not beyond
        m = min((Point(part.coords[0]), Point(part.coords[-1])), key=sj.distance)
        t = sj.project(m)
        d = min(tol, sj.length / 2)
        t = min(max(t, d), sj.length - d)
        a, b = sj.interpolate(t - d), sj.interpolate(t + d)
        cr = (b.x - a.x) * (m.y - a.y) - (b.y - a.y) * (m.x - a.x)
        if cr:
            sides.append((si.project(m), cr > 0))
    sides.sort()
    return any(p[1] != q[1] for p, q in zip(sides, sides[1:]))


def _planarize(W: nx.Graph, paths: dict):
    """Insert a node at every proper crossing of two straight W edges."""
    from shapely.strtree import STRtree
    edges = list(W.edges)
    pos = nx.get_node_attributes(W, "pos")
    geoms = [LineString([pos[a], pos[b]]) for a, b in edges]
    tree = STRtree(geoms)
    splits = {}                                   # edge index -> [(t, node)]
    nx_ = 0
    for i, gi in enumerate(geoms):
        for j in tree.query(gi):
            if j <= i or set(edges[i]) & set(edges[j]):
                continue
            p = gi.intersection(geoms[j])
            if p.is_empty or p.geom_type != "Point":
                continue
            si, sj = W.edges[edges[i]].get("src"), W.edges[edges[j]].get("src")
            if si is not None and sj is not None and si is not sj:
                if not _really_cross(si, sj):
                    continue                     # artefact of the straight approximation
            c = ("x", nx_)
            nx_ += 1
            W.add_node(c, pos=(p.x, p.y), kind="crossing")
            splits.setdefault(i, []).append((gi.project(p), c))
            splits.setdefault(j, []).append((geoms[j].project(p), c))
    seq_of = {}
    for i, sp in splits.items():
        a, b = edges[i]
        d = dict(W[a][b])
        seq = [a] + [c for _, c in sorted(sp)] + [b]
        W.remove_edge(a, b)
        flow = d["flow"]
        for p, q in zip(seq, seq[1:]):
            fwd = lambda o: None if o is None else ((p, q) if o == (a, b) else (q, p))  # noqa: E731
            W.add_edge(p, q, lines=set(d["lines"]), nvia=d["nvia"] / (len(seq) - 1),
                       flow=fwd(flow), src=d.get("src"), context=d.get("context", False),
                       dirs=None if d.get("dirs") is None else (d["dirs"][0], fwd(d["dirs"][1])))
        seq_of[(a, b)] = seq
        seq_of[(b, a)] = seq[::-1]
    if seq_of:
        for e, path in paths.items():
            out = [path[0]]
            for a, b in zip(path, path[1:]):
                out.extend(seq_of.get((a, b), [a, b])[1:])
            paths[e] = out


# --------------------------------------------------------------------------- directions

PRESETS = {
    "quad": (0, 90, 180, 270),                  # orthogonal
    "octi": tuple(range(0, 360, 45)),           # octilinear (classic metro map)
    "hex": tuple(range(0, 360, 60)),            # triangular grid, horizontal axis
    "hex_v": tuple(range(30, 360, 60)),         # triangular grid, vertical axis
    "dodeca": tuple(range(0, 360, 30)),         # every 30 deg
    # one-way sets: only for directed edges (angle = flow direction)
    "y": (270, 210, 330),                       # down, down-left, down-right (Y confluences)
    "y_octi": (270, 225, 315),                  # same at 45 deg
    "comb": (270, 0, 180),                      # trunk down, tributaries horizontal (river atlas style)
}
_S3 = math.sqrt(3) / 2
# axial steps of the triangular lattice (cart = (p + q/2, q*sqrt3/2)) for every multiple of 30 deg
_TRI = {0: (1, 0), 30: (1, 1), 60: (0, 1), 90: (-1, 2), 120: (-1, 1), 150: (-2, 1), 180: (-1, 0),
        210: (-1, -1), 240: (0, -1), 270: (1, -2), 300: (1, -1), 330: (2, -1)}


class Directions:
    """Allowed edge angles (deg) with an exact integer lattice step for each.

    ``spec``: an int D (D regular angles from 0), a preset name (see PRESETS) or a list of angles.
    Multiples of 45 deg use the square lattice, multiples of 30 deg the triangular lattice
    (exact, incl. 90/270), anything else the nearest rational step on the square lattice.
    The working set is closed under +180 so the cyclic order of edges at a node is well defined;
    angles whose opposite is missing are *one-way*: a directed edge may only use them along its flow.
    """

    def __init__(self, spec):
        if isinstance(spec, str) and spec.strip().lstrip("-").isdigit():
            spec = int(spec)
        if isinstance(spec, str) and "," in spec:
            spec = [float(a) for a in spec.split(",")]
        if isinstance(spec, str):
            angs = PRESETS[spec]
        elif isinstance(spec, int):
            angs = [360 * i / spec for i in range(spec)]
        else:
            angs = list(spec)
        r = lambda a: round(a % 360, 6)  # noqa: E731
        self.base = sorted({r(a) for a in angs})
        self.angles = sorted(set(self.base) | {r(a + 180) for a in self.base})
        self.K = len(self.angles)
        self.oneway = len(self.base) < self.K
        self.fwd = {i for i, a in enumerate(self.angles) if a in self.base}
        if all(a % 45 == 0 for a in self.angles):
            self.lattice = "square"
            self.vec = [(int(round(math.cos(math.radians(a)) / max(abs(math.cos(math.radians(a))),
                                                                     abs(math.sin(math.radians(a)))))),
                         int(round(math.sin(math.radians(a)) / max(abs(math.cos(math.radians(a))),
                                                                     abs(math.sin(math.radians(a)))))))
                        for a in self.angles]
        elif all(a % 30 == 0 for a in self.angles):
            self.lattice = "triangular"
            self.vec = [_TRI[int(a)] for a in self.angles]
        else:
            self.lattice = "rational"
            self.vec = [self._rational(a) for a in self.angles]
        self.norm = [math.hypot(*self.to_cart(*v)) for v in self.vec]
        self.unit = 1.0 if self.lattice != "rational" else max(self.norm)
        self.error = max(abs((math.degrees(math.atan2(*self.to_cart(*v)[::-1])) - a + 180) % 360 - 180)
                         for v, a in zip(self.vec, self.angles))

    @staticmethod
    def _rational(a, n=10):
        t = math.radians(a)
        best = None
        for p in range(-n, n + 1):
            for q in range(-n, n + 1):
                if (p or q) and math.gcd(p, q) == 1:
                    err = abs((math.atan2(q, p) - t + math.pi) % (2 * math.pi) - math.pi)
                    key = (round(err, 3), p * p + q * q)
                    if best is None or key < best[0]:
                        best = (key, (p, q))
        return best[1]

    def opp(self, i):
        return (i + self.K // 2) % self.K

    def to_cart(self, p, q):
        return (p + q / 2, q * _S3) if self.lattice == "triangular" else (p, q)

    def from_cart(self, x, y):
        return (x - y / (2 * _S3), y / _S3) if self.lattice == "triangular" else (x, y)

    def dev(self, a, b):
        """Smallest angle (deg) between two slot indices."""
        d = abs(self.angles[a] - self.angles[b]) % 360
        return min(d, 360 - d)

    def __repr__(self):
        return f"Directions({self.base}, {self.lattice}, oneway={self.oneway})"


def _angdist(a, b):
    d = abs(a - b) % 360
    return min(d, 360 - d)


# --------------------------------------------------------------------------- model

U15 = 15.0      # bend and position costs are counted in 15 deg units (45 deg = 3)


def _compressed(W, pos, cap):
    """Positions where every edge keeps its geographic direction but is at most ``cap`` long
    (a number, or {edge: cap}):
    least squares over the edge vectors (exact on trees), weakly tied to the geography."""
    import numpy as np
    nodes = list(W.nodes)
    ix = {n: i for i, n in enumerate(nodes)}
    g = np.array([pos[n][:2] for n in nodes], float)
    eps = 1e-6                     # only fixes the translation
    A = np.eye(len(nodes)) * eps
    B = g * eps
    for a, b in W.edges:
        i, j = ix[a], ix[b]
        d = g[j] - g[i]
        ln = float(np.hypot(*d))
        c = cap.get((a, b), cap.get((b, a))) if isinstance(cap, dict) else cap
        d = d * (c / ln) if ln > c else d
        A[i, i] += 1; A[j, j] += 1; A[i, j] -= 1; A[j, i] -= 1
        B[j] += d; B[i] -= d
    p = np.linalg.solve(A, B)
    p += g.min(axis=0) - p.min(axis=0)
    return {n: tuple(p[ix[n]]) for n in nodes}


class _MIP:
    """CP-SAT model on an integer lattice (no big-M: enforcement literals)."""

    def __init__(self, W: nx.Graph, opt: Options, dirs: Directions, hint_xy=None):
        from ortools.sat.python import cp_model
        self.cp = cp_model
        self.W, self.opt, self.ds = W, opt, dirs
        K = self.K = dirs.K
        maxdeg = max((d for _, d in W.degree()), default=0)
        if maxdeg > K:
            raise ValueError(f"node degree {maxdeg} exceeds {K} directions")
        self.pos = pos = nx.get_node_attributes(W, "pos")
        self.lmin = {e: max(1.0, max(opt.min_len, opt.via_len * W.edges[e]["nvia"])) for e in W.edges}
        U = int(sum(self.lmin.values()) * dirs.unit * 2 + 2 * W.number_of_nodes() + 10)
        self.U = U

        # geographic hint, scaled so the median edge is ~2 units
        lens = sorted(math.dist(pos[a], pos[b]) for a, b in W.edges) or [1.0]
        self.scale = 2.0 * dirs.unit / max(lens[len(lens) // 2], 1e-9)
        xs = [p[0] for p in pos.values()]
        ys = [p[1] for p in pos.values()]
        self.origin = (min(xs), min(ys))
        # compressed start: cap long edges at hint_cap median edges, but never below twice their
        # own minimum length (a chain of many stations needs its length anyway)
        med = lens[len(lens) // 2]
        hpos = _compressed(W, pos, {e: med * max(opt.hint_cap, self.lmin[e])
                                    for e in W.edges}) if opt.hint_cap else pos

        m = self.m = cp_model.CpModel()
        self.x = {n: m.NewIntVar(-U, U, f"x{i}") for i, n in enumerate(W.nodes)}
        self.y = {n: m.NewIntVar(-U, U, f"y{i}") for i, n in enumerate(W.nodes)}
        for n in W.nodes:
            if hint_xy and n in hint_xy:
                q, r = hint_xy[n]
            else:
                q, r = dirs.from_cart((hpos[n][0] - self.origin[0]) * self.scale,
                                      (hpos[n][1] - self.origin[1]) * self.scale)
            m.AddHint(self.x[n], max(-U, min(U, int(round(q)))))
            m.AddHint(self.y[n], max(-U, min(U, int(round(r)))))
        self.alpha, self.cost = {}, {}
        self.obj_pos, self.obj_len, self.obj_bend, self.obj_order = [], [], [], []
        self.ctx_pos, self.ctx_len, self.ctx_bend = [], [], []          # context edges
        self.order_viol = {}
        self.sep_pairs = {}            # key -> pair, in the order added (repeatable runs)
        self._edges()
        self._order()
        self._bends()
        self.lab, self.obj_side, self.obj_lpos = {}, [], []
        self._labels()
        self.obj_page = []
        if opt.page:
            self._page(opt.page)
        if opt.presep:
            self._presep(opt.presep * lens[len(lens) // 2])
        wb, wp, wl, ws, wq = (int(round(w * 10)) for w in
                              (opt.w_bend, opt.w_pos, opt.w_len, opt.w_side, opt.w_lpos))
        # bends/position in 15 deg units, length in tenths: 45 deg bend = 3 unit edges (w_bend 3, w_len 1)
        cb, cp, cl = (int(round(w * opt.w_context * 10)) for w in (opt.w_bend, opt.w_pos, opt.w_len))
        m.Minimize(10 * wb * sum(self.obj_bend) + 10 * wp * sum(self.obj_pos)
                   + 3 * wl * sum(self.obj_len) + 10 ** 7 * sum(self.obj_order)
                   + 10 * cb * sum(self.ctx_bend) + 10 * cp * sum(self.ctx_pos)
                   + 3 * cl * sum(self.ctx_len)
                   + 30 * ws * sum(self.obj_side) + 30 * wq * sum(self.obj_lpos)
                   + 30 * int(round(10 * opt.w_page)) * sum(self.obj_page))

    # H1 + H3 + length --------------------------------------------------------
    def _candidates(self, a, b, flow, dirs=None):
        ds, opt = self.ds, self.opt
        g = math.degrees(_angle(self.pos[a], self.pos[b]))
        allowed = set(range(ds.K))
        if dirs:                                         # explicit absolute angles (deg)
            angs, (da, db) = dirs
            fix = {min(range(ds.K), key=lambda i: _angdist(ds.angles[i], ang)) for ang in angs}
            allowed = fix if (da, db) == (a, b) else {ds.opp(i) for i in fix}
        elif flow is not None:
            fwd = flow == (a, b)                          # does a->b follow the flow?
            if ds.oneway:
                allowed = set(ds.fwd) if fwd else {ds.opp(i) for i in ds.fwd}
            if opt.flow is not None:
                fa = FLOW_PRESETS.get(opt.flow, opt.flow) if isinstance(opt.flow, str) else opt.flow
                ok = {i for i in allowed
                      if _angdist(ds.angles[i if fwd else ds.opp(i)], fa) <= opt.flow_spread + 1e-6}
                allowed = ok or allowed
        ranked = sorted(allowed, key=lambda i: _angdist(ds.angles[i], g))
        cand = ranked if dirs else ranked[:max(opt.candidates, 1)]
        best = _angdist(ds.angles[cand[0]], g)
        return {i: int(round((_angdist(ds.angles[i], g) - best) / U15)) for i in cand}

    def _edges(self):
        m, ds = self.m, self.ds
        for k, (a, b, d) in enumerate(self.W.edges(data=True)):
            e = (a, b)
            cand = self._candidates(a, b, d["flow"], d.get("dirs"))
            al = {i: m.NewBoolVar(f"a{k}_{i}") for i in cand}
            self.alpha[e], self.cost[e] = al, cand
            m.AddExactlyOne(al.values())
            # a station block's bar stays compact: at most 2 units between attachment points
            ln = m.NewIntVar(1, 2 if d.get("kind") == "bar" else self.U, f"len{k}")
            lc = m.NewIntVar(0, 20 * self.U, f"lc{k}")      # length in tenths of a unit
            dx, dy = self.x[b] - self.x[a], self.y[b] - self.y[a]
            for i, v in al.items():
                sx, sy = ds.vec[i]
                m.Add(dx == sx * ln).OnlyEnforceIf(v)
                m.Add(dy == sy * ln).OnlyEnforceIf(v)
                need = self.lmin[e] if ds.lattice != "rational" else self.lmin[e] * ds.unit / ds.norm[i]
                m.Add(ln >= max(1, math.ceil(need - 1e-9))).OnlyEnforceIf(v)
                m.Add(lc >= int(round(10 * ds.norm[i] / ds.unit)) * ln).OnlyEnforceIf(v)
            m.AddHint(al[min(cand, key=cand.get)], 1)
            ctx = d.get("context")
            (self.ctx_len if ctx else self.obj_len).append(lc)
            (self.ctx_pos if ctx else self.obj_pos).extend(c * al[i] for i, c in cand.items() if c)

    def leaving(self, n, e):
        """{slot index as seen leaving node n: literal} for edge e."""
        a, b = e
        al = self.alpha[e]
        return dict(al) if n == a else {self.ds.opp(i): v for i, v in al.items()}

    def _key(self, a, b):
        return (a, b) if (a, b) in self.alpha else (b, a)

    # H2 (soft, heavily weighted) ---------------------------------------------
    def _order(self):
        m, K = self.m, self.K
        for n in self.W.nodes:
            nb = list(self.W.neighbors(n))
            if len(nb) < 2:
                continue
            nb = self._around(n, nb)
            dirs = [sum(i * v for i, v in self.leaving(n, self._key(n, o)).items()) for o in nb]
            beta = [m.NewBoolVar("") for _ in nb]
            for k in range(len(nb)):
                m.Add(dirs[(k + 1) % len(nb)] >= dirs[k] + 1 - K * beta[k])
            if self.opt.order == "hard":
                m.AddExactlyOne(beta)
            else:                                   # every extra wrap = order broken at n
                m.Add(sum(beta) >= 1)
                v = m.NewIntVar(0, len(nb), "")
                m.Add(v == sum(beta) - 1)
                self.order_viol[n] = v
                self.obj_order.append(v)

    def _around(self, n, nb):
        """Neighbours of ``n`` counter-clockwise by the angle of their edge. Edges leaving at
        the same angle (lines sharing a track for a while) are ordered by where their lines
        go (:func:`_later`), so the one turning away clockwise later comes first."""
        p = self.pos[n]
        first = {o: _angle(p, self.pos[o]) for o in nb}
        nb = sorted(nb, key=lambda o: first[o])
        for _ in range(len(nb)):                      # bubble ties into order
            done = True
            for k in range(len(nb) - 1):
                a, b = nb[k], nb[k + 1]
                if first[b] - first[a] < _TIE and \
                        _later(self.W, n, a) - _later(self.W, n, b) > _TIE:
                    nb[k], nb[k + 1] = b, a
                    done = False
            if done:
                break
        return nb

    # bends -------------------------------------------------------------------
    def _bends(self):
        m, ds = self.m, self.ds
        for n in self.W.nodes:
            nb = list(self.W.neighbors(n))
            if len(nb) == 2 and self.W.nodes[n].get("kind") != "block":
                pairs = [tuple(nb)]
            else:
                by_line = {}
                for o in nb:
                    for ln in sorted(self.W[n][o]["lines"], key=str):
                        by_line.setdefault(ln, []).append(o)
                pairs = sorted({tuple(sorted(v, key=str)) for v in by_line.values() if len(v) == 2},
                               key=str)
            crossing = self.W.nodes[n].get("kind") == "crossing"
            for p, q in pairs:
                lp = self.leaving(n, self._key(n, p))
                lq = self.leaving(n, self._key(n, q))
                t = m.NewIntVar(0, 12, "")
                for i, vi in lp.items():
                    for j, vj in lq.items():
                        c = int(round((180 - ds.dev(i, j)) / U15))
                        if c <= 0:
                            continue
                        if crossing:                    # lines pass straight through a crossing
                            m.AddBoolOr([vi.Not(), vj.Not()])
                        else:
                            m.Add(t >= c).OnlyEnforceIf([vi, vj])
                ctx = self.W[n][p].get("context") and self.W[n][q].get("context")
                (self.ctx_bend if ctx else self.obj_bend).append(t)

    def _presep(self, dist):
        """Separation constraints for geographically close, non-incident edge pairs."""
        from shapely.strtree import STRtree
        edges = list(self.W.edges)
        geoms = [LineString([self.pos[a], self.pos[b]]) for a, b in edges]
        tree = STRtree(geoms)
        for i, g in enumerate(geoms):
            for j in tree.query(g.buffer(dist)):
                if j > i and not set(edges[i]) & set(edges[j]) and g.distance(geoms[j]) < dist:
                    self.add_separation(edges[i], edges[j])

    # label space ---------------------------------------------------------------
    LS = 8          # label geometry on a finer grid: 1/8 unit

    def _labels(self):
        """A box per labelled node or edge in one of 8 positions (E, NE, N, ... around the node,
        or around the edge's midpoint; edge keys are ``("E", a, b)``).

        Cost ``w_side`` when the box is not on its line's common side (one side variable per
        line, relative to the flow / edge direction), ``w_lpos`` per 45 deg away from the
        perpendicular of the line. Clear of the node's own edges up front, of everything
        else lazily (:meth:`label_violations`)."""
        if not _model_labels(self.opt):
            return
        W, m, ds, S = self.W, self.m, self.ds, self.LS
        items = []          # (key, size, anchor (x, y) on the 1/S grid, home nodes, reference edge)
        for n, d in W.nodes(data=True):
            if d.get("label_box"):
                nb = list(W.neighbors(n))
                # reference edge: the one leaving n downstream if known, its line decides the side
                ref = next((o for o in nb if (W[n][o]["flow"] or (None,))[0] == n), nb[0]) if nb else None
                items.append((n, d["label_box"], (S * self.x[n], S * self.y[n]), {n},
                              self._key(n, ref) if ref is not None else None))
        for a, b, d in W.edges(data=True):
            if d.get("label_box"):
                e = self._key(a, b)
                items.append((("E",) + e, d["label_box"],
                              (S // 2 * (self.x[a] + self.x[b]), S // 2 * (self.y[a] + self.y[b])),
                              {a, b}, e))
        if not items:
            return
        sq = ds.lattice == "square"
        self.lsep = 1 if sq else 0
        gs = max(1, int(round(S * self.opt.label_gap))) + (0 if sq else 1)
        big = S * (self.U + 100)
        sides = self.line_side = {}
        self.lab_vars = []
        for n, (w, h), (ax0, ay0), home, e in items:
            z = [m.NewBoolVar("") for _ in range(8)]
            m.AddExactlyOne(z)
            cx, cy = m.NewIntVar(-big, big, ""), m.NewIntVar(-big, big, "")
            if sq:
                hw, hh = math.ceil(S * w / 2), math.ceil(S * h / 2)
                corners = [(sx * hw, sy * hh) for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
            else:
                corners = [tuple(int(round(S * c)) for c in ds.from_cart(sx * w / 2, sy * h / 2))
                           for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
            for k in range(8):
                c, s = math.cos(math.radians(45 * k)), math.sin(math.radians(45 * k))
                ux, uy = (c > 1e-9) - (c < -1e-9), (s > 1e-9) - (s < -1e-9)
                if sq:
                    off = (ux * (hw + gs), uy * (hh + gs))
                else:
                    off = tuple(int(round(S * v)) for v in
                                ds.from_cart(ux * (w / 2 + gs / S), uy * (h / 2 + gs / S)))
                m.Add(cx == ax0 + off[0]).OnlyEnforceIf(z[k])
                m.Add(cy == ay0 + off[1]).OnlyEnforceIf(z[k])
            self.lab[n] = dict(z=z, cx=cx, cy=cy, corners=corners, size=(w, h), home=home)
            self.lab_vars += [cx, cy] + z
            if e is None:
                continue
            f = W.edges[e]["flow"] or e
            travel = self.leaving(f[0], e)
            line = "" if self.opt.label_side == "all" else min(map(str, W.edges[e]["lines"]), default="")
            if line not in sides:
                sides[line] = m.NewBoolVar(f"side_{line}")
                self.lab_vars.append(sides[line])
            L = sides[line]
            viol = m.NewBoolVar("")
            dev = m.NewIntVar(0, 4, "")
            self.obj_side.append(viol)
            self.obj_lpos.append(dev)
            self.lab[n]["viol"] = viol
            for t, a in travel.items():
                th = ds.angles[t]
                for k in range(8):
                    sn = math.sin(math.radians(45 * k - th))
                    if sn <= 1e-6:                           # not left of the travel direction
                        m.AddBoolOr([a.Not(), L.Not(), z[k].Not(), viol])
                    if sn >= -1e-6:                          # not right of it
                        m.AddBoolOr([a.Not(), L, z[k].Not(), viol])
                    c = int(round(min(_angdist(45 * k, th + 90), _angdist(45 * k, th - 90)) / 45))
                    if c:
                        m.Add(dev >= c).OnlyEnforceIf([a, z[k]])
            for h0 in home:                          # clear of its own edges up front
                for o in W.neighbors(h0):
                    self.add_label_sep(n, ("e", self._key(h0, o)))
        # neighbouring labels (home nodes up to two edges apart) almost always compete: up front
        # (few labels: every pair, cheap and saves lazy rounds)
        hops = None if len(self.lab) <= self.opt.label_all_pairs else 2
        near = {}
        for k0, lb in self.lab.items():
            for h0 in lb["home"]:
                for o in nx.single_source_shortest_path_length(W, h0, cutoff=hops):
                    near.setdefault(o, set()).add(k0)
        for k0, lb in self.lab.items():
            for k1 in sorted(set().union(*(near.get(h0, set()) for h0 in lb["home"])), key=str):
                if str(k1) > str(k0):
                    self.add_label_sep(k0, ("l", k1))

    PAGES = {"A3": (297, 420), "A4": (210, 297), "A5": (148, 210)}

    def _page(self, page):
        """Page height (grid units) needed at the page's aspect ratio -> objective."""
        from fractions import Fraction
        if isinstance(page, str):
            land = page.upper().endswith("L")
            pw, ph = self.PAGES[page.upper().rstrip("L")]
            if land:
                pw, ph = ph, pw
        else:
            pw, ph = page
        r = Fraction(pw / ph).limit_denominator(12)
        pw, ph = r.numerator, r.denominator
        m, S, F = self.m, self.LS, 100
        if self.ds.lattice == "triangular":            # cartesian x100: (p + q/2, q*sqrt3/2)
            cart = lambda p, q: (F * p + F // 2 * q, 87 * q)  # noqa: E731
        else:
            cart = lambda p, q: (F * p, F * q)  # noqa: E731
        pts = [cart(S * self.x[n], S * self.y[n]) for n in self.W.nodes]
        for k in self.lab:
            pts += [cart(px, py) for px, py in self._lab_pts(k)]
        big = F * S * (self.U + 200)
        x0, x1, y0, y1 = (m.NewIntVar(-big, big, "") for _ in range(4))
        for X, Y in pts:
            m.Add(x0 <= X)
            m.Add(x1 >= X)
            m.Add(y0 <= Y)
            m.Add(y1 >= Y)
        hp = m.NewIntVar(0, 4 * (self.U + 200), "page_h")   # grid units
        m.Add(hp * F * S * pw >= ph * (x1 - x0))           # width / (pw/ph) <= page height
        m.Add(hp * F * S >= y1 - y0)
        self.obj_page.append(hp)
        self.page_h = hp

    def _lab_pts(self, n):
        lb = self.lab[n]
        return [(lb["cx"] + dp, lb["cy"] + dq) for dp, dq in lb["corners"]]

    def add_label_sep(self, n, other):
        """Box of n clear of an edge (('e', edge)) or another box (('l', node))."""
        key = ("L",) + tuple(sorted([("l", n), other], key=str))
        if key in self.sep_pairs:
            return False
        self.sep_pairs[key] = None
        S, m = self.LS, self.m
        P = self._lab_pts(n)
        Q = self._lab_pts(other[1]) if other[0] == "l" else \
            [(S * self.x[p], S * self.y[p]) for p in other[1]]
        g = [m.NewBoolVar("") for _ in self.AXES]
        for (ax, ay), gk in zip(self.AXES, g):
            for px, py in P:
                for qx, qy in Q:
                    m.Add(ax * (px - qx) + ay * (py - qy) >= self.lsep).OnlyEnforceIf(gk)
        m.AddBoolOr(g)
        return True

    def label_boxes(self):
        """{node: (x0, y0, x1, y1, position 0..7)} in grid units (cartesian)."""
        s, S, out = self.solver, self.LS, {}
        for n, lb in self.lab.items():
            cx, cy = self.ds.to_cart(s.Value(lb["cx"]) / S, s.Value(lb["cy"]) / S)
            w, h = lb["size"]
            k = next(i for i, v in enumerate(lb["z"]) if s.Value(v))
            out[n] = (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2, k)
        return out

    def label_violations(self, xy, boxes):
        """Label conflicts in the current drawing: [(node, ('e', edge) | ('l', node))]."""
        if not boxes:
            return []
        from shapely.geometry import box as sbox
        from shapely.strtree import STRtree
        edges = list(self.W.edges)
        geoms = [LineString([xy[a], xy[b]]) for a, b in edges]
        names = list(boxes)
        bg = [sbox(*boxes[n][:4]).buffer(-1e-6) for n in names]
        et, bt = STRtree(geoms), STRtree(bg)
        out = []
        for i, n in enumerate(names):
            for j in et.query(bg[i], predicate="intersects"):
                out.append((n, ("e", edges[j])))
            for j in bt.query(bg[i], predicate="intersects"):
                if j > i:
                    out.append((n, ("l", names[j])))
        return out

    # H4 (lazy) ---------------------------------------------------------------
    AXES =[(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)]

    def add_separation(self, e, f):
        key = frozenset((e, f))
        if key in self.sep_pairs:
            return False
        self.sep_pairs[key] = (e, f)
        m = self.m
        g = [m.NewBoolVar("") for _ in self.AXES]
        for (ax, ay), gk in zip(self.AXES, g):
            for p in f:
                for q in e:
                    m.Add(ax * (self.x[p] - self.x[q]) + ay * (self.y[p] - self.y[q]) >= 1
                          ).OnlyEnforceIf(gk)
        m.AddBoolOr(g)
        return True

    def solve(self, time_limit, hint=None):
        if hint is not None:
            self.m.ClearHints()
            for var, val in hint:
                self.m.AddHint(var, val)
        s = self.solver = self.cp.CpSolver()
        p = s.parameters
        p.num_workers = self.opt.workers
        p.random_seed = self.opt.seed
        p.log_search_progress = self.opt.verbose
        if self.opt.deterministic:                   # repeatable: no wall clock anywhere
            p.interleave_search = True
            p.max_deterministic_time = max(time_limit, 1.0)
        else:
            p.max_time_in_seconds = max(time_limit, 1.0)
        st = s.Solve(self.m)
        self.opt.stats["work"] = self.opt.stats.get("work", 0.0) + s.deterministic_time
        return s.StatusName(st), st in (self.cp.OPTIMAL, self.cp.FEASIBLE)

    def current_hint(self):
        s = self.solver
        vs = list(self.x.values()) + list(self.y.values()) + \
            [v for al in self.alpha.values() for v in al.values()] + getattr(self, "lab_vars", [])
        return [(v, s.Value(v)) for v in vs]

    def lattice_xy(self):
        s = self.solver
        return {n: (s.Value(self.x[n]), s.Value(self.y[n])) for n in self.W.nodes}

    def broken_order(self):
        s = self.solver
        return [n for n, v in self.order_viol.items() if s.Value(v) > 0]

    def solution(self):
        s = self.solver
        return {n: self.ds.to_cart(s.Value(self.x[n]), s.Value(self.y[n])) for n in self.W.nodes}


def _violations(W, xy, min_dist):
    """Non-incident edge pairs closer than min_dist in the current drawing."""
    from shapely.strtree import STRtree
    edges = list(W.edges)
    geoms = [LineString([xy[a], xy[b]]) for a, b in edges]
    tree = STRtree(geoms)
    out = []
    for i, gi in enumerate(geoms):
        for j in tree.query(gi.buffer(min_dist * 0.999)):
            if j <= i:
                continue
            e, f = edges[i], edges[j]
            if set(e) & set(f):
                continue
            if gi.distance(geoms[j]) < min_dist * 0.999:
                out.append((e, f))
    return out


# --------------------------------------------------------------------------- driver

def _label_sizes(G, opt):
    """{node: (w, h)} label box per labelled node (grid units), see Options.labels."""
    if not opt.labels:
        return {}
    out = {}
    for u, v, k, d in G.edges(keys=True, data=True):    # edge labels (e.g. a catchment block)
        if d.get("label_size") or d.get("label"):
            out[("E", u, v, k)] = _size(d, opt, opt.edge_label_size)
    for n, d in G.nodes(data=True):
        if d.get("label_size") or d.get("label"):
            out[n] = _size(d, opt, opt.label_size)
    return out


def _glabel(W, key):
    """Label key in terms of G: node id, or ('edge', u, v, k) for an edge label."""
    if isinstance(key, tuple) and len(key) == 3 and key[0] == "E" and W.has_edge(key[1], key[2]) \
            and W.edges[key[1], key[2]].get("label_of"):
        return ("edge",) + W.edges[key[1], key[2]]["label_of"]
    return key if W.nodes.get(key, {}).get("kind") == "node" else None


def _size(d, opt, fixed):
    """Box (w, h): the element's label_size, else the fixed size, else from the text
    (average glyph ~0.55 em, rendered at 0.8 of the line height)."""
    if d.get("label_size"):
        return tuple(d["label_size"])
    if fixed:
        return tuple(fixed)
    rows = str(d["label"]).split("\n")
    return (0.45 * opt.label_height * max(len(r) for r in rows) + 0.15 * opt.label_height,
            opt.label_height * len(rows))


def _off_side(mip, n):
    """Did the label of n leave its line's common side? (stats only)"""
    v = mip.lab[n].get("viol")
    return bool(v is not None and mip.solver.Value(v))


def _auto_rotation(G, opt):
    """Angle that turns the length-weighted mean flow vector onto the flow angle."""
    sx = sy = 0.0
    for u, v, d in G.edges(data=True):
        if d.get("context"):
            continue
        c = d.get("coords") or [(G.nodes[u]["x"], G.nodes[u]["y"]), (G.nodes[v]["x"], G.nodes[v]["y"])]
        sx += c[-1][0] - c[0][0]
        sy += c[-1][1] - c[0][1]
    if not (sx or sy):
        return 0.0
    fa = FLOW_PRESETS.get(opt.flow, opt.flow) if isinstance(opt.flow, str) else opt.flow
    return (fa - math.degrees(math.atan2(sy, sx)) + 180) % 360 - 180


def _model_labels(opt):
    """Label boxes inside the model (labels=True / 'model'), not only placed afterwards."""
    return opt.labels is True or opt.labels == "model"


def _now(opt):
    """Clock for the budget: wall time, or CP-SAT work done so far when deterministic."""
    return opt.stats.get("work", 0.0) if opt.deterministic else time.time()


def _budget(opt, t0, t_end=None):
    """Time for a lazy round: half of what is left."""
    end = t_end if t_end is not None else t0 + opt.time_limit
    return max(2.0, (end - _now(opt)) / 2)


def _solve(W, opt, ds, t0, t_end, hint=None, seps=(), step=None):
    """Candidate ladder + lazy separation rounds until ``t_end``.

    ``hint``: {'xy': lattice coords per W node, 'alpha': {(edge, dir): 0/1}} from an earlier
    solve (warm start); ``seps``: separation pairs known from it (added up front);
    ``step``: (candidates, order) to use directly, e.g. where an earlier run ended.
    Returns (mip, snap, rounds)."""
    # candidate ladder with the hard order constraint (prunes well, usually fast): few directions
    # per edge first, widen when infeasible / nothing found. If no step finds a layout, fall back
    # to the soft order constraint (always feasible), warm-started from the geography.
    K = ds.K
    ladder = [opt.candidates] if opt.candidates else sorted({min(3, K), min(5, K), K})
    hard = opt.order == "hard"
    steps = [(c, "hard") for c in ladder] + ([] if hard else [(ladder[-1], "soft")])
    if step:
        steps = [tuple(step)]
    mip, ok, status = None, False, "UNKNOWN"

    def hint_list(mip):
        if not hint:
            return None
        hl = [(mip.x[n], q) for n, (q, r) in hint["xy"].items() if n in mip.x] + \
             [(mip.y[n], r) for n, (q, r) in hint["xy"].items() if n in mip.y]
        for e, al in mip.alpha.items():
            on = [i for i in al if hint["alpha"].get((e, i))]
            for i, v in al.items():
                hl.append((v, int(bool(on) and i == on[0])))
        return hl

    for i, (cand, order) in enumerate(steps):
        last = i == len(steps) - 1
        o = Options(**{**opt.__dict__, "candidates": cand, "order": order, "stats": opt.stats})
        mip = _MIP(W, o, ds)
        for e, f in seps:
            mip.add_separation(e, f)
        left = t_end - _now(opt)
        frac = 1 if last else (6 if cand == ladder[0] and len(ladder) > 1 else 3)
        status, ok = mip.solve(max(2.0, left / frac), hint_list(mip))
        if opt.verbose:
            print(f"{cand} candidates, {order} order: {status}")
        if ok:
            break
        if status not in ("INFEASIBLE", "UNKNOWN") and not last:
            continue
    if not ok:
        raise RuntimeError(f"no layout found (status {status}); give it more time")
    opt.stats.update(candidates=cand, order=order)

    def snapshot():
        sv = mip.solver
        return dict(xy=mip.solution(), broken=mip.broken_order(), status=status,
                    lattice=mip.lattice_xy(),
                    alpha={(e, i): sv.Value(v) for e, al in mip.alpha.items() for i, v in al.items()},
                    labels=mip.label_boxes(), side_changes=sum(_off_side(mip, n) for n in mip.lab),
                    objective=sv.ObjectiveValue(), bound=sv.BestObjectiveBound())
    snap = snapshot()
    rounds, h, clean, best = 0, None, None, None

    def score(sn, n):
        # a round that fixes a few crossings but only finds a wild layout in the time left
        # (10x the objective) must not replace a sane one: 2 % of the objective per conflict
        return sn["objective"] * (1 + 0.02 * n)
    while True:
        rounds += 1
        if rounds > 1:
            # lazy round or polish: half of the remaining time
            status, ok = mip.solve(_budget(opt, t0, t_end), h)
            if not ok:                       # keep the last drawing that was found
                break
            snap = snapshot()
        viol = _violations(W, snap["xy"], opt.min_dist)
        lviol = mip.label_violations(snap["xy"], snap["labels"])
        if opt.verbose:
            print(f"round {rounds}: {snap['status']}, obj {snap['objective']:.0f}, "
                  f"{len(viol)} conflicts, {len(lviol)} label conflicts, {_now(opt) - t0:.1f}s")
        if not (viol or lviol):
            clean = snap
        elif best is None or score(snap, len(viol) + len(lviol)) < best[0]:
            best = (score(snap, len(viol) + len(lviol)), snap)
        if rounds >= opt.max_rounds or _now(opt) > t_end:
            break
        if not (viol or lviol):
            # conflict-free: improve it with half the time left (a short first solve is often
            # far from optimal, e.g. long edges after a stretched warm start), check again
            if snap["status"] == "OPTIMAL" or t_end - _now(opt) < 3:
                break
            h = mip.current_hint()
            continue
        h = mip.current_hint()
        added = sum(mip.add_separation(e, f) for e, f in viol) + \
            sum(mip.add_label_sep(n, o) for n, o in lviol)
        if not added:
            break
    if clean is not None:                           # a polish ran out of time with conflicts:
        snap = clean                                # keep the last conflict-free drawing
    elif best is not None:                          # else the best round (objective, conflicts)
        snap = best[1]
    return mip, snap, rounds


def layout(G: nx.MultiDiGraph, directed: bool = True, options: Options | None = None,
           start: dict | None = None):
    """Compute schematic coordinates for a (reduced) network.

    ``start``: ``info["start"]`` of an earlier run on the same network and options; the
    solver continues from that drawing and its separations instead of from the geography.

    Returns (node_xy, edge_paths, info): ``node_xy`` maps every node of ``G`` and every
    re-inserted chain node to grid coordinates; ``edge_paths`` maps each edge
    (u, v, key) of ``G`` to its polyline in grid units, oriented u -> v.
    """
    opt = options or Options()
    wall0 = time.time()
    opt.stats["work"] = 0.0
    t0 = _now(opt)
    ds = Directions(opt.directions)
    if ds.oneway and not directed:
        raise ValueError(f"one-way direction set {ds.base} needs a directed network")
    opt.stats.update(directions=ds.base, lattice=ds.lattice, angle_error=round(ds.error, 2))
    rot = opt.rotate
    if rot == "auto":
        rot = _auto_rotation(G, opt) if directed and (opt.flow is not None) else 0.0
    opt.stats["rotate"] = rot
    split = opt.split_edges if opt.split_edges is not None else ds.K < 8
    lbox = _label_sizes(G, opt)
    W, wpaths = _layout_graph(G, directed, opt.subdivide, opt.planarize, rot, split,
                              lbox if _model_labels(opt) else None)
    blocks = _make_blocks(W, wpaths, ds, opt, rot)
    if blocks:
        opt.stats["block_nodes"] = len(blocks)

    t_end = t0 + opt.time_limit
    hint, seps, step = None, (), None
    if start:                                         # continue an earlier run
        hint, seps, step = start["hint"], list(start["seps"]), start["step"]
    elif _model_labels(opt) and lbox and opt.label_warm:
        # stage 1: the drawing without label space (fast, untangled), stage 2 starts from it.
        # Without this, the label model often settles on a stretched, degenerate first layout.
        o1 = Options(**{**opt.__dict__, "labels": False, "stats": opt.stats})
        m1, s1, r1 = _solve(W, o1, ds, t0, t0 + opt.label_warm * opt.time_limit)
        # stretched by f so the boxes have room (same directions, still separated); the label
        # model then pulls it together again. auto: from the typical box size.
        f = opt.label_warm_scale
        if f is None:                # 2 for block-sized boxes (best on Gérine: 1 left conflicts,
            big = sorted(max(sz) for sz in lbox.values())       # 3 spread too far), else 1
            f = 2 if big[len(big) // 2] >= 1 else 1
        hint = dict(xy={n: (int(round(f * q)), int(round(f * r))) for n, (q, r) in s1["lattice"].items()},
                    alpha=s1["alpha"])
        opt.stats["warm_scale"] = f
        seps = [p for k, p in m1.sep_pairs.items() if isinstance(k, frozenset)]
        opt.stats.update(warm_rounds=r1, warm_seconds=round(time.time() - wall0, 2),
                         warm_objective=s1["objective"])
    mip, snap, rounds = _solve(W, opt, ds, t0, t_end, hint, seps, step)
    xy = snap["xy"]
    viol = _violations(W, xy, opt.min_dist)
    labels = snap["labels"]
    if labels:
        opt.stats.update(label_side_changes=snap["side_changes"])
    opt.stats.update(rounds=rounds, status=snap["status"], seconds=round(time.time() - wall0, 2), work=round(opt.stats["work"], 2),
                     conflicts_left=len(viol), separations=len(mip.sep_pairs),
                     order_broken=len(snap["broken"]), order_broken_at=[n for n in snap["broken"] if n in G],
                     nodes=W.number_of_nodes(), edges=W.number_of_edges(),
                     objective=snap["objective"], bound=snap["bound"])

    # polylines per original edge, chain nodes re-inserted evenly
    paths = {}
    node_xy = {n: xy[n] for n in G.nodes if n not in blocks}
    bars = {}
    for n, subs in blocks.items():                # a block node sits in the middle of its bar
        a, b = xy[subs[0]], xy[subs[-1]]
        node_xy[n] = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        bars[n] = (a, b)
    vtan = {}                                         # collapsed node -> (tangent, line)
    for (u, v, k), wp in wpaths.items():
        pl = [xy[n] for n in wp]
        paths[(u, v, k)] = pl
        via = G.edges[u, v, k].get("via", [])
        if via:
            ls = LineString(pl)
            for j, n in enumerate(via, 1):
                f = j / (len(via) + 1) * ls.length
                node_xy[n] = tuple(ls.interpolate(f).coords[0])
                a, b = ls.interpolate(max(f - 1e-3, 0)), ls.interpolate(min(f + 1e-3, ls.length))
                vtan[n] = ((b.x - a.x, b.y - a.y), G.edges[u, v, k].get("line"))
    crossings = [xy[n] for n, d in W.nodes(data=True) if d["kind"] == "crossing"]

    # label boxes per G node / ('edge', u, v, k): from the model, the rest placed greedily
    gboxes = {_glabel(W, n): b for n, b in labels.items() if _glabel(W, n) is not None}
    want = {(("edge",) + k[1:] if isinstance(k, tuple) and len(k) == 4 and k[0] == "E" else k): sz
            for k, sz in lbox.items()}
    vattrs = G.graph.get("via_attrs", {})
    if opt.labels and opt.via_labels:
        vopt = replace(opt, label_height=opt.via_label_height or opt.label_height)
        want.update({n: _size(vattrs[n], vopt, opt.label_size) for n in vtan
                     if vattrs.get(n, {}).get("label") or vattrs.get(n, {}).get("label_size")})
    vtan = {n: t for n, t in vtan.items() if opt.labels and opt.via_labels and n in want}
    placed = _place_labels(G, node_xy, paths, {k: sz for k, sz in want.items() if k not in gboxes},
                           gboxes, opt.label_gap, vtan)
    gboxes.update(placed)
    conflicts = _label_conflicts(G, node_xy, paths, gboxes, vtan)
    if want:
        opt.stats.update(labels=len(gboxes), labels_placed_after=len(placed),
                         label_conflicts_left=len(conflicts))
    ex = list(xy.values()) + [c for b in gboxes.values() for c in (b[:2], b[2:4])]
    if ex:
        wd = max(p[0] for p in ex) - min(p[0] for p in ex)
        ht = max(p[1] for p in ex) - min(p[1] for p in ex)
        opt.stats.update(extent=(round(wd, 2), round(ht, 2)), aspect_h_w=round(ht / wd, 2) if wd else None)
    return node_xy, paths, dict(opt.stats, scale=mip.scale, origin=mip.origin,
                                crossing_points=crossings, label_boxes=gboxes, blocks=bars,
                                label_conflicts=sorted(conflicts, key=str),
                                start=dict(step=(opt.stats["candidates"], opt.stats["order"]),
                                           hint=dict(xy=snap["lattice"], alpha=snap["alpha"]),
                                           seps=[p for k, p in mip.sep_pairs.items()
                                                 if isinstance(k, frozenset)]))


def _anchor(G, node_xy, paths, key, vtan=None):
    """Anchor point and local line direction (unit vector) of a label."""
    if vtan and key in vtan:                          # collapsed node on an edge
        return node_xy[key], vtan[key][0], vtan[key][1]
    if isinstance(key, tuple) and len(key) == 4 and key[0] == "edge":
        pl = paths[key[1:]]
        ls = LineString(pl)
        a = ls.interpolate(0.5, normalized=True)
        b = ls.interpolate(min(0.5 * ls.length + 1e-3, ls.length))
        c = ls.interpolate(max(0.5 * ls.length - 1e-3, 0))
        t, line = (b.x - c.x, b.y - c.y), G.edges[key[1:]].get("line")
        return (a.x, a.y), t, line
    p = node_xy[key]
    t, line = (0.0, -1.0), None
    for e in list(G.out_edges(key, keys=True)) + list(G.in_edges(key, keys=True)):
        pl = paths[e]
        q0, q1 = (pl[0], pl[1]) if e[0] == key else (pl[-2], pl[-1])
        t, line = (q1[0] - q0[0], q1[1] - q0[1]), G.edges[e].get("line")
        break
    return p, t, line


def _place_labels(G, node_xy, paths, sizes, fixed, gap, vtan=None):
    """Greedy boxes (8 positions as in the model) for labels the model did not place:
    fewest line / box / station hits, then perpendicular to the line, then the side the
    line's earlier labels took. Collisions are allowed (flagged later), never dropped."""
    if not sizes:
        return {}
    from shapely.geometry import Point, box as sbox
    from shapely.strtree import STRtree
    segs = [LineString(pl[i:i + 2]) for pl in paths.values() for i in range(len(pl) - 1)]
    st = STRtree(segs) if segs else None
    pts = [Point(node_xy[n]).buffer(0.15) for n, d in G.nodes(data=True) if d.get("label") and n in node_xy]
    pts += [Point(node_xy[n]).buffer(0.15) for n in (vtan or ())]
    pt = STRtree(pts) if pts else None
    boxes = [sbox(*b[:4]) for b in fixed.values()]
    side = {}
    out = {}
    vt = vtan or {}
    keys = sorted(sizes, key=lambda k: (k in vt, -_anchor(G, node_xy, paths, k, vt)[0][1], str(k)))
    for key in keys:                                  # junction stations first, then the chains
        (ax, ay), (tx, ty), line = _anchor(G, node_xy, paths, key, vt)
        tl = math.hypot(tx, ty) or 1.0
        tx, ty = tx / tl, ty / tl
        w, h = sizes[key]
        best = None
        for k in range(8):
            c, s = math.cos(math.radians(45 * k)), math.sin(math.radians(45 * k))
            ux, uy = (c > 1e-9) - (c < -1e-9), (s > 1e-9) - (s < -1e-9)
            cx, cy = ax + ux * (w / 2 + gap), ay + uy * (h / 2 + gap)
            b = sbox(cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
            bi = b.buffer(-1e-6)
            hit = (len(st.query(bi, predicate="intersects")) if st else 0) + \
                sum(bi.intersects(o) for o in boxes) + \
                (len(pt.query(bi, predicate="intersects")) if pt else 0)
            cr = tx * uy - ty * ux                      # >0: left of the line
            dev = round(min(abs(((45 * k - math.degrees(math.atan2(ty, tx)) + d) + 180) % 360 - 180)
                            for d in (90, -90)) / 45)
            sd = (cr > 1e-9) - (cr < -1e-9)
            cost = 100 * hit + dev + (2 if line in side and sd and sd != side[line] else 0)
            if best is None or cost < best[0]:
                best = (cost, (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2, k), sd)
        out[key] = best[1]
        boxes.append(sbox(*best[1][:4]))
        if best[2] and line not in side:
            side[line] = best[2]
    return out


def _label_conflicts(G, node_xy, paths, boxes, vtan=None):
    """Labels whose box touches a line, a station or another box."""
    from shapely.geometry import Point, box as sbox
    from shapely.strtree import STRtree
    if not boxes:
        return set()
    segs = [LineString(pl[i:i + 2]) for pl in paths.values() for i in range(len(pl) - 1)]
    st = STRtree(segs) if segs else None
    pts = [Point(node_xy[n]).buffer(0.1) for n, d in G.nodes(data=True) if d.get("label") and n in node_xy]
    pts += [Point(node_xy[n]).buffer(0.1) for n in (vtan or ())]
    names = list(boxes)
    bg = [sbox(*boxes[n][:4]).buffer(-1e-6) for n in names]
    bt = STRtree(bg)
    out = set()
    for i, n in enumerate(names):
        if (st and len(st.query(bg[i], predicate="intersects"))) or any(bg[i].intersects(p) for p in pts) \
                or any(j != i for j in bt.query(bg[i], predicate="intersects")):
            out.add(n)
    return out
