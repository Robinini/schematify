"""Schema result: coordinates + attributes, with ``save()`` to many formats."""
from __future__ import annotations

import html
import json
import math
import os

import networkx as nx
from shapely.geometry import LineString, box as _sbox

from .mip import Options, layout
from .reduce import add_start_layout, contract

# default line colours: distinct, mid-saturated, readable on white
PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b", "#e377c2",
           "#17becf", "#bcbd22", "#7f7f7f", "#393b79", "#ad494a", "#637939", "#7b4173",
           "#e7969c", "#3182bd", "#8ca252", "#bd9e39", "#000000", "#6baed6"]


def line_color(name, taken=()) -> str:
    """Default colour of a line, from a hash of its name: the same name gets the same colour
    in every map and run. ``taken``: colours already used in this map; on a clash the next
    free palette colour is used (until the palette runs out)."""
    import hashlib
    i = int(hashlib.md5(str(name).encode("utf-8")).hexdigest(), 16) % len(PALETTE)
    for k in range(len(PALETTE)):
        c = PALETTE[(i + k) % len(PALETTE)]
        if c not in taken:
            return c
    return PALETTE[i]


class Schema:
    """A laid-out network. ``coords`` is ``'normalized'`` (grid units, y up) or
    ``'original'`` (similarity-fitted into the source extent and CRS)."""

    def __init__(self, G, node_xy, paths, info, crs=None, coords="original", colors=None,
                 main=None):
        self.G, self.info, self.crs = G, info, crs
        self.main = set(main) if main is not None else set(G.nodes)
        self.grid_xy, self.grid_paths = node_xy, paths
        self.colors = dict(colors or {})
        self.set_coords(coords)

    # coordinates ----------------------------------------------------------------
    def set_coords(self, mode):
        self.coords = mode
        if mode == "normalized":
            f = lambda p: p  # noqa: E731
        elif mode == "original":
            f = self._fit()
        else:
            raise ValueError("coords must be 'original' or 'normalized'")
        self.node_xy = {n: f(p) for n, p in self.grid_xy.items()}
        self.label_boxes = {n: f((b[0], b[1])) + f((b[2], b[3])) + (b[4],)
                            for n, b in (self.info.get("label_boxes") or {}).items()}
        self.paths = {e: [f(p) for p in pl] for e, pl in self.grid_paths.items()}
        self.blocks = {n: (f(a), f(b)) for n, (a, b) in (self.info.get("blocks") or {}).items()}
        return self

    def _fit(self):
        """Uniform scale + translation into the source extent (axes stay upright):
        centroid onto centroid, RMS spread onto RMS spread. Rotation-free on purpose,
        so a layout made with ``rotate`` keeps its schematic axes."""
        pairs = [(self.grid_xy[n], (d["x"], d["y"])) for n, d in self.G.nodes(data=True)
                 if "x" in d and n in self.grid_xy]
        if len(pairs) < 2:
            return lambda p: p
        k = len(pairs)
        gx, gy = sum(p[0] for p, _ in pairs) / k, sum(p[1] for p, _ in pairs) / k
        ox, oy = sum(q[0] for _, q in pairs) / k, sum(q[1] for _, q in pairs) / k
        sg = sum((p[0] - gx) ** 2 + (p[1] - gy) ** 2 for p, _ in pairs)
        so = sum((q[0] - ox) ** 2 + (q[1] - oy) ** 2 for _, q in pairs)
        s = math.sqrt(so / sg) if sg else 1.0
        return lambda p: (ox + s * (p[0] - gx), oy + s * (p[1] - gy))

    # features -------------------------------------------------------------------
    def _lines(self, d):
        ln = d.get("line")
        return sorted(map(str, ln)) if isinstance(ln, (set, frozenset, list, tuple)) else [str(ln)]

    def node_records(self):
        for n, p in self.node_xy.items():
            d = self.G.nodes[n] if n in self.G else {}
            main = n in self.main
            # symbol: station (labelled main node), junction (unlabelled main node), via (collapsed)
            # (dead end: unlabelled main node with one edge, drawn without a symbol)
            sym = d.get("symbol") or ("station" if main and d.get("label") else ("junction" if main else "via"))
            if sym == "junction" and n in self.G and self.G.degree(n) == 1 and not d.get("symbol"):
                sym = "end"
            if n in self.blocks and sym in ("junction", "end"):
                sym = "station"                      # a block is always drawn
            yield {"id": str(n), "kind": d.get("kind"), "label": d.get("label"),
                   "main": main, "symbol": sym, "x": p[0], "y": p[1],
                   "block": n in self.blocks}

    def label_records(self):
        """Label boxes from the layout (``labels=True``): owner (node id or 'u>v'), of
        ('node'/'edge'), text, box (x0, y0, x1, y1), position 0..7 = E, NE, N, NW, W, SW, S, SE
        of the node or edge midpoint; conflict = box touches a line, station or other box
        (move it by hand); block = fixed-size data block (label_size), not sized from text."""
        bad = set(self.info.get("label_conflicts") or ())
        for n, b in self.label_boxes.items():
            if isinstance(n, tuple) and len(n) == 4 and n[0] == "edge":     # edge label
                d, owner, kind = self.G.edges[n[1], n[2], n[3]], f"{n[1]}>{n[2]}", "edge"
            else:
                d, owner, kind = self.G.nodes[n], str(n), "node"
            yield {"owner": owner, "of": kind, "text": d.get("label"), "position": b[4],
                   "ha": _HA[b[4]], "conflict": n in bad, "block": bool(d.get("label_size")),
                   "via": kind == "node" and n not in self.main, "box": b[:4]}

    def edge_records(self):
        for (u, v, k), pl in self.paths.items():
            d = self.G.edges[u, v, k]
            yield {"from": str(u), "to": str(v), "lines": self._lines(d),
                   "system": d.get("system"), "context": bool(d.get("context")), "coords": pl}

    def main_line(self, lines):
        """The line an edge is drawn in when several share it: first in the colour map, else
        alphabetically."""
        order = list(self.colors)
        return min(lines, key=lambda ln: (order.index(ln) if ln in order else len(order), ln))

    def _node_of(self, sid):
        """Node key from its string id (records carry ``str(n)``)."""
        if not hasattr(self, "_ids"):
            self._ids = {str(n): n for n in self.G.nodes}
        return self._ids.get(sid, sid)

    def _drawn(self, r, parallel):
        """Lines drawn on an edge: all of them side by side, in one order for the whole map
        (first in ``colors``, then by name), or only the main line."""
        if not parallel:
            return [self.main_line(r["lines"])]
        order = list(self.colors)
        return sorted(r["lines"], key=lambda ln: (order.index(ln) if ln in order else len(order), ln))

    @staticmethod
    def _sides(edges):
        """+1/-1 per edge record: the direction its lines are offset in, so that a line
        keeps its side from edge to edge. Edges are oriented along the lines they share,
        spreading from edge to edge (most shared lines first) instead of following the
        direction the edges happen to be stored in."""
        import heapq
        at = {}
        for i, r in enumerate(edges):
            for n in (r["from"], r["to"]):
                at.setdefault(n, []).append(i)
        orient = {}
        for s0 in range(len(edges)):
            if s0 in orient:
                continue
            orient[s0] = 1
            heap = [(0, s0)]
            while heap:
                _, i = heapq.heappop(heap)
                r = edges[i]
                head, tail = (r["to"], r["from"]) if orient[i] == 1 else (r["from"], r["to"])
                for n, leave in ((head, True), (tail, False)):
                    for k in at[n]:
                        shared = len(set(edges[k]["lines"]) & set(r["lines"]))
                        if k in orient or not shared:
                            continue
                        # continue through n: leaving n after arriving (head), or the reverse
                        orient[k] = 1 if (edges[k]["from"] == n) == leave else -1
                        heapq.heappush(heap, (-shared, k))
        return orient

    def improve(self, time_limit=None, **changes):
        """Continue the solve from this drawing for ``time_limit`` more seconds (default:
        the original limit) and return the better of the two schemas: fewer conflicts
        (lines, then labels), then the lower objective. Chain it for long runs, e.g.
        ``S = S.improve(600).improve(600)``; with ``deterministic=True`` the result is
        repeatable too. ``changes`` override options that keep the network the same (e.g.
        ``workers``, ``seed``, ``max_rounds``); options that change the model (directions,
        weights) still run, but the earlier drawing is then only a rough start."""
        args = dict(self._args, **changes)
        if time_limit is not None:
            args["time_limit"] = time_limit
        new = schematize(start=self, **args)
        new.info["improved_from"] = self.info.get("objective")

        def rank(S):
            i = S.info
            return (i.get("conflicts_left", 0), i.get("label_conflicts_left", 0),
                    i.get("objective", math.inf))
        return new if rank(new) <= rank(self) else self

    def color(self, line):
        """Colour of a line: from ``colors``, else :func:`line_color` (hash of the name; lines
        are assigned in name order, so a clash resolves the same way every run)."""
        if line not in self.colors:
            given = set(self.colors)
            for ln in sorted({x for r in self.edge_records() for x in r["lines"]} | {line}):
                if ln not in given and ln not in self.colors:
                    self.colors[ln] = line_color(ln, set(self.colors.values()))
        return self.colors[line]

    # save -----------------------------------------------------------------------
    def save(self, path, **kw):
        """Write by extension and return ``path``.

        ``.gpkg`` (layers ``schema_nodes``, ``schema_edges``, ``schema_labels``), ``.geojson``,
        ``.csv``/``.wkt``, ``.sql`` (PostGIS ``CREATE TABLE`` + ``INSERT``; ``table=``,
        ``srid=``): the drawn nodes only unless ``all_nodes=True``.
        ``.svg``: keyword arguments of :meth:`to_svg`. ``.png`` (matplotlib): ``figsize``,
        ``dpi``, ``title``, ``fontsize``, ``lw``, ``labels``, ``boxes``, ``parallel``,
        ``show_via``.
        """
        ext = os.path.splitext(path)[1].lower()
        fn = {".geojson": self._geojson, ".json": self._geojson, ".gpkg": self._gpkg,
              ".svg": self._svg, ".png": self._png, ".sql": self._sql, ".csv": self._csv,
              ".wkt": self._csv}.get(ext)
        if fn is None:
            raise ValueError(f"unsupported format {ext}")
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        fn(path, **kw)
        return path

    def data_nodes(self, all_nodes=False):
        """Node records for the data exports: only drawn nodes (stations, custom symbols) unless
        ``all_nodes``; vias, junctions and dead ends are implied by the edges."""
        return [r for r in self.node_records()
                if all_nodes or r["symbol"] not in ("via", "junction", "end", "none")]

    def _features(self, all_nodes=False):
        for r in self.data_nodes(all_nodes):
            p = {k: v for k, v in r.items() if k not in ("x", "y")}
            yield {"type": "Feature", "properties": dict(p, feature="node"),
                   "geometry": {"type": "Point", "coordinates": [r["x"], r["y"]]}}
        for r in self.edge_records():
            p = {k: v for k, v in r.items() if k != "coords"}
            yield {"type": "Feature", "properties": dict(p, feature="edge"),
                   "geometry": {"type": "LineString", "coordinates": [list(c) for c in r["coords"]]}}
        for n, (a, b) in self.blocks.items():
            yield {"type": "Feature", "properties": {"id": str(n), "feature": "block"},
                   "geometry": {"type": "LineString", "coordinates": [list(a), list(b)]}}
        for r in self.label_records():
            x0, y0, x1, y1 = r["box"]
            p = {k: v for k, v in r.items() if k != "box"}
            yield {"type": "Feature", "properties": dict(p, feature="label"),
                   "geometry": {"type": "Polygon", "coordinates": [[[x0, y0], [x1, y0], [x1, y1],
                                                                    [x0, y1], [x0, y0]]]}}

    def _geojson(self, path, all_nodes=False):
        fc = {"type": "FeatureCollection", "features": list(self._features(all_nodes))}
        if self.crs and self.coords == "original":
            fc["crs"] = {"type": "name", "properties": {"name": f"urn:ogc:def:crs:{self.crs}"}}
        with open(path, "w", encoding="utf-8") as f:
            json.dump(fc, f, ensure_ascii=False)

    def _gpkg(self, path, all_nodes=False):
        import geopandas as gpd
        from shapely.geometry import LineString, Point
        crs = self.crs if self.coords == "original" else None
        n = gpd.GeoDataFrame([dict(r, geometry=Point(r["x"], r["y"])) for r in self.data_nodes(all_nodes)],
                             crs=crs)
        e = gpd.GeoDataFrame([dict({k: v for k, v in r.items() if k != "coords"},
                                   lines=",".join(r["lines"]), geometry=LineString(r["coords"]))
                              for r in self.edge_records()], crs=crs)
        if os.path.exists(path):
            os.remove(path)
        n.to_file(path, layer="schema_nodes", driver="GPKG")
        e.to_file(path, layer="schema_edges", driver="GPKG")
        if self.blocks:
            gpd.GeoDataFrame([{"id": str(n), "geometry": LineString(ab)} for n, ab in self.blocks.items()],
                             crs=crs).to_file(path, layer="schema_blocks", driver="GPKG")
        labs = list(self.label_records())
        if labs:
            from shapely.geometry import box
            gpd.GeoDataFrame([dict({k: v for k, v in r.items() if k != "box"}, geometry=box(*r["box"]))
                              for r in labs], crs=crs).to_file(path, layer="schema_labels", driver="GPKG")

    def _sql(self, path, table="schema", srid=None, all_nodes=False):
        srid = srid or (int(str(self.crs).split(":")[-1]) if self.crs and self.coords == "original" else 0)
        q = lambda s: "NULL" if s is None else "'" + str(s).replace("'", "''") + "'"  # noqa: E731
        out = [f"CREATE TABLE IF NOT EXISTS {table}_nodes (id text, kind text, label text, geom geometry(Point,{srid}));",
               f"CREATE TABLE IF NOT EXISTS {table}_edges (von text, nach text, lines text, geom geometry(LineString,{srid}));"]
        for r in self.data_nodes(all_nodes):
            out.append(f"INSERT INTO {table}_nodes VALUES ({q(r['id'])},{q(r['kind'])},{q(r['label'])},"
                       f"ST_GeomFromText('POINT({r['x']:.3f} {r['y']:.3f})',{srid}));")
        for r in self.edge_records():
            wkt = ", ".join(f"{x:.3f} {y:.3f}" for x, y in r["coords"])
            out.append(f"INSERT INTO {table}_edges VALUES ({q(r['from'])},{q(r['to'])},"
                       f"{q(','.join(r['lines']))},ST_GeomFromText('LINESTRING({wkt})',{srid}));")
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(out) + "\n")

    def _csv(self, path, all_nodes=False):
        import csv
        with open(path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["feature", "id", "lines", "kind", "label", "wkt"])
            for r in self.data_nodes(all_nodes):
                w.writerow(["node", r["id"], "", r["kind"], r["label"], f"POINT({r['x']} {r['y']})"])
            for r in self.edge_records():
                wkt = ", ".join(f"{x} {y}" for x, y in r["coords"])
                w.writerow(["edge", f"{r['from']}>{r['to']}", ",".join(r["lines"]), "", "",
                            f"LINESTRING({wkt})"])

    # rendering ------------------------------------------------------------------
    def to_svg(self, width=1000, labels=True, line_width=4.0, title=None, show_via=False, boxes=False,
               parallel=False, symbols=None, css="", radius=0.0, interchange=False):
        """The schema as an SVG string, built to be restyled by hand or by CSS.

        Structure: ``<defs>`` holds a ``<style>`` block and one symbol per node kind
        (``<g id="sym-<kind>">``, drawn around 0,0 in px); the drawing has the groups
        ``#edges`` (``<polyline class="edge line-<line>">``), ``#nodes`` (``<use>`` of the
        kind's symbol, ``class="node kind-<kind>"``) and ``#labels``. Ids come from the data
        (``n-<node id>``, ``e-<from>-<to>``, ``l-<owner>``); ``data-*`` attributes carry the
        label, kind and lines. To change how a kind looks, edit its symbol once in ``<defs>``;
        to recolour a line, edit its ``.line-<line>`` rule.

        Parameters
        ----------
        width : px of the longer side (a tall drawing gets this height).
        labels : draw labels (in the label boxes of the layout, else next to the station).
        line_width : px.
        title : optional heading.
        show_via : also mark collapsed pass-through nodes (symbol ``via``): ``True``/``"dot"``
            a small ring, ``"tick"`` a short stroke in the line's colour on the label side
            (as on metro maps; use with ``via_labels=True`` in the layout).
        boxes : outline label boxes: ``True`` all, ``"blocks"`` only fixed-size data blocks.
        parallel : draw the lines sharing an edge side by side instead of once in the main line.
        symbols : {kind or node ``symbol`` attr: SVG markup around 0,0} to replace the default
            ring, e.g. ``{"storage_tank": '<rect x="-5" y="-5" width="10" height="10" class="symbol"/>'}``.
        css : extra CSS rules appended to the style block.
        interchange : draw stations served by several lines with the larger ``interchange``
            symbol (ring sized to cover lines drawn side by side).
        radius : px; round the bends of the lines with this radius (0 = sharp corners).
            The radius shrinks where segments are too short for it; lines drawn side by
            side get concentric arcs. Edges are then ``<path>`` instead of ``<polyline>``.
        """
        symbols = dict(symbols or {})
        boxed = set(self.label_boxes)
        xs = [p[0] for p in self.node_xy.values()] + \
            [c for b in self.label_boxes.values() for c in (b[0], b[2])]
        ys = [p[1] for p in self.node_xy.values()] + \
            [c for b in self.label_boxes.values() for c in (b[1], b[3])]
        x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
        pad = 0.08 * max(x1 - x0, y1 - y0, 1e-9)
        s = width / (max(x1 - x0, y1 - y0) + 2 * pad)        # width = the longer side
        top = 30 if title else 0
        height = ((y1 - y0) + 2 * pad) * s + top
        width = ((x1 - x0) + 2 * pad) * s
        T = lambda p: ((p[0] - x0 + pad) * s, height - (p[1] - y0 + pad) * s)  # noqa: E731
        lw = line_width
        esc = lambda v: html.escape(str(v), quote=True)  # noqa: E731

        # nodes -> symbol keys (node 'symbol' attr, else kind, else 'station')
        nodes = []
        for r in self.node_records():
            if r["symbol"] in ("end", "junction", "none") or (r["symbol"] == "via" and not show_via):
                continue                              # implied by the lines, no symbol
            if r["symbol"] == "via":
                key = "via"
            elif r["symbol"] != "station":
                key = r["symbol"]                     # custom symbol name from the data
            else:
                key = r["kind"] if r["kind"] is not None else "station"
            nodes.append((r, str(key)))
        served = {}                                   # node id -> (lines, most lines side by side)
        for r in self.edge_records():
            if r["context"]:
                continue
            for n in (r["from"], r["to"]):
                ls, k = served.get(n, (set(), 1))
                served[n] = (ls | set(r["lines"]), max(k, len(self._drawn(r, parallel))))
        if interchange:
            nodes = [(r, "interchange" if k == "station" and r["kind"] is None and not r["block"]
                      and len(served.get(r["id"], ((),))[0]) > 1 else k) for r, k in nodes]
        edges = sorted(self.edge_records(), key=lambda r: not r["context"])   # context below
        side = self._sides(edges) if parallel else {}
        side_of = {id(r["coords"]): side.get(i, 1) for i, r in enumerate(edges)}
        ticks = {}                          # via id -> (point, unit tangent, lines, side)
        if show_via == "tick" and "via" not in symbols:
            from shapely.geometry import Point
            for (u, v, kk), pl in self.paths.items():
                via = self.G.edges[u, v, kk].get("via", [])
                if not via or len(pl) < 2 or self.G.edges[u, v, kk].get("context"):
                    continue                          # no ticks on context lines (rivers ...)
                sharp = [T(p) for p in pl]
                ls0 = LineString(sharp)
                # on the drawn (rounded) centre line, next to where the layout put the station
                ls = LineString(_round_points(sharp, radius)) if radius > 0 else ls0
                r = {"lines": self._lines(self.G.edges[u, v, kk])}
                for j, n in enumerate(via, 1):
                    if not (self.G.nodes[n].get("label") if n in self.G else None):
                        continue                      # only named points (stations) get a tick
                    f = ls.project(ls0.interpolate(j / (len(via) + 1) * ls0.length))
                    a, b = ls.interpolate(max(f - 0.5, 0)), ls.interpolate(min(f + 0.5, ls.length))
                    L = math.hypot(b.x - a.x, b.y - a.y) or 1.0
                    q = ls.interpolate(f)
                    ticks[str(n)] = ((q.x, q.y), ((b.x - a.x) / L, (b.y - a.y) / L),
                                     self._drawn(r, parallel), side_of.get(id(pl), 1))
        if show_via == "tick" and "via" not in symbols:   # unnamed / context points: nothing
            nodes = [(r, k) for r, k in nodes if k != "via" or r["id"] in ticks]
        keys = sorted({k for _, k in nodes if not (k == "via" and ticks)})
        ring = f'<circle r="{1.1 * lw:.1f}" class="symbol"/>'
        dot = f'<circle r="{0.6 * lw:.1f}" class="symbol via"/>'
        big = f'<circle r="{1.6 * lw:.1f}" class="symbol interchange"/>'

        lines = sorted({ln for r in edges for ln in self._drawn(r, parallel)})
        lrecs = list(self.label_records()) if labels else []
        lfs = _font_sizes(lrecs, lambda r: (T(r["box"][2:4])[0] - T(r["box"][:2])[0],
                                            T(r["box"][:2])[1] - T(r["box"][2:4])[1]))
        fs_text = next((f for r, f in zip(lrecs, lfs) if not r["block"] and not r["via"]), 9)
        fs_block = next((f for r, f in zip(lrecs, lfs) if r["block"]), 9)
        fs_via = next((f for r, f in zip(lrecs, lfs) if r["via"] and not r["block"]), fs_text)

        style = [f"svg {{ font-family: Helvetica, Arial, sans-serif; }}",
                 ".background { fill: white; }",
                 ".title { font-size: 16px; font-weight: bold; }",
                 f".edge {{ fill: none; stroke-width: {lw:.1f}; stroke-linejoin: round; "
                 "stroke-linecap: round; }",
                 f".edge.context {{ stroke-width: {0.6 * lw:.1f}; opacity: 0.6; }}",
                 *(f".line-{_css(ln)} {{ stroke: {self.color(ln)}; }}" for ln in lines),
                 ".symbol { fill: white; stroke: black; stroke-width: 1.2; }",
                 ".symbol.via { stroke-width: 0.8; }",
                 f".symbol.interchange {{ stroke-width: {0.5 * lw:.1f}; vector-effect: non-scaling-stroke; }}",
                 f".tick {{ fill: none; stroke-width: {0.8 * lw:.1f}; stroke-linecap: butt; }}",
                 f".block-outline {{ stroke: black; stroke-width: {2.6 * lw:.1f}; stroke-linecap: round; }}",
                 f".block-fill {{ stroke: white; stroke-width: {2.6 * lw - 2.4:.1f}; stroke-linecap: round; }}",
                 f".label {{ font-size: {fs_text:.1f}px; }}",
                 f".label-block {{ font-size: {fs_block:.1f}px; }}",
                 f".label-via {{ font-size: {fs_via:.1f}px; }}",
                 ".label-box { fill: none; stroke: #999; stroke-width: 0.6; }",
                 ".label.conflict text { fill: #b00; }"]
        out = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
               f'width="{width:.0f}" height="{height:.0f}" viewBox="0 0 {width:.0f} {height:.0f}">',
               "<defs>", "<style>", *style, *([css] if css else []), "</style>"]
        for k in keys:
            body = symbols.get(k, dot if k == "via" else big if k == "interchange" else ring)
            out.append(f'<g id="sym-{_css(k)}" class="symbol-def">{body}</g>')
        out += ["</defs>", '<rect class="background" width="100%" height="100%"/>']
        if title:
            out.append(f'<text class="title" x="12" y="22">{esc(title)}</text>')

        seen = {}
        out.append('<g id="edges">')
        for i, r in enumerate(edges):
            pts = [T(p) for p in r["coords"]]
            drawn = self._drawn(r, parallel)
            k = len(drawn)
            base = _uid(f"e-{r['from']}-{r['to']}", seen)
            for j, ln in enumerate(drawn):
                opts = _offset(pts, side.get(i, 1) * (j - (k - 1) / 2) * lw) if k > 1 else pts
                eid = base if k == 1 else f"{base}-{_css(ln)}"
                ctx = " context" if r["context"] else ""
                head = (f'id="{esc(eid)}" class="edge{ctx} line-{_css(ln)}" '
                        f'data-from="{esc(r["from"])}" data-to="{esc(r["to"])}" '
                        f'data-lines="{esc(",".join(r["lines"]))}"')
                if radius > 0 and len(opts) > 2:
                    out.append(f'<path {head} d="{_rounded(pts, opts, radius)}"/>')
                else:
                    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in opts)
                    out.append(f'<polyline {head} points="{d}"/>')
        out.append("</g>")

        out.append('<g id="nodes">')
        tips = {}                                     # via id -> (tick shape, outward normal)
        free = []                                     # labels without a reserved box
        for r, key in nodes:
            x, y = T((r["x"], r["y"]))
            ref = f"#sym-{_css(key)}"
            attrs = f' data-kind="{esc(r["kind"])}"' if r["kind"] is not None else ""
            attrs += f' data-label="{esc(r["label"])}"' if r["label"] else ""
            nid = esc(_uid("n-" + r["id"], seen))
            bar = self.blocks.get(self._node_of(r["id"])) if r["block"] else None
            if key == "via" and r["id"] in ticks:     # tick on the label side of the line
                (px, py), (tx, ty), drawn, sd = ticks[r["id"]]
                nx_, ny_, sgn = -ty, tx, 1
                b = self.label_boxes.get(self._node_of(r["id"]))
                if b:
                    (cx, cy) = T(((b[0] + b[2]) / 2, (b[1] + b[3]) / 2))
                    if (cx - px) * nx_ + (cy - py) * ny_ < 0:
                        nx_, ny_, sgn = -nx_, -ny_, -1
                off = len(drawn) * lw / 2
                # lines side by side: the tick continues the outermost one on its side
                k = len(drawn)
                ln = max(enumerate(drawn), key=lambda t: sgn * sd * (t[0] - (k - 1) / 2))[1]
                x1, y1 = px + nx_ * (off - lw / 2), py + ny_ * (off - lw / 2)
                x2, y2 = px + nx_ * (off + 0.9 * lw), py + ny_ * (off + 0.9 * lw)
                tips[r["id"]] = (LineString([(x1, y1), (x2, y2)]).buffer(0.8 * lw / 2), nx_, ny_)
                out.append(f'<line id="{nid}" class="node via tick line-{_css(ln)}"{attrs} '
                           f'x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}"/>')
            elif bar:                                 # station block: a bar over its attachment points
                (ax, ay), (bx, by) = T(bar[0]), T(bar[1])
                seg = f'x1="{ax:.1f}" y1="{ay:.1f}" x2="{bx:.1f}" y2="{by:.1f}"'
                out.append(f'<g id="{nid}" class="node block kind-{_css(key)}"{attrs}>'
                           f'<line class="block-outline" {seg}/><line class="block-fill" {seg}/></g>')
            elif key == "interchange":                # ring grows with the lines side by side
                f = max(1.0, (served.get(r["id"], ((), 1))[1] / 2 + 0.6) / 1.6)
                out.append(f'<use id="{nid}" href="{ref}" xlink:href="{ref}" '
                           f'transform="translate({x:.1f} {y:.1f}) scale({f:.2f})" '
                           f'class="node kind-{_css(key)}"{attrs}/>')
            else:
                out.append(f'<use id="{nid}" href="{ref}" xlink:href="{ref}" '
                           f'x="{x:.1f}" y="{y:.1f}" class="node kind-{_css(key)}"{attrs}/>')
            if labels and r["label"] and r["symbol"] == "station" and r["id"] not in boxed:
                free.append((r, x, y))
        out.append("</g>")

        out.append('<g id="labels">')
        for r, x, y in free:
            rad = 1.1 * lw
            out.append(f'<text id="{esc(_uid("l-" + r["id"], seen))}" class="label label-node" '
                       f'x="{x + rad + 2:.1f}" y="{y - rad - 1:.1f}">{esc(r["label"])}</text>')
        for r in lrecs:
            (bx0, by1), (bx1, by0) = T(r["box"][:2]), T(r["box"][2:])
            if r["owner"] in tips:                    # clear of the tick (px vs grid units)
                shape, nx_, ny_ = tips[r["owner"]]
                for _ in range(int(4 * lw)):
                    if shape.distance(_sbox(bx0, by0, bx1, by1)) >= 1.5:
                        break
                    bx0, bx1, by0, by1 = bx0 + nx_, bx1 + nx_, by0 + ny_, by1 + ny_
            cls = "label label-" + r["of"] + (" label-block" if r["block"] else "") + \
                (" label-via" if r["via"] and not r["block"] else "") + \
                (" conflict" if r["conflict"] else "")
            out.append(f'<g id="{esc(_uid("l-" + r["owner"], seen))}" class="{cls}" '
                       f'data-owner="{esc(r["owner"])}">')
            if boxes is True or (boxes == "blocks" and r["block"]):
                out.append(f'<rect class="label-box" x="{bx0:.1f}" y="{by0:.1f}" '
                           f'width="{bx1 - bx0:.1f}" height="{by1 - by0:.1f}"/>')
            rows = str(r["text"]).split("\n")
            anchor = _SVG_ANCHOR[r["ha"]]
            tx = {"start": bx0, "end": bx1, "middle": (bx0 + bx1) / 2}[anchor]
            for j, row in enumerate(rows):
                ty = by0 + (j + 0.78) * (by1 - by0) / len(rows)
                out.append(f'<text x="{tx:.1f}" y="{ty:.1f}" text-anchor="{anchor}">{esc(row)}</text>')
            out.append("</g>")
        out += ["</g>", "</svg>"]
        return "\n".join(out)

    def _svg(self, path, **kw):
        with open(path, "w", encoding="utf-8") as f:
            f.write(self.to_svg(**kw))

    def _place_labels(self, fig, ax, fs):
        """Greedy label slots (8 positions around each station) avoiding lines and other labels."""
        from shapely.geometry import LineString, Point
        recs = [r for r in self.node_records() if r["symbol"] == "station"]
        if not recs:
            return []
        boxes = _label_boxes(fig, ax, recs, fs)
        T = ax.transData.transform
        segs = [LineString([T(p) for p in r["coords"]]) for r in self.edge_records() if len(r["coords"]) > 1]
        k = fig.dpi / 72.0
        points = [Point(*T((r["x"], r["y"]))).buffer(3 * k) for r in self.node_records()
                  if r["symbol"] != "via"]
        choice = _greedy_labels(boxes, segs, points)
        return [(r, _SLOTS[choice[i]]) for i, r in enumerate(recs)]

    def _draw_label_boxes(self, fig, ax, boxes=False):
        """Labels in the boxes the layout reserved: font size from the box height."""
        from matplotlib.patches import Rectangle
        fig.canvas.draw()
        T = ax.transData.transform
        k = fig.dpi / 72.0
        recs = list(self.label_records())
        fss = [f / k for f in _font_sizes(recs, lambda r: tuple(T(r["box"][2:4]) - T(r["box"][:2])))]
        for i, r in enumerate(recs):
            fs = fss[i]
            x0, y0, x1, y1 = r["box"]
            rows = str(r["text"]).split("\n")
            if boxes is True or (boxes == "blocks" and r["block"]):
                ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, lw=0.5, ec="#999",
                                       zorder=11))
            x = {"left": x0, "right": x1, "center": (x0 + x1) / 2}[r["ha"]]
            ax.text(x, (y0 + y1) / 2, "\n".join(rows), ha=r["ha"], va="center", fontsize=fs,
                    linespacing=1.15, zorder=12)

    def _png(self, path, **kw):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=kw.get("figsize", (10, 10)))
        for r in self.edge_records():
            xs, ys = zip(*r["coords"])
            for j, ln in enumerate(self._drawn(r, kw.get("parallel", False))):
                ctx = r["context"]
                ax.plot(xs, ys, color=self.color(ln), lw=kw.get("lw", 3) * (0.6 if ctx else 1 - 0.25 * j),
                        alpha=0.6 if ctx else 1, solid_capstyle="round", zorder=1 if ctx else 2 + j)
        for r in self.node_records():
            big = r["symbol"] == "station"
            if r["symbol"] == "via" and not kw.get("show_via", False):
                continue
            if r["symbol"] in ("end", "junction", "none"):   # implied by the lines, no symbol
                continue
            bar = self.blocks.get(self._node_of(r["id"])) if r["block"] else None
            if bar:
                (x0, y0), (x1, y1) = bar
                ax.plot([x0, x1], [y0, y1], color="k", lw=kw.get("lw", 3) * 2.6,
                        solid_capstyle="round", zorder=10)
                ax.plot([x0, x1], [y0, y1], color="white", lw=kw.get("lw", 3) * 1.8,
                        solid_capstyle="round", zorder=10.5)
                continue
            ax.plot(r["x"], r["y"], "o", ms=6 if big else 3, mfc="white", mec="k", zorder=10)
        if kw.get("title"):
            ax.set_title(kw["title"])
        if self.label_boxes:                  # canvas includes the reserved label space
            ax.update_datalim([c for b in self.label_boxes.values() for c in (b[:2], b[2:4])])
            ax.autoscale_view()
        ax.set_aspect("equal")
        ax.set_axis_off()
        fig.tight_layout()
        if kw.get("labels", True) and self.label_boxes:
            self._draw_label_boxes(fig, ax, kw.get("boxes", False))
        elif kw.get("labels", True):
            fs = kw.get("fontsize", 6)
            for r, (dx, dy, ha, va) in self._place_labels(fig, ax, fs):
                ax.annotate(str(r["label"]), (r["x"], r["y"]), xytext=(dx, dy), ha=ha, va=va,
                            textcoords="offset points", fontsize=fs, zorder=11)
        fig.savefig(path, dpi=kw.get("dpi", 110))
        plt.close(fig)


def _font_sizes(recs, size):
    """Font size per label record (units of ``size``): one size per kind, the smallest that
    fits. Text labels fill their box; data blocks (``block``) leave room for 4 rows."""
    fit = {}
    for r in recs:
        w, h = size(r)
        rows = str(r["text"]).split("\n")
        f = min(0.8 * h / max(len(rows), 4 if r["block"] else 1), 0.95 * w / (0.56 * max(map(len, rows))))
        k = "block" if r["block"] else "via" if r.get("via") else "text"
        fit[k] = min(fit.get(k, f), f)
    return [fit["block" if r["block"] else "via" if r.get("via") else "text"] for r in recs]


# text alignment per box position (E, NE, N, NW, W, SW, S, SE): flush towards the node
_HA = ["left", "left", "center", "right", "right", "right", "center", "left"]
_SVG_ANCHOR = {"left": "start", "right": "end", "center": "middle"}

_SLOTS = [(4, 3, "left", "bottom"), (5, 0, "left", "center"), (4, -3, "left", "top"),
          (-4, 3, "right", "bottom"), (-5, 0, "right", "center"), (-4, -3, "right", "top"),
          (0, 6, "center", "bottom"), (0, -6, "center", "top")]


def _label_boxes(fig, ax, recs, fs):
    """Candidate label boxes (display px) per record for the 8 slots."""
    from shapely.geometry import box
    fig.canvas.draw()
    T = ax.transData.transform
    k = fig.dpi / 72.0
    out = []
    for r in recs:
        px, py = T((r["x"], r["y"]))
        w, h = 0.58 * fs * len(str(r["label"])) * k, 1.15 * fs * k
        cands = []
        for dx, dy, ha, va in _SLOTS:
            x0 = px + dx * k - (w if ha == "right" else w / 2 if ha == "center" else 0)
            y0 = py + dy * k - (h if va == "top" else h / 2 if va == "center" else 0)
            cands.append(box(x0, y0, x0 + w, y0 + h))
        out.append(cands)
    return out


def _greedy_labels(boxes, segs, points):
    """Pick one slot per label: fewest line hits, then no overlap with placed labels / symbols.
    Labels with the fewest free slots go first."""
    from shapely.strtree import STRtree
    seg_tree = STRtree(segs) if segs else None
    pt_tree = STRtree(points) if points else None
    def hits(b):
        n = len(seg_tree.query(b, predicate="intersects")) if seg_tree else 0
        return n + (2 * len(pt_tree.query(b, predicate="intersects")) if pt_tree else 0)
    base = [[hits(b) for b in cands] for cands in boxes]
    order = sorted(range(len(boxes)), key=lambda i: (min(base[i]), sum(c == 0 for c in base[i])))
    placed, choice = [], {}
    for i in order:
        best = min(range(len(boxes[i])), key=lambda j: (
            base[i][j] + 5 * sum(boxes[i][j].intersects(p) for p in placed), j))
        choice[i] = best
        placed.append(boxes[i][best])
    return choice


def _css(name) -> str:
    """Class / id fragment from a data value (letters, digits, '-', '_')."""
    import re
    return re.sub(r"[^A-Za-z0-9_-]", "_", str(name)) or "_"


def _uid(base, seen) -> str:
    """Unique id: ``base``, then ``base-2``, ``base-3`` ... (e.g. parallel pipes)."""
    base = _css(base)
    seen[base] = seen.get(base, 0) + 1
    return base if seen[base] == 1 else f"{base}-{seen[base]}"


def _round_points(pts, radius, step=2.0):
    """The polyline as drawn with rounded bends (arcs sampled about every ``step`` px)."""
    out = [pts[0]]
    for c in _corners(pts, pts, radius):
        if c is None:
            continue
        p, p0, p1, r, cross = c
        ux, uy = p[0] - p0[0], p[1] - p0[1]
        L = math.hypot(ux, uy)
        nx_, ny_ = (-uy / L, ux / L) if cross > 0 else (uy / L, -ux / L)   # towards the centre
        cx, cy = p0[0] + nx_ * r, p0[1] + ny_ * r
        a0 = math.atan2(p0[1] - cy, p0[0] - cx)
        a1 = math.atan2(p1[1] - cy, p1[0] - cx)
        da = (a1 - a0 + math.pi) % (2 * math.pi) - math.pi
        n = max(2, int(abs(da) * r / step))
        out += [(cx + r * math.cos(a0 + da * t / n), cy + r * math.sin(a0 + da * t / n))
                for t in range(n + 1)]
    out.append(pts[-1])
    return out


def _corners(centre, pts, radius):
    """Per inner vertex of ``pts``: None (sharp) or (vertex, arc start, arc end, radius,
    turn sign); ``centre`` as in :func:`_rounded`."""
    def unit(a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        L = math.hypot(dx, dy)
        return (dx / L, dy / L, L) if L else (0.0, 0.0, 0.0)
    for i in range(1, len(pts) - 1):
        a, p, b = pts[i - 1], pts[i], pts[i + 1]
        ux, uy, la = unit(a, p)
        vx, vy, lb = unit(p, b)
        cross, dot = ux * vy - uy * vx, ux * vx + uy * vy
        turn = math.atan2(abs(cross), dot)
        if turn < 1e-3 or not la or not lb:
            yield None
            continue
        c = centre[i]
        inner = (p[0] - c[0]) * (vx - ux) + (p[1] - c[1]) * (vy - uy) > 0
        r = radius + (-1 if inner else 1) * math.hypot(p[0] - c[0], p[1] - c[1])
        t = min(max(r, 0.0) * math.tan(turn / 2), la / 2, lb / 2)
        if t <= 0:
            yield None
            continue
        yield (p, (p[0] - ux * t, p[1] - uy * t), (p[0] + vx * t, p[1] + vy * t),
               t / math.tan(turn / 2), cross)


def _rounded(centre, pts, radius):
    """SVG path data for polyline ``pts`` with arcs at the bends. ``centre`` is the
    unshifted line: a parallel copy on the inside of a bend gets a smaller radius and one
    on the outside a larger one, so the arcs stay concentric."""
    d = [f"M{pts[0][0]:.1f},{pts[0][1]:.1f}"]
    for c, p in zip(_corners(centre, pts, radius), pts[1:-1]):
        if c is None:
            d.append(f"L{p[0]:.1f},{p[1]:.1f}")
            continue
        _, p0, p1, r, cross = c
        d.append(f"L{p0[0]:.1f},{p0[1]:.1f}A{r:.1f},{r:.1f} 0 0 {1 if cross > 0 else 0} "
                 f"{p1[0]:.1f},{p1[1]:.1f}")
    d.append(f"L{pts[-1][0]:.1f},{pts[-1][1]:.1f}")
    return "".join(d)


def _offset(pts, off):
    """Offset a polyline sideways by ``off`` (simple per-vertex miter)."""
    if len(pts) < 2 or not off:
        return pts
    out = []
    for i, p in enumerate(pts):
        a = pts[max(i - 1, 0)]
        b = pts[min(i + 1, len(pts) - 1)]
        dx, dy = b[0] - a[0], b[1] - a[1]
        L = math.hypot(dx, dy) or 1.0
        out.append((p[0] - dy / L * off, p[1] + dx / L * off))
    return out


def schematize(G: nx.MultiDiGraph, directed=True, keep=None, crs=None, coords="original",
               colors=None, start=None, **opts) -> Schema:
    """Reduce, lay out and return a :class:`Schema` (coordinates plus attributes).

    Parameters
    ----------
    G : networkx ``MultiDiGraph``.
        Nodes: ``x``, ``y`` (projected coordinates; without them a start drawing is
        invented, see :func:`~schematify.reduce.add_start_layout`); optional ``label`` (drawn as a station),
        ``kind`` (symbol and CSS class in the SVG), ``symbol`` (``'none'`` hides it, any
        other name picks an SVG symbol), ``label_size``.
        Edges: ``line`` (line key: edges only merge and share a colour within a line; a
        set for edges used by several lines), ``coords`` (geometry, oriented u -> v);
        optional ``label``, ``label_size``, ``dirs``.
    directed : edges point in flow direction (rivers, sewers); ``False`` for transit.
    keep : ``keep(node, attrs) -> bool``; nodes that must not be collapsed. Without it,
        every pass-through node (one edge in, one out, same line) disappears.
    crs : CRS of ``x``/``y``, written to the GIS exports.
    coords : ``'original'`` = fitted into the source extent (overlay in a GIS),
        ``'normalized'`` = grid units.
    colors : {line: colour}; missing lines get a stable colour from their name.
    start : a :class:`Schema` from an earlier run of the same network and options: the
        solver continues from its drawing (see :meth:`Schema.improve`).
    **opts : :class:`~schematify.mip.Options` (``directions``, ``flow``, ``labels``,
        ``page``, ``time_limit``, ``seed``, ``deterministic`` ...).

    Returns a :class:`Schema`; ``S.info`` holds the run statistics (status, conflicts left,
    extent, ...), ``S.save(path)`` writes by extension.
    """
    start_layout = "given"
    if any("x" not in d or "y" not in d for _, d in G.nodes(data=True)):
        G = G.copy()                                  # no geometry: invent a start drawing
        start_layout = add_start_layout(G, seed=opts.get("seed", 0))
    R = contract(G, keep=keep, directed=directed)
    R.graph["via_attrs"] = {n: dict(G.nodes[n]) for _, _, d in R.edges(data=True)
                            for n in d.get("via", ()) if n in G}
    options = Options(**opts)
    node_xy, paths, info = layout(R, directed=directed, options=options,
                                  start=start._start if start is not None else None)
    resume = info.pop("start", None)
    info["start_layout"] = start_layout
    main = set(R.nodes)
    # nodes of G that were contracted carry their original attributes
    for n in list(node_xy):
        if n not in R and n in G:
            R.add_node(n, **G.nodes[n])
    S = Schema(R, node_xy, paths, info, crs=crs, coords=coords, colors=colors, main=main)
    S.source = G
    S._start = resume
    S._args = dict(G=G, directed=directed, keep=keep, crs=crs, coords=coords,
                   colors=dict(colors or {}), **opts)
    return S
