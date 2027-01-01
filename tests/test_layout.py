import math

import networkx as nx
import pytest

from schematify import schematize


def small_net():
    """A river-like tree with a loop: outlet o, trunk o-a-b-c, tributaries, a side loop."""
    pts = {"o": (0, 0), "a": (0.2, 1), "b": (0.1, 2.1), "c": (0.3, 3.2), "t1": (-1, 1.6),
           "t2": (1.2, 2.6), "t3": (1.1, 1.4)}
    G = nx.MultiDiGraph()
    for n, (x, y) in pts.items():
        G.add_node(n, x=x * 1000, y=y * 1000, label=n)
    for u, v, ln in [("a", "o", "main"), ("b", "a", "main"), ("c", "b", "main"),
                     ("t1", "a", "t1"), ("t2", "b", "t2"), ("t3", "a", "t3"), ("t3", "b", "t3")]:
        G.add_edge(u, v, line=ln, coords=[(G.nodes[u]["x"], G.nodes[u]["y"]),
                                          (G.nodes[v]["x"], G.nodes[v]["y"])])
    return G


@pytest.mark.parametrize("D", [4, 6, 8])
def test_directions_and_no_conflicts(D):
    S = schematize(small_net(), directed=True, directions=D, time_limit=20, coords="normalized")
    assert S.info["conflicts_left"] == 0
    for pl in S.paths.values():
        for p, q in zip(pl, pl[1:]):
            ang = math.degrees(math.atan2(q[1] - p[1], q[0] - p[0])) % (360 / D)
            assert min(ang, 360 / D - ang) < 1e-6


def test_flow_down_trunk_vertical():
    G = small_net()
    G.remove_edge("t3", "b")                     # tree: a vertical trunk leaves 2 sides
    for u, v, d in G.edges(data=True):
        if d["line"] == "main":
            d["dirs"] = [-90]
    S = schematize(G, directed=True, directions=4, flow="down", time_limit=20,
                   coords="normalized")
    for (u, v, k), pl in S.paths.items():
        if G.edges[u, v, k]["line"] == "main":
            assert pl[0][0] == pytest.approx(pl[-1][0]) and pl[-1][1] < pl[0][1]


def test_save_formats(tmp_path):
    S = schematize(small_net(), directed=True, directions=8, time_limit=10, crs="EPSG:2056")
    for ext in ("geojson", "svg", "sql", "csv"):
        assert (tmp_path / f"s.{ext}").name in S.save(str(tmp_path / f"s.{ext}"))


def _angles(S):
    out = set()
    for pl in S.paths.values():
        for p, q in zip(pl, pl[1:]):
            if math.dist(p, q) > 1e-9:
                out.add(round(math.degrees(math.atan2(q[1] - p[1], q[0] - p[0])) % 360) % 360)
    return out


def _tree():
    G = small_net()
    G.remove_edge("t3", "b")
    return G


@pytest.mark.parametrize("spec", ["y", "comb", (270, 240, 300, 0, 180)])
def test_oneway_sets_follow_flow(spec):
    from schematify.mip import Directions
    S = schematize(_tree(), directed=True, directions=spec, flow="down", time_limit=20,
                   coords="normalized")
    allowed = {round(a) % 360 for a in Directions(spec).base}
    assert _angles(S) <= allowed            # every segment points along its flow


def test_oneway_set_needs_directed():
    with pytest.raises(ValueError):
        schematize(small_net(), directed=False, directions="y", time_limit=5)


def test_rational_directions():
    from schematify.mip import Directions
    d = Directions((0, 20, 90, 110, 180, 200, 270, 290))
    assert d.lattice == "rational" and d.error < 1.0
    S = schematize(small_net(), directed=False, directions=d.base, time_limit=20, coords="normalized")
    assert S.info["status"] in ("OPTIMAL", "FEASIBLE")


@pytest.mark.parametrize("D", [4, 8, "hex_v"])
def test_label_space(D, tmp_path):
    """Label boxes clear of every line and of each other; the trunk's labels on one side."""
    from shapely.geometry import LineString, box
    G = small_net()
    G.nodes["b"]["label"] = "Station B\nline 2"           # two-line label
    S = schematize(G, directed=True, directions=D, time_limit=30, coords="normalized", labels=True)
    assert S.info["label_conflicts_left"] == 0
    boxes = {r["owner"]: box(*r["box"]) for r in S.label_records()}
    assert set(boxes) == set(G.nodes)
    segs = [LineString([p, q]) for pl in S.paths.values() for p, q in zip(pl, pl[1:])]
    for b in boxes.values():
        assert not any(b.buffer(-1e-6).intersects(s) for s in segs)
    names = list(boxes)
    for i, a in enumerate(names):
        for c in names[i + 1:]:
            assert not boxes[a].buffer(-1e-6).intersects(boxes[c])
    assert S.info["label_side_changes"] == 0
    S.save(str(tmp_path / "s.gpkg"))
    S.save(str(tmp_path / "s.svg"))
    S.save(str(tmp_path / "s.png"))


def test_edge_labels():
    """An edge label (e.g. a catchment block) gets its own box, clear of lines and node labels."""
    from shapely.geometry import LineString, box
    G = small_net()
    G.edges["b", "a", 0]["label"] = "EZG b-a"
    S = schematize(G, directed=True, directions=8, time_limit=30, coords="normalized", labels=True,
                   edge_label_size=(1.2, 0.6))
    recs = list(S.label_records())
    assert [r["owner"] for r in recs if r["of"] == "edge"] == ["b>a"]
    assert S.info["label_conflicts_left"] == 0
    segs = [LineString([p, q]) for pl in S.paths.values() for p, q in zip(pl, pl[1:])]
    boxes = [box(*r["box"]) for r in recs]
    for i, b in enumerate(boxes):
        assert not any(b.buffer(-1e-6).intersects(s) for s in segs)
        assert not any(b.buffer(-1e-6).intersects(o) for o in boxes[i + 1:])


def test_source_stubs_carry_edge_label():
    """A station at a source gets a stub edge above it; its edge label survives contraction."""
    from schematify import add_source_stubs
    G = small_net()
    new = add_source_stubs(G, where=lambda n, d: n == "c")
    assert new == [(("stub", "c"), "c", 0)]
    G.edges[new[0]]["label"] = "EZG c"
    S = schematize(G, directed=True, directions=8, time_limit=30, coords="normalized", labels=True)
    assert any(r["of"] == "edge" and r["text"] == "EZG c" for r in S.label_records())
    assert S.info["label_conflicts_left"] == 0


def test_labels_placed_after(tmp_path):
    """labels='place': no label space in the model, every label still gets a box (big blocks
    collide and are flagged, not dropped) and lands in the editable labels layer."""
    import geopandas as gpd
    G = small_net()
    G.edges["b", "a", 0]["label"] = "EZG b-a"
    want = sum(1 for _, d in G.nodes(data=True) if d.get("label")) + 1
    S = schematize(G, directed=True, directions=8, time_limit=20, coords="normalized", labels="place",
                   label_size=(4, 3), edge_label_size=(4, 3))
    recs = list(S.label_records())
    assert len(recs) == want == S.info["labels_placed_after"]
    assert S.info["label_conflicts_left"] == sum(r["conflict"] for r in recs) > 0
    S.save(str(tmp_path / "p.gpkg"))
    lab = gpd.read_file(tmp_path / "p.gpkg", layer="schema_labels")
    assert len(lab) == want and "conflict" in lab.columns


def test_compressed_hint_keeps_directions():
    from schematify.mip import _compressed
    W = nx.Graph([("a", "b"), ("b", "c"), ("b", "d")])
    pos = {"a": (0, 0), "b": (1, 0), "c": (1, 40), "d": (2, 1)}
    p = _compressed(W, pos, cap=2.0)
    assert math.dist(p["b"], p["c"]) == pytest.approx(2.0, rel=1e-2)   # long edge shortened
    assert math.dist(p["a"], p["b"]) == pytest.approx(1.0, rel=1e-2)   # short edges kept
    assert p["c"][0] - p["b"][0] == pytest.approx(0.0, abs=1e-2)       # still vertical


def test_exports_only_drawn_nodes(tmp_path):
    import json
    G = small_net()
    G.nodes["t1"]["label"] = None                                   # dead end, no symbol
    S = schematize(G, directed=True, directions=8, time_limit=10)
    drawn = {r["id"] for r in S.data_nodes()}
    assert "t1" not in drawn and "a" in drawn
    assert {r["id"] for r in S.data_nodes(all_nodes=True)} >= drawn | {"t1"}
    S.save(str(tmp_path / "s.geojson"))
    fc = json.load(open(tmp_path / "s.geojson", encoding="utf-8"))
    assert {f["properties"]["id"] for f in fc["features"] if f["properties"]["feature"] == "node"} == drawn


def test_svg_structure():
    import xml.etree.ElementTree as ET
    G = small_net()
    G.nodes["b"]["kind"] = "Regenbecken"
    S = schematize(G, directed=True, directions=8, time_limit=10, colors={"main": "#123456"})
    svg = S.to_svg(symbols={"Regenbecken": '<rect x="-5" y="-5" width="10" height="10" class="symbol"/>'})
    ns = {"s": "http://www.w3.org/2000/svg"}
    root = ET.fromstring(svg)
    assert ".line-main { stroke: #123456; }" in root.find("s:defs/s:style", ns).text
    defs = {g.get("id"): g for g in root.findall("s:defs/s:g", ns)}
    assert defs["sym-Regenbecken"].find("s:rect", ns) is not None and "sym-station" in defs
    uses = {u.get("id"): u for u in root.findall("s:g[@id='nodes']/s:use", ns)}
    assert uses["n-b"].get("href") == "#sym-Regenbecken" and uses["n-a"].get("href") == "#sym-station"
    polys = root.findall("s:g[@id='edges']/s:polyline", ns)
    assert polys and all(p.get("class").startswith("edge line-") for p in polys)
    assert len({p.get("id") for p in polys}) == len(polys)


def test_default_colors_stable():
    from schematify.schema import line_color
    assert line_color("Mischabwasser") == line_color("Mischabwasser")
    a = line_color("x")
    assert line_color("x", taken={a}) != a


def test_prune_back_to_kept_nodes():
    from schematify import contract, prune_stubs
    G = nx.MultiDiGraph()
    # kept structures K1 -> K2; a long dead-end branch d2 -> d1 -> j joins between them
    for u, v in [("K1", "j"), ("j", "K2"), ("d2", "d1"), ("d1", "j")]:
        G.add_edge(u, v, line="x", length=500.0)
    keep = lambda n, d: n.startswith("K")  # noqa: E731
    R = prune_stubs(contract(G, keep=keep), keep=keep)
    assert set(R.nodes) == {"K1", "K2"} and R.number_of_edges() == 1
    R = prune_stubs(contract(G, keep=keep), 100, keep=keep)       # only short stubs: kept
    assert "d2" in R


def _star(k=6):
    G = nx.MultiDiGraph()
    G.add_node("hub", x=0, y=0, label="Hub")
    for i in range(k):
        a = math.radians(15 + 360 / k * i)
        n = f"s{i}"
        G.add_node(n, x=1000 * math.cos(a), y=1000 * math.sin(a), label=n)
        G.add_edge(n, "hub", line=f"L{i}", coords=[(G.nodes[n]["x"], G.nodes[n]["y"]), (0, 0)])
    return G


def test_station_block_where_degree_exceeds_directions(tmp_path):
    S = schematize(_star(6), directed=False, directions=4, time_limit=20, coords="normalized")
    assert S.info["conflicts_left"] == 0 and S.info["block_nodes"] == 1
    (a, b) = S.blocks["hub"]
    assert a[1] == pytest.approx(b[1]) and abs(a[0] - b[0]) >= 1        # horizontal bar
    ends = {pl[-1] for pl in S.paths.values()}                          # edges attach along it
    assert len(ends) >= 2 and all(p[1] == pytest.approx(a[1]) for p in ends)
    assert S.node_xy["hub"] == pytest.approx(((a[0] + b[0]) / 2, a[1]))
    assert 'class="node block' in S.to_svg()
    S.save(str(tmp_path / "s.geojson"))
    # 8 directions: no block needed, unless asked for
    assert not schematize(_star(6), directed=False, directions=8, time_limit=10).blocks
    assert schematize(_star(6), directed=False, directions=8, time_limit=10, blocks=5).blocks


def test_context_line():
    from schematify import add_context, prune_stubs
    G = small_net()
    # a river running west -> east across the trunk, through the outfall 'o' (snapped)
    nodes = add_context(G, [(-2000, 300), (-500, 0), (2500, -200)], "river", snap=50,
                        keep_every=1)
    assert "o" in nodes and nodes[0] != "o" and nodes[-1] != "o"
    assert all(d.get("context") for u, v, d in G.edges(data=True) if d["line"] == "river")
    assert set(prune_stubs(G, keep=lambda n, d: bool(d.get("label")))) >= set(nodes)
    S = schematize(G, directed=True, directions=8, flow="down", time_limit=20,
                   coords="normalized")
    assert S.info["conflicts_left"] == 0
    ctx = [r for r in S.edge_records() if r["context"]]
    assert ctx and all(r["lines"] == ["river"] for r in ctx)
    assert 'class="edge context line-river"' in S.to_svg()
