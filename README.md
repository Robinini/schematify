# schematify

Metro-map style schematics of networks with geographic coordinates, e.g. rivers, sewers,
water supply or transit lines.

`schematify` takes a [networkx](https://networkx.org) graph with real coordinates and
redraws it as a schematic. Edges only use a chosen set of directions, neighbours keep their
geographic order around each node, lines do not overlap, and the layout trades off bends,
distortion and compactness. The result can be saved as SVG or PNG, or as GIS data
(GeoPackage, GeoJSON, CSV/WKT, PostGIS SQL) fitted into the extent of the source data, so it
can be overlaid on the map and edited there.

It draws the kind of schematic known as a metro map, tube map, subway or transit diagram
(in the style Harry Beck introduced for the London Underground), a network schema or
schematic plan (*Schemaplan*, *Netzplan*). The layout is octilinear by default, or uses any
other set of angles. The method is the mixed-integer programming (MIP) model of
**Martin Nöllenburg and Alexander Wolff** (2011), extended and solved with Google OR-Tools
CP-SAT: see [How it works](#how-it-works).

<p align="center">
  <a href="docs/london_geo.svg"><img src="docs/london_geo.svg" width="38%" alt="London Underground drawn from its real coordinates"></a>
  <a href="docs/london.svg"><img src="docs/london.svg" width="60%" alt="London Underground as an octilinear schematic"></a>
  <br><em>London Underground: real coordinates (left) and the schematic on 8 directions
  (right). Interchanges are rings, the other stations ticks, lines sharing a track run
  side by side, bends are rounded. Click an image to open it full size.</em>
</p>

<p align="center">
  <a href="docs/london_all.svg"><img src="docs/london_all.svg" width="80%" alt="London Underground with every station named"></a>
  <br><em>The same network with every station named, the ones between junctions in
  smaller type. Open it full size and zoom in.</em>
</p>

<p align="center">
  <a href="docs/river_geo.svg"><img src="docs/river_geo.svg" width="38%" alt="A made-up river drawn from its coordinates"></a>
  <a href="docs/river.svg"><img src="docs/river.svg" width="38%" alt="The river as a comb schematic"></a>
  <br><em>A made-up river with tributaries, drawn as a comb: the main river straight
  down, tributaries joining from the side.</em>
</p>

<p align="center">
  <a href="docs/london_blocks_geo.svg"><img src="docs/london_blocks_geo.svg" width="38%" alt="London Underground and the Thames from real coordinates"></a>
  <a href="docs/london_blocks.svg"><img src="docs/london_blocks.svg" width="60%" alt="London on 4 directions with station blocks and the Thames"></a>
  <br><em>A plainer style: London on 4 directions only, without names and with one
  line per track. Stations with more lines than directions become station blocks, and
  the Thames is added as a context line.</em>
</p>

The London examples use OpenStreetMap data (© OpenStreetMap contributors, ODbL), edited
for this demo: see [Examples and data](#examples-and-data).

## Install

```sh
pip install "schematify[all] @ git+https://github.com/Robinini/schematify"   # Python >= 3.10
```

Dependencies: networkx, shapely, OR-Tools. Extras: `geo` (geopandas, for GeoPackage), `png` (matplotlib), `all`.

## Quick start

```python
import networkx as nx
from schematify import schematize

G = nx.MultiDiGraph()                      # directed: edges point downstream
G.add_node("a", x=2600000, y=1200000, label="Source")
G.add_node("b", x=2600400, y=1199000, label="Mouth")
G.add_edge("a", "b", line="river", coords=[(2600000, 1200000), (2600400, 1199000)])

S = schematize(G, directed=True, crs="EPSG:2056", directions=8, time_limit=30)
S.save("schema.svg")
S.save("schema.gpkg")                      # layers schema_nodes, schema_edges, schema_labels
print(S.info["status"], S.info["conflicts_left"])
```

**Input graph.** Nodes need `x`, `y` in a projected CRS. A node with a `label` is drawn as
a station. Optional node attributes: `kind` (picks the SVG symbol and CSS class), `symbol`
(`"none"` hides the node), `keep=True` (never collapsed), `block=True` (draw as a station
block). Edges need `line`, the key that decides which edges belong
together: they merge and share a colour only within one line. Use a set for an edge that
several lines share. Edges can have `coords`, the geometry from u to v (else a straight
line between the nodes). `context=True`
marks a context line (see below). For rivers and
sewers, point the edges in flow direction and pass `directed=True`; for transit, use
`directed=False`.

**Networks without coordinates.** A plain networkx graph works too: if nodes have no
`x`/`y`, schematify first invents a drawing with networkx (a planar graph starts from a
crossing-free planar layout, relaxed with a spring layout if that stays crossing-free;
other graphs get a spring layout) and lays out from there. `S.info["start_layout"]` says
which was used. The result is only as good as that start: the geographic order that
guides a real network is made up here. Call `add_start_layout(G)` yourself to check or
adjust the positions first.

```python
G = nx.MultiDiGraph()
G.add_edges_from([("a", "b"), ("b", "c"), ("b", "d"), ("d", "e")], line="l")
S = schematize(G, directed=False, directions=8, keep=lambda n, d: True)
```

**Reduction.** Pass-through nodes (one edge in, one out, same line) are collapsed before the
layout and put back along the edge afterwards. Pass `keep=lambda n, d: ...` for nodes that
must stay, e.g. structures or gauging stations.

## Settings

All settings are keyword arguments of `schematize`; `help(schematify.Options)` describes
each one. The main groups:

| Group | Settings | Example |
|---|---|---|
| Directions | `directions`: count, preset or angles | `8`, `"hex_v"`, `"comb"`, `(270, 210, 330)` |
| Flow (directed networks) | `flow`, `flow_spread`, `rotate`, edge attribute `dirs` | `flow="down", rotate="auto"` |
| Costs | `w_bend`, `w_pos`, `w_len` | bends vs. distortion vs. compactness |
| Geometry | `min_len`, `via_len`, `min_dist`, `subdivide`, `order`, `hint_cap` | |
| Labels | `labels`, `label_size`, `edge_label_size`, `label_height`, `label_gap`, `label_side`, `via_labels` | `labels="place", via_labels=True` |
| Context lines | `w_context`, edge attribute `context` | `w_context=0.3` |
| Station blocks | `blocks`, `block_angle`, node attribute `block` | `blocks=5` |
| Page | `page`, `w_page` | `page="A4"` |
| Solver | `time_limit`, `workers`, `max_rounds`, `seed`, `deterministic`, `verbose` | `time_limit=120, seed=1` |
| Output | `crs`, `coords`, `colors` | `coords="normalized"` (grid units) |

Direction presets: `quad`, `octi`, `hex`, `hex_v`, `dodeca`, and one-way sets for directed
networks: `y` (down, down-left, down-right), `y_octi`, `comb` (trunk down, tributaries
sideways).

## Longer and repeatable runs

The solver stops at `time_limit` with the best drawing found so far
(`S.info["status"]` is `FEASIBLE`; `OPTIMAL` means proven best). Small networks finish in
seconds; a network like London improves for many minutes. Leftover kinks and crowded
corners usually mean more time would help.

- **Continue a run:** `S.improve(600)` carries on from the drawing in `S` for another 600 s
  and returns whichever is better (fewer conflicts, then lower objective), so it can be
  chained: `S = S.improve(600).improve(600)`. `schematize(..., start=S)` does the same
  with changed output settings.
- **Repeatable runs:** by default the solver runs several threads that race each other,
  and a run stops after a number of seconds, so two runs can differ slightly. With
  `deterministic=True`, the same input, options, `seed` and `workers` give the same map
  on every run (with the same schematify and OR-Tools versions): the threads take turns, and `time_limit` counts solver work units
  ("deterministic seconds") instead of seconds. This is slower to reach the same
  quality; give it more time.
- **Variants:** change `seed` (e.g. `seed=1`, `seed=2`) for different, equally valid
  drawings, and keep the one you like.

## Preparing networks

Helpers in `schematify.reduce` (also importable from `schematify`):

- `contract(G, keep)`: collapse pass-through chains (done inside `schematize` too).
- `add_start_layout(G, seed=0)`: invented positions for nodes without `x`/`y` (done
  inside `schematize` when needed).
- `prune_stubs(G, min_length=inf, keep)`: remove dead-end branches that do not end at a
  kept node, so the map starts and ends at important nodes. With a `min_length`, only
  shorter dead ends are removed.
- `add_source_stubs(G)`: add a short edge above source nodes, so they can carry an edge
  label.
- `add_context(G, geometry, line, snap=...)`: add a context line, e.g. a river next to a
  sewer network or a coastline next to a railway. It is laid out with the network, so it
  stays on the right side and crossings stay right, but it bends and shortens more freely
  (`w_context`), ignores `flow`, is never pruned and is drawn thinner and lighter. Network
  nodes within `snap` become points on it (e.g. outfalls on a river).

## Station blocks

A node can have at most one edge per direction, so with 4 directions a node with 6 edges
cannot be drawn as a point. Such nodes become station blocks: a straight bar with several
attachment points, as interchanges are drawn on metro maps. The bar runs across the flow
(else horizontally, `block_angle` to choose) and the edges keep their geographic order
along both sides. `blocks=5` makes blocks from degree 5 on even where a point would fit;
`block=True` on a node forces one. The node's position is the middle of the bar; the bar is
in `S.blocks`, the `schema_blocks` layer and the SVG (`class="node block"`).

## Output

`S.save(path)` writes by file extension:

- **GIS data:** `.gpkg`, `.geojson`, `.csv`, `.sql`. These contain edges, drawn nodes and
  label boxes; `all_nodes=True` adds junctions, dead ends and collapsed nodes. With
  `coords="original"` (default) the schematic is fitted into the source extent and CRS.
- **`.svg`:** made for restyling. A `<style>` block holds one CSS class per line
  (`.line-<name>`) and for symbols and labels. Every node kind has one symbol in `<defs>`
  (`<g id="sym-<kind>">`), and nodes are `<use>` references to it, so changing the symbol
  for a kind is one edit. Ids and `data-*` attributes come from the data (`n-<node id>`,
  `e-<from>-<to>`, `data-label`, `data-lines`). Symbols can also be given directly:

  ```python
  S.save("schema.svg", symbols={
      "storage_tank": '<rect x="-5" y="-5" width="10" height="10" class="symbol"/>',
      "pump": '<path d="M0,-6 L6,5 L-6,5 Z" class="symbol"/>'},
      css=".line-river { stroke-width: 6px; }")
  ```
- **`.png`:** quick look via matplotlib.

Line colours come from `colors={line: colour}`. Lines without a colour get one from a hash
of their name, so a line keeps its colour across maps and runs. An edge shared by several
lines is drawn once, in the colour of the first of them in `colors`. `parallel=True` draws
them side by side instead, metro style.

For a metro-map look, as in the London figure:

```python
S = schematize(G, directed=False, directions=8, labels="place",
               via_labels=True, via_len=2)        # name the stations between junctions too
S.save("map.svg", parallel=True, show_via="tick", interchange=True, radius=10)
```

`show_via="tick"` marks stations between junctions with a short tick on the label side,
`interchange=True` draws stations served by several lines as larger rings, and `radius`
rounds the bends (px). `via_len` gives each of those stations room along its line.
Lines drawn side by side keep their order along the whole map (the order of `colors`,
then by name), so a line does not switch sides between stations.

Labels: with `labels=True` the layout reserves a box per label; with `labels="place"`
the boxes are placed after the layout (faster on large networks). Either way every label
gets a box; boxes that collide are flagged (`conflict` in the labels layer) so they can be
moved by hand.

## How it works

A mixed-integer model after Martin Nöllenburg and Alexander Wolff, *Drawing and labeling
high-quality metro maps by mixed-integer programming*, IEEE Transactions on Visualization
and Computer Graphics 17(5), 626–641, 2011
([doi:10.1109/TVCG.2010.81](https://doi.org/10.1109/TVCG.2010.81)), solved with OR-Tools
CP-SAT. Changes from the paper:

- **Any direction set:** every allowed angle gets an integer lattice step, so "edge points
  at angle i" stays a linear constraint. Multiples of 45° use the square lattice, multiples
  of 30° the triangular lattice (exact, including vertical), other angles the nearest
  rational step (error well under 1°). Constraints are switched on by enforcement literals,
  so the model needs no big-M constants. Bend costs come from a per-pair table, so uneven
  angle sets work too.
- **Reduction first:** collapsed chains are drawn as up to three segments (two free bend
  points).
- **Planarisation:** geographic crossings become crossing nodes that lines pass straight
  through, so the order constraints always describe a planar embedding. Two lines only
  cross if one clearly passes from one side of the other to the other; lines that touch or
  run along each other (a station a few metres off another line's track) do not. Edges
  leaving a node at nearly the same angle are ordered by where their lines go on.
- **Crossing constraints on demand:** the model starts without non-crossing constraints.
  After each solve the drawing is checked and separation constraints are added only for
  conflicting pairs; then it solves again, seeded with the previous solution. The round
  returned is the best by objective and remaining conflicts, not simply the last.
- **Order constraint:** the cyclic order of edges at each node is kept; if no layout is
  found in time, a soft version guarantees a result and reports where the order was given
  up (`info["order_broken_at"]`).
- **Compressed start:** the solver starts from the geography, but edges longer than
  `hint_cap` (8) median edges are shortened to that length, directions kept. Otherwise one
  long edge, e.g. a collector between two villages, starts and usually stays stretched.
- **Candidate widening:** each edge first gets its 3 nearest directions; if that is
  infeasible or nothing is found, it retries with 5 and then all.
- **Label space:** a box per label in one of 8 positions, clear of lines and other boxes
  (own edges and nearby labels up front, the rest lazily). One preferred side per line;
  leaving it costs `w_side`. A first solve without labels warm-starts the label model.
- **Station blocks:** the node is replaced by a chain of sub-nodes joined by edges with a
  fixed direction; its edges are spread over the sub-nodes per side of the bar, in
  geographic order, and the order constraint holds at each sub-node.
- **Context lines:** their bend, distortion and length costs are scaled by `w_context`,
  and they take part in the non-crossing constraints like any other edge.
- **Page fit:** `page="A4"` minimises the page height needed at the paper's aspect ratio,
  label boxes included.

## Status

Large networks (several hundred edges) can still end with conflicts left in the time
limit; they are reported in `S.info["conflicts_left"]` and can be fixed by hand in the GIS
output.

## Examples and data

- `examples/readme_figures.py`: the figures above (`docs/*.svg`); e.g. `--only london --time 600 --improve 2` for the long flagship run.
- `examples/london.py`: London Underground (`--thames` adds the river as a context line,
  `--directions 4` gives station blocks).
- `data/london/fetch_london.py`, `fetch_thames.py`: build the sample data from OpenStreetMap
  (© OpenStreetMap contributors, ODbL 1.0). The data is simplified and edited for this
  demo, so it is not a faithful copy of OpenStreetMap: stations are reduced to one point,
  links are straight station-to-station lines, and two links are dropped where a route in
  OpenStreetMap skips a station (Marble Arch – Oxford Circus on the Central line, Temple –
  Mansion House on the District line; see `SKIP_LINKS` in `fetch_london.py`).

## License

MIT, see `LICENSE`. The London sample data is derived from OpenStreetMap (ODbL 1.0) and
edited for this demo.
