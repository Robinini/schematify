# schematify

Metro-map style schematics of geographic networks: rivers, sewers, water supply, transit.

`schematify` turns a network with real coordinates into a schematic. Edges are restricted
to a chosen set of directions (4, 6, 8, 12, presets such as a downstream "Y", or any list
of angles), neighbours keep their geographic order around each node, no edges
overlap, and the result trades off bends, distortion and compactness. Output goes to
GeoJSON, GeoPackage, SVG, PNG, CSV/WKT or PostGIS SQL, either in grid units or fitted into
the extent of the source data so that it can be overlaid in a GIS.

```python
import networkx as nx
from schematify import schematize

G = nx.MultiDiGraph()            # edges point downstream for rivers and sewers
G.add_node("a", x=2600000, y=1200000, label="Source")
...
G.add_edge("a", "b", line="river", coords=[...])

S = schematize(G, directed=True, directions="y", flow="down", rotate="auto")
# directions: 8 | "hex_v" | "comb" | (270, 210, 330) | (0, 20, 90, ...)
S.save("schema.svg"); S.save("schema.gpkg"); S.save("schema.sql")
S.set_coords("normalized").save("schema_grid.geojson")
```

## Method

A mixed-integer model after Nöllenburg & Wolff, *Drawing and labeling high-quality metro
maps by mixed-integer programming* (IEEE TVCG 17(5), 2011), with these changes:

- **Any direction set:** every allowed angle gets an integer lattice step, so "edge points
  at angle i" stays a linear constraint. Multiples of 45° use the square lattice, multiples
  of 30° the triangular lattice (exact, including vertical), other angles the nearest
  rational step (error well under 1°). Presets: `quad`, `octi`, `hex`, `hex_v`, `dodeca`,
  and one-way sets for directed networks: `y` (270, 210, 330), `y_octi`, `comb`
  (270, 0, 180, a river-atlas pattern). Solved with OR-Tools CP-SAT; constraints are
  switched on by enforcement literals, so the model needs no big-M constants. Bend costs
  come from a per-pair table, so uneven angle sets work too.
- **Reduction first:** chains of pass-through nodes (stations, manholes) are collapsed
  into one edge, drawn as up to three segments, and put back afterwards (`reduce.contract`,
  `reduce.prune_stubs` for trunk maps).
- **Planarisation:** geographic crossings become crossing nodes that lines pass straight
  through, so the order constraints always describe a planar embedding.
- **Crossing constraints on demand:** the model starts without non-crossing constraints.
  After each solve the drawing is checked, separation constraints are added only for pairs
  that conflict, and the solve repeats, seeded with the previous solution. (`presep` adds
  them up front for geographically close pairs; off by default, it made first solutions
  much harder to find.)
- **Order constraint, hard first:** the cyclic order of edges at each node is enforced; if
  no layout is found within the time, a soft version (heavy penalty) guarantees a result
  and reports the nodes where the order was given up (`info["order_broken_at"]`).
- **Flow:** directed networks can be limited to a sector (`flow="down"`, `flow_spread`), rotated so
  the main flow direction points along it (`rotate="auto"`), and given fixed directions
  per edge (edge attribute `dirs`, e.g. a vertical main stem).
- **Candidate widening:** each edge first gets its 3 nearest directions (short time share);
  if CP-SAT proves that infeasible or finds nothing, it retries with 5 and then all.
- **Label space** (`labels=True`): every labelled node gets a box in the model, in one of
  8 positions around it (E, NE, N, ... ). Its size comes from the text (`label_height` per
  line) or is given (`label_size=(w, h)` for all, node attribute `label_size` per node, e.g.
  a fixed data block). Boxes stay clear of the node's own edges and of neighbouring labels
  from the start, and of all other lines and labels lazily, like H4. One side variable per
  line (`label_side='line'`) or for the whole network (`'all'`), relative to the flow or
  edge direction; leaving it costs `w_side`, and leaving the perpendicular of the line costs
  `w_lpos` per 45°. The boxes come back in `info['label_boxes']`, `Schema.label_records()`
  and a `schema_labels` layer (GPKG, GeoJSON); PNG/SVG draw the text in them at one common
  font size (`boxes=True` also draws the outlines).
  A first solve without labels (`label_warm`, share of `time_limit`, default 0.3) gives the
  label model its starting layout, stretched ×2 for block-sized boxes (`label_warm_scale`), and
  its known separations; up to `label_all_pairs` (40) labels, all box pairs are separated up
  front. Without these the label model tends to settle on a stretched first layout or run out
  of lazy rounds.
- **Every label gets a box:** `labels='place'` keeps label space out of the model (large
  networks) and places the boxes greedily afterwards (same 8 positions; fewest hits, then
  perpendicular, then the line's side). Labels the model could not place are filled in the
  same way. Nothing is dropped: boxes touching a line, station or other box are flagged
  (`conflict` in the labels layer, `info['label_conflicts']`) to be moved by hand.
- **Edge labels:** an edge with `label` (or `label_size`; `edge_label_size` for all) gets a
  box around its midpoint, same rules (e.g. the catchment block on the reach above a
  station). `add_source_stubs(G)` adds a short edge above source nodes so they have one too.
- **Page fit** (`page='A4'` / `'A4L'` / `(w, h)`, weight `w_page`): minimises the page height
  needed at the paper's aspect ratio, label boxes included. A slender drawing pays, widening
  is free up to the page shape. Strong weights fold long trunks into a snake. Every run
  reports `extent` and `aspect_h_w`.
- **Rendering:** stations (labelled) as rings; junctions, dead ends and collapsed
  pass-through nodes without a symbol (implied by the lines; `show_via=True` shows the latter).
  An edge shared by several lines is drawn once in its main line's colour (first in `colors`);
  `parallel=True` draws them side by side, metro style. Without label space, labels are placed greedily in one of 8 slots.

## Status

Early prototype. Planned next: lakes as symbols with several
inflows, towns and localities as soft anchors, context features (rivers next to sewers),
station blocks for nodes of high degree with 4 or 6 directions, sheet splitting (A4 pages
with continuation marks).

## Data

`data/london/fetch_london.py` builds the London Underground test network and
`data/london/fetch_thames.py` the River Thames centreline (`examples/london.py --thames`) from
OpenStreetMap (© OpenStreetMap contributors, ODbL 1.0). Project data is never committed.

## License

MIT, see `LICENSE`. The London sample data is OpenStreetMap data under ODbL 1.0.
