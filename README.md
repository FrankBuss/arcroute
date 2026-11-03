# arcroute

A topological PCB autorouter in Rust, in the spirit of TopoR: routes are found as paths through a
triangulation of the board (a rubber-band sketch), not on a grid, and only then get their exact
positions, with arcs at the bends. Input is a Specctra DSN file, output a Specctra session (SES).

Status: work in progress, started 2026-10-31. On the picocart test board (370 connections) it
routes completely in about 5 minutes; KiCad's DRC finds no violation and nothing unconnected.

```
cargo build --release
target/release/arcroute stats  board.dsn                 # what was read
target/release/arcroute svg    board.dsn out.svg         # board model
target/release/arcroute tri    board.dsn out.svg --layer F.Cu   # the triangulation of a layer
target/release/arcroute route  board.dsn -o out.ses -s out.svg   # route
```

Useful options of `route`: `--improve SECONDS` (improvement passes after routing, default 120;
0 = none), `--spread N` (extra spacing of up to N trace widths where there is
room, default 2; 0 = none), `--via-cost` (mm of trace a via is worth, default 12),
`--plane-via-cost` (the same for a via of a plane net, default 2: a plane pad's fanout stays
short and shares a via only with pads close by), `--time-budget` and
`--max-passes` (of the negotiation), `--backtrack SECONDS` (placing the connections the
negotiation left open, default 120), `--ripup-cost`, `--history-cost`, `--seed`, `--pitch` (via
lattice), `--only TEXT` (route only nets whose name contains TEXT), `-c FILE` (the board's
configuration, below).

## Configuration

What a board wants beyond its rules, the DSN does not carry. A configuration file (an
s-expression like the DSN, `--config`) gives it:

```
(arcroute
  (layer PWR (cost 3) (cost 1 +3V3 +5V +1V1 +1V8) (fill))
  (layer F.Cu (cost 2 +3V3 +5V +1V1 +1V8))
  (layer B.Cu (cost 2 +3V3 +5V +1V1 +1V8)))
```

- `(cost F)` on a layer: a millimetre of wire there costs F times its length, for every net;
  `(cost F NAME...)` for the nets named (net or class names; it wins over the layer's own). A
  net's cost is 1 where nothing names it. The search prices every layer's part of the rubber
  band at its cost, and so does the board's cost in the improvement passes: above, the supplies
  take a via down to the power layer for a run longer than its vias cost, other nets keep off it.
- `(fill)`: the layer's copper grows into its free room (step 13).

## Design rules

The rules come from the DSN only, as Specctra defines them: a rule set of the design and one per
net class, each with a default clearance and clearances for pairs of object types (`smd_wire`,
`pin_wire`, `via_via`, `wire_area`, ...). An object takes the typed clearance of its class for the
pair, else its class's default, else the design's typed clearance, else the design's default; two
objects keep the larger of their two values. Keepouts and the board outline are areas. A tool
whose own rules go beyond its DSN export has to write them as typed clearances (for KiCad's
custom rules, e.g. `wire_wire`, `smd_wire`, `pin_wire`, `wire_area` for the edge clearance).

All distances are measured on exact shapes or on polygons that contain them (circles and rounded
ends are drawn around the true arc), and every clearance is kept with a margin of 2 um for
rounding. The verification checks the result against the rules without that margin.

## How it works

1. **DSN** (`sexpr.rs`, `dsn.rs`): the file is read into millimetres. Layers, boundary, planes,
   keepouts, padstacks, images, placement, nets, classes (width, clearances, via) and fixed wiring.
2. **Board model** (`board.rs`, `rules.rs`): every pad becomes a convex polygon per copper layer,
   keepouts and fixed wires become obstacles, nets get their class. Pads of one net joined in
   copper (overlapping, or through the fixed wiring) are one copper (`Pad::joined`): no
   connection is routed between them, and the session writes the fixed wiring out as it came in
   (KiCad's import replaces all tracks by the session's). All margins (wire to obstacle,
   wire to via, wire to wire, wire to outline, via to obstacle) come from one place. A pad whose
   padstack has a rule of its own asks for that clearance, and no typed clearance names it (the
   object beside it keeps its class's default): `scripts/dsn_export.py` writes KiCad connector
   pads so, which KiCad's custom rules for SMD pads do not name either (with the class
   clearance, or `--connector UM` where a project's rule does name them). Pads narrower
   than the class width get a neck width: the widest wire that leaves them straight and keeps its
   clearance from the pads beside them and from wires as wide leaving those. A pad whose centre
   is too close to other copper for its neck gets an anchor: the nearest point of the pad that
   is not, where its wires attach.
3. **Via sites** (`sites.rs`): a hexagonal lattice of points where a via of any class fits on every
   layer, plus fanout candidates in front of every SMD pad along its escape axis (where a via
   just clears the pad, then a via of its net apart). Sites too close for vias of two different
   nets exclude each other; a site on a pad's escape ray blocks that pad.
4. **Triangulation** (`tri.rs`): a constrained Delaunay triangulation per signal layer (spade)
   with the obstacle polygons and the outline as constraints. Every copper outline gets a vertex
   at least every 0.1 mm, so all copper is point features: each sample is a disk a little larger
   than the clearance, and the disks of neighbouring samples cover the outline between them.
   Triangles inside obstacles are blocked. Free via sites are not vertices; a via becomes one when
   a route places it.
5. **Sketch** (`sketch.rs`): a wire is a sequence of edge crossings and via sites; the crossings on
   an edge are ordered, so the wires inside a triangle are non-crossing chords that split it into
   regions. The triangulation is edited when vias and branch nodes come and go, and the wires are
   carried across; an edit that would leave a wire running from one vertex straight to another
   (along an edge, on no side of it) is not made.
6. **Free space** (`space.rs`, `Sketch::room`): the room on an edge for its wires in their order.
   Copper is grouped into lumps (an obstacle no wire may cross, or a single vertex); copper whose
   clearance zone overlaps the zone of an edge's end, directly or through other such copper, is
   glued to that end, since no wire passes between them. The wires nest around both ends: the
   k-th from an end keeps from every copper of that end its margin or the distance of the wire
   inside it plus their spacing. The room is the least, over the wires, of the edge's length
   minus how far the copper of both ends reaches along it. The fixed copper is analysed once per
   edge and wire; placed vias are added when asked.
7. **Routing** (`route/`: `search.rs` the A*, `negotiate.rs` the passes and rip-up,
   `vertices.rs` placing and removing vias and branch nodes, `pull.rs` the band of a partial
   path): A* over (edge, gap) nodes, staying inside one region per triangle; via sites connect
   the layers. A path costs its penalties plus its length as a rubber band (as in triangulation
   A*): every gap is a portal, the part of its edge beside the copper at the ends and the wires
   there with their spacing, and the path pulled tight through the portals so far (the funnel
   algorithm) gives its length up to the last bend and a lower bound beyond; a node is expanded
   again when a cheaper way to it turns up. A detour round a pin costs the length it adds (with
   points fixed on the edges instead, a path weaving through the gaps of a pin row looked
   straight). The connection's length, which the improvement passes compare, is that of its
   band. Connections are sorted by how
   many other airlines they cross (Topola's presort), plane fanouts last. A plane fanout ends
   at any copper of its net that reaches the plane: a via (a new one costs the plane via cost)
   or a wire of its net it tees into, as a manual layout joins a pad to the trace beside it.
   Negotiated congestion as in Freerouting: a path may use an edge
   without room or an occupied site at the price of the wires it has to rip up (with the wires
   attached to them, which go too; on an edge the wires crossing it and the vias whose copper
   takes its room, the cheapest first, and then those it fits without dropped again), which
   grows with the pass; ripped connections are routed in
   the next pass. The negotiation keeps the state with the fewest open connections and ends
   when 8 passes reach none better (or at its time budget), going back to that state. History
   goes only where a route failed or a path took its room from other wires, not on the whole
   path of a wire ripped there (that sent the wire elsewhere where it was not contested, and it
   came back to fight for the same place). An edge the fixed copper alone leaves too short
   is never used. A path is simple: it passes through every triangle and uses every via site
   only once (else it could cross itself or wind around a vertex). A net is a tree: its branch
   points are vertices of the triangulation like vias (on one layer, no drill). A path may start
   or end at a vertex of the tree already routed (a via or branch node), or at a new branch node
   on one of its wires: a new site between two of its crossings, which splits the wire there. A new
   wire is kept only if the band can lay it and every wire near it, as the whole board will be
   laid (checked once the vias and branch nodes the search placed but the wire did not take
   are gone again), and nothing near it is bad then. A wire that does not fit, or leaves a wire beside it
   no room (a rip-up the search did not price), fails at its edges and vias there (in the
   negotiation they get history, and it waits for the next pass); wires beside it that are bad
   without it too were broken already: they are ripped, and it is checked again (while
   backtracking, every wire bad beside it is ripped: the tree places it again).
   **Backtracking** (`backtrack.rs`, rip-up and reroute with locking) places the connections
   the negotiation left open, without history or random factors: a connection is routed,
   ripping what its path needs, and locked; every connection it ripped is placed again the same
   way one level deeper (the last level may rip nothing), where the locked ones are out
   of reach, so no connection rips one that ripped it (the negotiation's ping-pong of two wires
   taking a place from each other pass after pass). A ripped connection that cannot be placed
   again is locked for the one that ripped it, and the edges and vias where its route failed
   are banned; it then searches its next path (three at most). A connection is kept only where
   everything it ripped is placed again and the board is clean around the new wires; anything
   else is put back, so the board never gets worse. The trees grow one level at a time
   (iterative deepening, up to six): most connections fit with a shallow tree, and a deep one
   costs many times more. A connection that failed on a board (`Sketch::revision`, fresh on
   every change) is not tried there again, and a lay round that changes nothing ends the
   rounds. Wires
   leaving one pad keep at least a right angle apart (`board::side_by_side`: through different
   sides of a rectangular pad), otherwise the connection branches off the tree away from the
   pad, whichever is shorter as a rubber band; no path runs through a pad. Wires of one net do not overlap
   (they keep their widths apart), except around copper of their net, which they both meet.
   A wire keeps its clearance from the pads of its net it does not end at, as from other copper
   (`board::Who`: its net and its end pads; pads of one net whose copper overlaps are one):
   copper between it and such a pad would join pads it does not connect (a solder bridge in
   reflow), so it leaves its own pads straight between their neighbours. The router, the band
   and the verification all keep this rule.
8. **Embedding** (`band/`: `mod.rs` the corridors, `path.rs` the band's geometry, `order.rs`
   the order pieces are laid in, `neighbours.rs` the laid wires as copper, `spread.rs`): every
   wire piece is a rubber band through its corridor. Its portals are its crossings, each side a
   disk at the vertex; copper beyond the corridor's walls whose disk reaches in is added. The corridor is cut into cells sampled by
   transversals, each cut down to its part outside the copper's disks, and the point funnel
   through them finds the bends; the exact path is an arc spline: tangents between the bends'
   disks and arcs around them. As a band pinned at its ends, it passes copper no closer than
   its ends lie to it (no disk reaches over an end: a pad at the clearance limit, or spreading
   where there is no room for it). Near a narrow end pad (within its neck reach and as far again as
   copper keeps a wire) the wire is necked; copper whose whole disk lies in that zone is passed at
   the necked width, and the output is necked in all of it. A piece ends at a pad, a via or a
   branch node.
   Pieces are laid inner first, each beside the wires of other nets laid before it, whose
   centre lines are copper to it (points close enough that the line between two comes at most
   a quarter of the 2 um margin nearer, each a disk of the two wires' spacing). Every piece is
   first laid on its own, with each portal disk the vertex margin plus the stack of the wires
   nested on the edge (the sum the router's room uses); the copper it bends around then tells
   which wires it nests around, and a depth-first order lays those first. Laid again in that
   order, a portal disk is only the vertex's own margin once the wires nested toward it are
   laid, else still their stack, so that a wire leaves the room the router counted on for the
   wires not laid yet. A laid wire's side follows from the sketch: near copper the piece keeps
   off (closer than both their distances allow), that copper's side; in a cell of the corridor,
   the order on its portal edges or else the cell's wall; outside, the wall it reaches in
   across. Its distance is the spacing, summed over the wires between the two on the nearest
   edge both cross. Pieces that do not neighbour each other are laid in parallel waves (the
   same result as one after another). A band squeezed between disks that overlap by at most a
   quarter of the margin passes between them: wires packed as tightly as the rules allow fit.
9. **Verification** (`embed.rs`): the result is checked against the rules (arcs measured on
   sub-chords plus their bulge) and for pads two wires leave side by side (less than a right angle apart,
   `board::side_by_side`, the rule the router keeps).
10. **Laying** (`main.rs::lay`): no wire the band cannot lay or that breaks a rule is output; it
   is routed again with history where it failed (negotiation passes), and the connections still
   open are placed by backtracking, round after round while the rounds reach clean states with
   fewer open connections and still change the board (two rounds without a
   better one end it); the result is the best of them. A wire still bad after two rounds without
   any clean state is given up (its connection stays open). Then every branch node moves towards the Steiner point of its wires (the Fermat
   point of where they leave it, as far as the triangles around it allow and outside the neck
   zones of its net's pads); a move whose wires are then bad is taken back, the others are
   kept (`main.rs::relax`).
11. **Improvement passes** (`route/improve.rs`): on the routed, laid board every via with
   another via of its net nearer than the via cost (all its wires at once, so the via can go)
   and every connection in turn is ripped and routed again with the others fixed (the search prices what the board's cost does: no congestion
   history, which is the negotiation's means of spreading wires out); the result is kept where
   the board's cost (wire length plus a via cost per via) goes down and the board stays clean
   around it (checked once the cost is known); else the board is put back as it was. After the
   first pass, only trials of a net or near wires a kept trial changed are made again. Then the
   board is laid again.
12. **Spreading** (`band/spread.rs`, `main.rs::spread`), the last step: the wires keep extra
   distance from other copper and from one another where there is room. Every edge with wires
   shares half its room out over its gaps, at most `--spread` times its widest wire; each piece
   of copper (an obstacle, a via, an outline vertex) takes the least share of its edges, as a band
   passes it at one distance all along; necked crossings get none. Two wires keep the less
   extra of theirs (each the least of the copper at its portals). The embedding is redone with
   these extras; every wire that is then not laid or in violation takes the extra back from all
   the copper along it, and the embedding is redone, until no wire is.
13. **Fill** (`fill.rs`, layers with `(fill)` in the configuration): every net takes the part of
   the layer nearer to its copper than to other copper, so that only the gaps between nets stay
   free, as on a board made by isolation milling. The copper is sampled finely (wires and vias
   as centre points with their half width or radius, pads and fixed wiring as outline points); a
   point p in the Voronoi cell of a point a of net A is filled when `|pb| - r_b >= |pa| - r_a + g`
   for every point b of another net (g: the clearance from a wire of A to b's copper, at least
   the wire-to-wire one of the two nets). The distances to sampled copper are 1-Lipschitz, so
   two fills are at least g apart and a fill keeps g from other copper. Each condition is the
   convex side of a hyperbola branch; the tangent at its vertex bounds it from the safe side, so
   the cells are clipped by half-planes. The cells of a net are merged, the board's edge band and
   the keepouts and netless copper with their clearance cut out (`i_overlay`), and parts cut off
   from the net's copper dropped.
14. **SES** (`ses.rs`): wires as paths and arcs (qarc, at most a quarter circle each) per layer,
   and vias; a run within 2 um of straight (the rounding margin) is written straight, an arc too,
   and an arc ending in a pad of its net goes out as a polygon tangent to it from outside, within
   the tolerance (KiCad reports an arc ending in a pad unconnected). The fixed wiring goes out as
   it came in, the fills as polygon wires with their holes as windows (`ses_check.py` makes
   them zones of their net).

## Sources

Dai, Dayan, Staepelaere: *Topological routing in SURF: generating a rubber-band sketch* (DAC 1991);
Staepelaere: *Geometric transformations for a rubber-band sketch* (UCSC-CRL-92-39); Dayan: *Rubberband
based topological router* (PhD thesis, UCSC 1997, the basis of TopoR and gEDA's toporouter);
Leiserson, Maley: *Algorithms for routing and testing routability of planar VLSI layouts* (STOC 1985);
McMurchie, Ebeling: *PathFinder* (negotiated congestion); Dees, Karger: *Automated rip-up and
reroute techniques* (DAC 1982); Freerouting (rip-up passes, last-mile rip-up, clearance matrix); KiCad (how its DRC resolves rules and measures distances).
