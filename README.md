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
room, default 2; 0 = none), `--via-cost` (mm of trace a via is worth), `--time-budget` and
`--max-passes` (of the negotiation), `--ripup-cost`, `--history-cost`, `--seed`, `--pitch` (via
lattice), `--only TEXT` (route only nets whose name contains TEXT).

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
   keepouts and fixed wires become obstacles, nets get their class. All margins (wire to obstacle,
   wire to via, wire to wire, wire to outline, via to obstacle) come from one place. Pads narrower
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
   `vertices.rs` placing and removing vias and branch nodes): A* over (edge, gap) nodes, staying
   inside one region per triangle; via sites connect the layers. Connections are sorted by how
   many other airlines they cross (Topola's presort), plane fanouts last. Negotiated congestion as in Freerouting: a path may use an edge
   without room or an occupied site at the price of the wires it has to rip up, which grows with
   the pass; ripped connections are routed in the next pass; a last-mile rip-up clears the
   airlines of the few connections that stay open. An edge the fixed copper alone leaves too short
   is never used. A path is simple: it passes through every triangle and uses every via site
   only once (else it could cross itself or wind around a vertex). A net is a tree: its branch
   points are vertices of the triangulation like vias (on one layer, no drill). A path may start
   or end at a vertex of the tree already routed (a via or branch node), or at a new branch node
   on one of its wires: a new site between two of its crossings, which splits the wire there. A new
   wire is kept only if the band can lay it and the wires beside it (a wire that does not fit
   gets history there and waits for the next pass; the neighbours it pushes out are ripped). One
   wire per pad: a second one only on the opposite side, otherwise the connection branches off
   the tree away from the pad; no path runs through a pad. Wires of one net do not overlap
   (they keep their widths apart), except around copper of their net, which they both meet.
8. **Embedding** (`band/`: `mod.rs` the corridors, `path.rs` the band's geometry, `neighbours.rs`,
   `spread.rs`): every wire piece is a rubber band through its corridor. Its portals are its
   crossings, each side a disk at the vertex whose radius is
   the vertex margin plus the nested wires (the same stack the room uses); copper beyond the
   corridor's walls whose disk reaches in is added. The corridor is cut into cells sampled by
   transversals, each cut down to its part outside the copper's disks, and the point funnel
   through them finds the bends; the exact path is an arc spline: tangents between the bends'
   disks and arcs around them. An end point that lies inside the disk next to it (a pad at the
   clearance limit) leaves it radially. Near a narrow end pad (within its neck reach and as far again as
   copper keeps a wire) the wire is necked; copper whose whole disk lies in that zone is passed at
   the necked width, and the output is necked in all of it. A piece ends at a pad, a via or a
   branch node.
   The pieces are laid on their own first; then, round by round, a piece too close to a wire of
   another net is laid again with that wire's centre line beside it as copper (as in
   rubber-band routing, a wire goes round the wires inside it), and kept where it fits.
9. **Verification** (`embed.rs`): the result is checked against the rules (arcs measured on
   sub-chords plus their bulge) and for pads two wires leave side by side (closer than
   `board::OPPOSITE`, about 155 degrees apart).
10. **Laying** (`main.rs::lay`): no wire the band cannot lay or that breaks a rule is output; it
   is routed again with history where it failed, and after a few rounds given up (its connection
   stays open). Then every branch node moves towards the Steiner point of its wires (the Fermat
   point of where they leave it, as far as the triangles around it allow), kept while the
   result stays clean (`main.rs::relax`).
11. **Improvement passes** (`route/improve.rs`): on the routed, laid board every connection in
   turn is ripped and routed again with the others fixed (plane fanouts may now share a via);
   the result is kept where the board's cost (wire length plus a via cost per via) goes down
   and the board stays clean around it; else the board is put back as it was. Then the board
   is laid again.
12. **Straight exits** (`main.rs::straighten`): wires keep apart from the pads of their net they
   do not end at as from other copper, so they leave their pads straight between their
   neighbours instead of fanning together; a wire that is then not laid or in violation takes
   it back.
13. **Spreading** (`band/spread.rs`, `main.rs::spread`), the last step: the wires keep extra
   distance from other copper and from one another where there is room. Every edge with wires
   shares half its room out over its gaps, at most `--spread` times its widest wire; each piece
   of copper (an obstacle, a via, an outline vertex) takes the least share of its edges, as a band
   passes it at one distance all along; necked crossings get none. The embedding is redone with
   these extras; every wire that is then not laid or in violation takes the extra back from all
   the copper along it, and the embedding is redone, until no wire is.
14. **SES** (`ses.rs`): wires as paths and arcs (qarc, at most a quarter circle each) per layer,
   and vias; a run within 2 um of straight (the rounding margin) is written straight, an arc too.

## Sources

Dai, Dayan, Staepelaere: *Topological routing in SURF: generating a rubber-band sketch* (DAC 1991);
Staepelaere: *Geometric transformations for a rubber-band sketch* (UCSC-CRL-92-39); Dayan: *Rubberband
based topological router* (PhD thesis, UCSC 1997, the basis of TopoR and gEDA's toporouter);
Leiserson, Maley: *Algorithms for routing and testing routability of planar VLSI layouts* (STOC 1985);
McMurchie, Ebeling: *PathFinder* (negotiated congestion); Freerouting (rip-up passes, last-mile
rip-up, clearance matrix); KiCad (how its DRC resolves rules and measures distances).
