//! The A* search for one connection over gaps, via sites and branch points.

use super::*;
use pull::{Band, Portals};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Node {
    /// standing in gap `gap` of `edge` on `layer`, moving into triangle `into`
    Gap { layer: usize, edge: usize, gap: usize, into: usize },
    /// standing at via site `site` on `layer`; `changed` = after the layer change (may leave
    /// into the surrounding triangles), otherwise just arrived (may only change layer or stop)
    Site { site: usize, layer: usize, changed: bool },
    /// standing on wire `wire` of the net between its steps `step` and `step + 1` (in one
    /// triangle of `layer`), where a new branch node would split it
    Branch { layer: usize, wire: usize, step: usize },
}

/// How a move passes on: across a portal (left and right as seen moving on) or to a point.
#[derive(Clone, Copy)]
enum Pass {
    Portal(V, V),
    Point(V),
}

/// What a path passes, as a Bloom filter: a triangle or via site not in it is not on the path.
#[derive(Clone, Copy, Default)]
struct PathSet([u64; 4]);

/// A triangle (layer, index) or a via site as a key of a `PathSet`.
#[derive(Clone, Copy, PartialEq)]
enum PathItem {
    Tri(usize, usize),
    Site(usize),
}

impl PathSet {
    fn bits(item: PathItem) -> [(usize, u64); 2] {
        let key = match item {
            PathItem::Tri(l, f) => ((f as u64) << 3) | l as u64,
            PathItem::Site(s) => ((s as u64) << 3) | 7,
        };
        let h = key.wrapping_mul(0x9E3779B97F4A7C15);
        [((h >> 56) as usize & 3, 1 << ((h >> 50) & 63)), ((h >> 40) as usize & 3, 1 << ((h >> 34) & 63))]
    }

    fn with(mut self, item: PathItem) -> PathSet {
        for (i, m) in Self::bits(item) {
            self.0[i] |= m;
        }
        self
    }

    fn may_contain(&self, item: PathItem) -> bool {
        Self::bits(item).iter().all(|&(i, m)| self.0[i] & m != 0)
    }
}

/// A* open set: (estimated total, cost so far, node, its state)
type Heap = BinaryHeap<Reverse<(OrderedFloat<f64>, OrderedFloat<f64>, Node, u32)>>;

/// What a search knows about its connection.
struct SearchCtx<'b> {
    net: usize,
    /// the wire as copper sees it (ending at the source and target pads)
    who: Who,
    width: f64,
    to_plane: bool,
    /// whether free via sites may be used (else only the vias placed already)
    new_vias: bool,
    /// (layer, edge) of a target pad's boundary -> pad
    target_edge: HashMap<(usize, usize), usize>,
    /// end pads narrower than the class width
    necks: Vec<&'b Pad>,
    /// per (layer, triangle): the wires of the target's tree through it (wire, step before)
    /// where a new branch node would end the connection
    branches: HashMap<(usize, usize), Vec<(usize, usize)>>,
}

impl Node {
    fn layer(self) -> usize {
        match self {
            Node::Gap { layer, .. } | Node::Site { layer, .. } | Node::Branch { layer, .. } => layer,
        }
    }
}

impl SearchCtx<'_> {
    /// Width of the wire at p: necked down near narrow end pads.
    fn width_at(&self, p: V) -> f64 {
        self.necks.iter().filter(|pd| pd.necked_at(p, 0.0)).fold(self.width, |w, pd| w.min(pd.neck))
    }
}

/// Values a search computes once: via penalties per site, the gap of a free site per layer,
/// edge penalties per (layer, edge, gap, half width).
#[derive(Default)]
struct SearchCache {
    via: HashMap<usize, Option<f64>>,
    site_gap: HashMap<(usize, usize), usize>,
    edge: HashMap<(usize, usize, usize, u64), Option<f64>>,
}

impl Router<'_> {
    fn gap_point(&self, tl: usize, edge: usize, gap: usize, who: Who, half: f64) -> V {
        let t = &self.tris[tl];
        let e = &t.edges[edge];
        let (a, b) = (t.verts[e.a].p, t.verts[e.b].p);
        let n = self.sketch.edges[tl][edge].crossings.len();
        let none = Assume::default();
        let ma = self.sketch.vertex_margin(self.board, t, e.a, who, half, &none).clamp(0.0, e.len / 2.0);
        let mb = self.sketch.vertex_margin(self.board, t, e.b, who, half, &none).clamp(0.0, e.len / 2.0);
        let span = (e.len - ma - mb).max(0.0);
        let s = ma + span * (gap as f64 + 0.5) / (n as f64 + 1.0);
        a + (b - a) * (s / e.len)
    }

    /// The part of `edge` a wire (half width `half`) crosses it in at gap `gap`: beside
    /// the copper at its ends and the wires there with their spacing, as (left, right) seen
    /// moving into triangle `into`.
    #[allow(clippy::too_many_arguments)]
    fn portal(&self, tl: usize, edge: usize, gap: usize, into: usize, who: Who, half: f64) -> (V, V) {
        let t = &self.tris[tl];
        let e = &t.edges[edge];
        let (a, b) = (t.verts[e.a].p, t.verts[e.b].p);
        let none = Assume::default();
        let crossings = &self.sketch.edges[tl][edge].crossings;
        let room = |c: &crate::sketch::Crossing| c.width + self.board.wire_spacing(self.sketch.wires[c.wire].net, 0.0, who.net, 0.0);
        let lo = self.sketch.vertex_margin(self.board, t, e.a, who, half, &none) + crossings[..gap].iter().map(room).sum::<f64>();
        let hi = e.len - self.sketch.vertex_margin(self.board, t, e.b, who, half, &none) - crossings[gap..].iter().map(room).sum::<f64>();
        // no room: the middle (the edge's penalty prices what it takes)
        let (lo, hi) = if lo <= hi { (lo, hi) } else { ((lo + hi) / 2.0, (lo + hi) / 2.0) };
        let at = |s: f64| a + (b - a) * (s.clamp(0.0, e.len) / e.len);
        let c = t.tris[into].verts.into_iter().find(|&x| x != e.a && x != e.b).expect("a triangle has a third vertex");
        if orient(a, b, t.verts[c].p) > 0.0 { (at(lo), at(hi)) } else { (at(hi), at(lo)) }
    }

    fn node_point(&self, n: Node, who: Who, half: f64) -> V {
        match n {
            Node::Gap { layer, edge, gap, .. } => self.gap_point(layer, edge, gap, who, half),
            Node::Site { site, .. } => self.sites.pts[site],
            Node::Branch { layer, wire, step } => self.branch_point(layer, wire, step),
        }
    }

    /// The congestion history `h` as the search prices it (see `Phase::prices_history`).
    fn history(&self, h: f64) -> f64 {
        if self.phase.prices_history() { h } else { 0.0 }
    }

    /// Cost of crossing an edge at a gap: history plus the price of the wires to rip when it
    /// does not fit. None when it never fits or is banned.
    fn edge_penalty(&self, tl: usize, edge: usize, ins: &Insert, cache: &mut SearchCache) -> Option<f64> {
        *cache.edge.entry((tl, edge, ins.gap, ins.half.to_bits())).or_insert_with(|| self.edge_penalty_uncached(tl, edge, ins))
    }

    /// The wire crossing at a gap node: its gap, who and half width (necked at the point).
    fn gap_insert(&self, ctx: &SearchCtx, tl: usize, edge: usize, gap: usize) -> Insert {
        let half = ctx.width_at(self.gap_point(tl, edge, gap, ctx.who, ctx.width / 2.0)) / 2.0;
        Insert { gap, who: ctx.who, half }
    }

    fn edge_penalty_uncached(&self, tl: usize, edge: usize, ins: &Insert) -> Option<f64> {
        let t = &self.tris[tl];
        if self.banned.edges.contains(&(tl, edge)) || !self.sketch.passable(self.board, t, tl, edge, ins.who, ins.half) {
            return None;
        }
        let hist = self.history(self.sketch.edges[tl][edge].history);
        if self.sketch.room(self.board, t, tl, edge, Some(ins), &Assume::default()) >= 0.0 {
            return Some(hist);
        }
        let (_, price) = self.edge_victims(tl, edge, Some(ins), None)?;
        Some(hist + price)
    }

    /// The gap of triangle `site_tri` in which a free site lies on layer `tl`.
    fn site_gap(&self, tl: usize, site: usize, cache: &mut SearchCache) -> usize {
        *cache.site_gap.entry((tl, site)).or_insert_with(|| {
            let t = &self.tris[tl];
            self.sketch.site_gap(t, tl, t.site_tri[site], self.sites.pts[site])
        })
    }

    /// Price of a via of `net` at `site` (0 for its own via): the history of the site, the
    /// wires of conflicting vias and, on every layer where it is not a vertex yet, the wires
    /// around it that would lose their room. None where no via can go (banned, or a wire it
    /// would rip is locked).
    fn via_penalty(&self, site: usize, net: usize, cache: &mut SearchCache) -> Option<f64> {
        if self.banned.sites.contains(&site) {
            return None;
        }
        if self.sketch.site_net[site] == Some(net) {
            return Some(0.0);
        }
        if let Some(&p) = cache.via.get(&site) {
            return p;
        }
        let p = (|| {
            let mut victims = self.site_victims(site, net)?;
            let p = self.sites.pts[site];
            for (tl, t) in self.tris.iter().enumerate() {
                if self.sketch.site_vertex[site][tl] != usize::MAX {
                    continue;
                }
                if !self.sketch.site_usable(t, site, &self.sites.pts) {
                    return None;
                }
                let gap = self.site_gap(tl, site, cache);
                victims.extend(self.sketch.via_victims(self.board, t, tl, t.site_tri[site], p, gap, net));
            }
            victims.sort_unstable();
            victims.dedup();
            Some(self.history(self.site_hist[site]) + self.rip_prices(&victims)?)
        })();
        cache.via.insert(site, p);
        p
    }

    /// Whether the triangle `across` an edge may be entered: free space, or a target pad
    /// through one of its free sides (which ends the path; no path runs through a pad).
    fn enterable(&self, ctx: &SearchCtx, tl: usize, e2: usize, across: Option<usize>) -> bool {
        let t = &self.tris[tl];
        match across.map(|a| t.tris[a].blocked) {
            Some(None) => true,
            Some(Some(Block::Obstacle(_))) => ctx.target_edge.contains_key(&(tl, e2)),
            _ => false,
        }
    }

    /// The moves from gaps of triangle `ti` in region set `regions` to the gaps of its edges
    /// other than `skip` (an edge slot): (node, penalty, how it passes).
    #[allow(clippy::too_many_arguments)]
    fn gap_moves(&self, ctx: &SearchCtx, tl: usize, ti: usize, regions: &[usize], skip: Option<usize>, cache: &mut SearchCache, out: &mut Vec<(Node, f64, Pass)>) {
        let t = &self.tris[tl];
        let loc = self.sketch.local(t, tl, ti);
        let tri = &t.tris[ti];
        for (j, it) in loc.items.iter().enumerate() {
            let BoundaryItem::Gap { k, g } = *it else { continue };
            if Some(k) == skip || !regions.contains(&loc.region[j]) {
                continue;
            }
            let e2 = tri.edges[k];
            let Some(into) = t.across(e2, ti).filter(|_| self.enterable(ctx, tl, e2, t.across(e2, ti))) else { continue };
            let ins = self.gap_insert(ctx, tl, e2, g);
            let Some(pen) = self.edge_penalty(tl, e2, &ins, cache) else { continue };
            let (l, r) = self.portal(tl, e2, g, into, ctx.who, ins.half);
            out.push((Node::Gap { layer: tl, edge: e2, gap: g, into }, pen, Pass::Portal(l, r)));
        }
    }

    /// The moves from a node: (node, penalty, how it passes).
    fn expand(&self, ctx: &SearchCtx, node: Node, here: V, cache: &mut SearchCache, out: &mut Vec<(Node, f64, Pass)>) {
        let pts = &self.sites.pts;
        // a plane fanout ends at the via it arrives at: a new one costs a via (an existing one
        // of its net nothing more), as the board's cost counts it (see `improve`)
        let via_pen = |site: usize, cache: &mut SearchCache| -> Option<f64> {
            let pen = self.via_penalty(site, ctx.net, cache)?;
            Some(if ctx.to_plane {
                let made = if self.sketch.site_wires[site].is_empty() { self.via_cost(ctx.net) } else { 0.0 };
                pen + made + 0.8 * self.sites.blocking[site] as f64
            } else {
                pen
            })
        };
        match node {
            Node::Gap { layer: tl, edge, gap, into } => {
                let t = &self.tris[tl];
                // onwards only (going back into the triangle it came from would be a U-turn)
                for ti in [into] {
                    if t.tris[ti].blocked.is_some() {
                        continue;
                    }
                    let tri = &t.tris[ti];
                    let Some(k_here) = (0..3).find(|&k| tri.edges[k] == edge) else { continue };
                    let loc = self.sketch.local(t, tl, ti);
                    let Some(idx) = loc.items.iter().position(|it| *it == BoundaryItem::Gap { k: k_here, g: gap }) else { continue };
                    let r = loc.region[idx];
                    self.gap_moves(ctx, tl, ti, &[r], Some(k_here), cache, out);
                    // the vias and branch nodes at its corners (also at the ends of the edge
                    // crossed: the wire reaches them in this triangle)
                    for k in 0..3 {
                        let vi = tri.verts[k];
                        let Some(site) = t.verts[vi].site else { continue };
                        if !loc.corner_regions[k].contains(&r) {
                            continue;
                        }
                        let Some(pen) = via_pen(site, cache) else { continue };
                        out.push((Node::Site { site, layer: tl, changed: false }, pen, Pass::Point(t.verts[vi].p)));
                    }
                    // the wires of the target's tree through it, beside this region, where a new
                    // branch node would end the connection
                    for &(w, i) in ctx.branches.get(&(tl, ti)).into_iter().flatten() {
                        if self.chord_regions(tl, ti, w, i).contains(&r) {
                            let p = self.branch_point(tl, w, i);
                            out.push((Node::Branch { layer: tl, wire: w, step: i }, 0.0, Pass::Point(p)));
                        }
                    }
                    // free via sites inside it, in this region
                    if tri.blocked.is_none() && ctx.new_vias {
                        for &s in &t.tri_sites[ti] {
                            if self.sketch.site_vertex[s][tl] != usize::MAX || !self.sketch.site_usable(t, s, pts) || loc.region[self.site_gap(tl, s, cache)] != r {
                                continue;
                            }
                            let Some(pen) = via_pen(s, cache) else { continue };
                            out.push((Node::Site { site: s, layer: tl, changed: false }, pen, Pass::Point(pts[s])));
                        }
                    }
                }
            }
            Node::Site { site, layer: tl, changed: false } => {
                // a branch node is no via: no layer change there; onto a layer where the site
                // is no vertex yet only where the search may place new vias
                if self.sketch.site_node[site].is_some() {
                    return;
                }
                for (tl2, t2) in self.tris.iter().enumerate() {
                    if tl2 != tl && (self.sketch.site_vertex[site][tl2] != usize::MAX || (ctx.new_vias && self.sketch.site_usable(t2, site, pts))) {
                        out.push((Node::Site { site, layer: tl2, changed: true }, self.via_cost(ctx.net), Pass::Point(here)));
                    }
                }
            }
            Node::Branch { layer: tl, wire, step } => {
                let t = &self.tris[tl];
                if let Some(ti) = self.sketch.between(t, tl, wire, step) {
                    let regions = self.chord_regions(tl, ti, wire, step);
                    self.gap_moves(ctx, tl, ti, &regions, None, cache, out);
                }
            }
            Node::Site { site, layer: tl, changed: true } => {
                let t = &self.tris[tl];
                let vi = self.sketch.site_vertex[site][tl];
                if vi == usize::MAX {
                    // a free site: into the region it lies in
                    let ti = t.site_tri[site];
                    let r = self.sketch.local(t, tl, ti).region[self.site_gap(tl, site, cache)];
                    self.gap_moves(ctx, tl, ti, &[r], None, cache, out);
                    return;
                }
                let mut seen: HashSet<usize> = HashSet::default();
                for &ei in &t.vert_edges[vi] {
                    for ti in t.edges[ei].faces.into_iter().flatten() {
                        if !seen.insert(ti) || !t.is_free(ti) {
                            continue;
                        }
                        // across any side of the triangle from the regions at the vertex (a side
                        // at the vertex too: the wire leaves it in this triangle)
                        let k_here = (0..3).find(|&k| t.tris[ti].verts[k] == vi).unwrap();
                        let loc = self.sketch.local(t, tl, ti);
                        self.gap_moves(ctx, tl, ti, &loc.corner_regions[k_here], None, cache, out);
                    }
                }
            }
        }
    }

    /// The direction a wire leaves pad `pi` in through its boundary edge `e` (see
    /// `Pad::exit_dir`).
    fn exit_dir(&self, tl: usize, e: usize, pi: usize) -> V {
        let t = &self.tris[tl];
        let (a, b) = (t.verts[t.edges[e].a].p, t.verts[t.edges[e].b].p);
        self.board.pads[pi].exit_dir(t.layer, a.lerp(b, 0.5)).unwrap_or_default()
    }

    /// The directions the wires already at pad `pi` leave it in.
    fn pad_exits(&self, pi: usize) -> Vec<V> {
        let Some(net) = self.board.pads[pi].net else { return Vec::new() };
        let mut out = Vec::new();
        for w in self.sketch.wires.iter().filter(|w| w.alive && w.net == net) {
            let n = w.steps.len();
            for (end, next) in [(0, 1), (n - 1, n.wrapping_sub(2))] {
                if let (Step::PadStart(p) | Step::PadEnd(p), Some(&Step::Cross { layer, edge })) = (w.steps[end], w.steps.get(next)) {
                    if p == pi {
                        out.push(self.exit_dir(layer, edge, pi));
                    }
                }
            }
        }
        out
    }

    /// Whether a wire may leave pad `pi` through its boundary edge `e`: not side by side with
    /// the wires already there (`board::side_by_side`); else the connection starts or ends on
    /// the copper already there.
    fn exit_free(&self, taken: &[V], tl: usize, e: usize, pi: usize) -> bool {
        let d = self.exit_dir(tl, e, pi);
        !taken.iter().any(|&x| crate::board::side_by_side(x, d))
    }

    /// Whether a wire of `net` may branch off its tree at p: away from the net's pads
    /// (outside their neck zones), so that no pad has two wires leaving it side by side.
    pub(super) fn junction_ok(&self, net: usize, p: V) -> bool {
        !self.board.nets[net].pads.iter().any(|&q| self.board.pads[q].necked_at(p, 0.0))
    }

    /// Route one connection of `net` from pad `src` to `target`; `new_vias`: whether it may
    /// ask for new vias and branch nodes. Returns the found path without inserting it.
    pub(super) fn search(&mut self, net: usize, src: usize, target: Target, new_vias: bool) -> Option<Found> {
        let to_plane = target == Target::Plane;
        let sources = [src];
        let targets: Vec<usize> = match target {
            Target::Pad(p) => vec![p],
            Target::Plane => Vec::new(),
        };
        let width = self.board.width_of(net);
        let target_anchors: Vec<V> = targets.iter().map(|&p| self.board.pads[p].anchor).collect();
        let mut target_edge: HashMap<(usize, usize), usize> = HashMap::default();
        for &pi in &targets {
            let taken = self.pad_exits(pi);
            for (tl, es) in &self.pad_edges[pi] {
                for &e in es.iter().filter(|&&e| self.exit_free(&taken, *tl, e, pi)) {
                    target_edge.insert((*tl, e), pi);
                }
            }
        }
        // the wire necks down near end pads narrower than its class width
        let who = self.board.who(net, [src, targets.first().copied().unwrap_or(crate::board::NO_PAD)]);
        let ctx = SearchCtx {
            net,
            who,
            width,
            to_plane,
            new_vias,
            target_edge,
            necks: sources.iter().chain(targets.iter()).map(|&p| &self.board.pads[p]).filter(|pd| pd.neck < width).collect(),
            branches: HashMap::default(),
        };
        // the net's tree so far: the wires connected to a target pad but not to the source
        // may end the connection, those connected to the source but not to a target may start
        // it, at their vertices (vias, branch nodes) or at a new branch node beside them. A
        // plane fanout may end on any wire of its net (each reaches the plane) not connected to
        // its source
        let (mut src_wires, mut tgt_wires) = (Vec::new(), Vec::new());
        let (comp, wires) = self.net_components(net);
        let pads = &self.board.nets[net].pads;
        let comp_of = |ps: &[usize]| ps.iter().filter_map(|&s| pads.iter().position(|&q| q == s)).map(|i| comp[i]).collect::<HashSet<_>>();
        let (src_comp, tgt_comp) = (comp_of(&sources), comp_of(&targets));
        for (w, c) in wires {
            if (to_plane || tgt_comp.contains(&c)) && !src_comp.contains(&c) {
                tgt_wires.push(w);
            } else if src_comp.contains(&c) && !tgt_comp.contains(&c) {
                src_wires.push(w);
            }
        }
        let (src_vertices, tgt_vertices) = (self.tree_vertices(net, &src_wires), self.tree_vertices(net, &tgt_wires));
        let (src_branches, tgt_branches) = if new_vias { (self.branch_chords(net, &src_wires), self.branch_chords(net, &tgt_wires)) } else { Default::default() };
        let goal_points: Vec<V> = tgt_vertices.iter().map(|&(s, _)| self.sites.pts[s]).chain(tgt_branches.iter().map(|&(l, w, i, _)| self.branch_point(l, w, i))).collect();
        // the least (priced) length still to go from where a move passes
        let cheapest = (0..self.tris.len()).map(|tl| self.layer_cost(net, tl)).fold(f64::INFINITY, f64::min);
        let heuristic = |pass: Pass| -> f64 {
            if to_plane {
                return 0.0;
            }
            let to = |c: &V| match pass {
                Pass::Portal(l, r) => point_seg_dist(*c, l, r),
                Pass::Point(p) => c.dist(p),
            };
            cheapest * target_anchors.iter().chain(goal_points.iter()).map(to).fold(f64::INFINITY, f64::min)
        };
        let mut branches: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::default();
        for &(l, w, i, ti) in &tgt_branches {
            branches.entry((l, ti)).or_default().push((w, i));
        }
        let ctx = SearchCtx { branches, ..ctx };
        let cost = |tl: usize| self.layer_cost(net, tl);

        // the cheapest way to every node found: (cost, the expanded node it comes from, an
        // index into `settled`, NONE for a start; its state). The cost of a way is its
        // penalties plus the least length of its rubber band (the wire pulled tight through
        // the portals crossed so far): a detour costs the length it adds
        const NONE: u32 = u32::MAX;
        let mut best: HashMap<Node, (f64, u32, u32)> = HashMap::default();
        // the states: the band and the penalties so far
        let mut states: Vec<(Band, f64)> = Vec::new();
        let mut portals = Portals::default();
        // the expanded nodes, each with the index of the one it came from and what its path
        // passes
        let mut settled: Vec<(Node, u32, PathSet)> = Vec::new();
        let mut heap: Heap = BinaryHeap::new();
        let mut start_of: HashMap<Node, Step> = HashMap::default();
        let mut cache = SearchCache::default();
        let mut start = |node: Node, band: Band, pen: f64, pass: Pass, from: Step, heap: &mut Heap, portals: &Portals| {
            let cost = pen + band.least(portals);
            if best.get(&node).is_none_or(|b| cost < b.0) {
                best.insert(node, (cost, NONE, states.len() as u32));
                heap.push(Reverse((OrderedFloat(cost + heuristic(pass)), OrderedFloat(cost), node, states.len() as u32)));
                states.push((band, pen));
                start_of.insert(node, from);
            }
        };

        for &pi in &sources {
            let c = self.board.pads[pi].anchor;
            let taken = self.pad_exits(pi);
            for (tl, es) in &self.pad_edges[pi] {
                for &e in es.iter().filter(|&&e| self.exit_free(&taken, *tl, e, pi)) {
                    let n = self.sketch.edges[*tl][e].crossings.len();
                    let t = &self.tris[*tl];
                    let Some(into) = t.edges[e].faces.into_iter().flatten().find(|&f| t.is_free(f)) else { continue };
                    for g in 0..=n {
                        let node = Node::Gap { layer: *tl, edge: e, gap: g, into };
                        let ins = self.gap_insert(&ctx, *tl, e, g);
                        // the pad's side must hold the wire, as every edge it crosses
                        let Some(pen) = self.edge_penalty(*tl, e, &ins, &mut cache) else { continue };
                        let (l, r) = self.portal(*tl, e, g, into, who, ins.half);
                        let band = Band::at(c, 0.0, cost(*tl)).through(&mut portals, l, r);
                        start(node, band, pen, Pass::Portal(l, r), Step::PadStart(pi), &mut heap, &portals);
                    }
                }
            }
        }
        // at a vertex of the source's tree, or at a new branch node on one of its wires (the
        // node's site comes when it is placed)
        for &(site, layer) in &src_vertices {
            let p = self.sites.pts[site];
            start(Node::Site { site, layer, changed: true }, Band::at(p, 0.0, cost(layer)), 0.0, Pass::Point(p), Step::Node { site, layer }, &mut heap, &portals);
        }
        for &(layer, wire, step, _) in &src_branches {
            let p = self.branch_point(layer, wire, step);
            start(Node::Branch { layer, wire, step }, Band::at(p, 0.0, cost(layer)), 0.0, Pass::Point(p), Step::Node { site: usize::MAX, layer }, &mut heap, &portals);
        }

        enum Goal {
            Pad(usize),
            Plane,
            /// a vertex of the target's tree, or a new branch node on a wire of it
            Vertex,
        }
        let mut expansions = 0usize;
        let mut goal: Option<(Node, Goal)> = None;
        let mut succ: Vec<(Node, f64, Pass)> = Vec::new();
        // the triangle a gap node came from, the via site of a site node
        let item_of = |n: Node| match n {
            Node::Gap { layer, edge, into, .. } => self.tris[layer].across(edge, into).map(|f| PathItem::Tri(layer, f)),
            Node::Site { site, .. } => Some(PathItem::Site(site)),
            Node::Branch { .. } => None,
        };
        // a node is expanded again when a cheaper way to it turns up later (its cost depends on
        // the way: the band pulled through it), as in triangulation A*
        while let Some(Reverse((_, _, node, state))) = heap.pop() {
            if best[&node].2 != state {
                continue;
            }
            let here_idx = settled.len() as u32;
            let up = best[&node].1;
            let passed = if up == NONE { PathSet::default() } else { settled[up as usize].2 };
            settled.push((node, up, item_of(node).map_or(passed, |it| passed.with(it))));
            expansions += 1;
            if expansions > self.params.max_expansions {
                break;
            }
            let here = self.node_point(node, who, width / 2.0);
            let (band, pen0) = states[best[&node].2 as usize];
            match node {
                Node::Gap { layer, edge, .. } => {
                    if let Some(&pi) = ctx.target_edge.get(&(layer, edge)) {
                        goal = Some((node, Goal::Pad(pi)));
                        break;
                    }
                }
                Node::Site { site, layer, changed: false } if tgt_vertices.contains(&(site, layer)) => {
                    goal = Some((node, Goal::Vertex));
                    break;
                }
                Node::Branch { .. } if settled[here_idx as usize].1 != NONE => {
                    goal = Some((node, Goal::Vertex));
                    break;
                }
                // a plane fanout ends at any via it arrives at
                Node::Site { changed: false, .. } if to_plane => {
                    goal = Some((node, Goal::Plane));
                    break;
                }
                Node::Site { .. } | Node::Branch { .. } => {}
            }
            self.expand(&ctx, node, here, &mut cache, &mut succ);
            // the path stays simple: it passes through every triangle and uses every via site
            // only once (passing a triangle twice, it would cross itself or wind around a vertex);
            // the path is walked only where its filter may hold the item
            let passed = settled[here_idx as usize].2;
            let on_path = |it: PathItem| {
                if !passed.may_contain(it) {
                    return false;
                }
                let mut k = here_idx;
                while k != NONE {
                    let (n, up, _) = settled[k as usize];
                    if item_of(n) == Some(it) {
                        return true;
                    }
                    k = up;
                }
                false
            };
            for (next, pen, pass) in succ.drain(..) {
                let again = match (node, next) {
                    (_, Node::Gap { .. }) => item_of(next).is_some_and(on_path),
                    (Node::Site { site: s0, .. }, Node::Site { site, .. }) => site != s0 && on_path(PathItem::Site(site)),
                    (Node::Gap { layer, into, .. }, Node::Site { site, .. }) => on_path(PathItem::Site(site)) || on_path(PathItem::Tri(layer, into)),
                    (Node::Gap { layer, into, .. }, Node::Branch { .. }) => on_path(PathItem::Tri(layer, into)),
                    (_, Node::Site { site, .. }) => on_path(PathItem::Site(site)),
                    (_, Node::Branch { .. }) => false,
                };
                // from one end of an edge across it to its other end: on which side of the edge
                // the wire runs at each end is lost (the steps cannot hold it)
                let across_to_end = match (node, next, settled[here_idx as usize].1) {
                    (Node::Gap { layer, edge, .. }, Node::Site { site, .. }, up) if up != NONE => match settled[up as usize].0 {
                        Node::Site { site: s0, layer: l0, .. } if l0 == layer => {
                            let (e, sv) = (&self.tris[layer].edges[edge], &self.sketch.site_vertex);
                            let ends = [e.a, e.b];
                            ends.contains(&sv[s0][layer]) && ends.contains(&sv[site][layer])
                        }
                        _ => false,
                    },
                    _ => false,
                };
                if again || across_to_end {
                    continue;
                }
                let nb = match pass {
                    Pass::Portal(l, r) => band.through(&mut portals, l, r),
                    Pass::Point(p) => Band::at(p, band.to(&portals, p), cost(next.layer())),
                };
                let np = pen0 + pen;
                // into a target pad, the wire is finished: its whole length, to the pad's anchor
                let (nc, h) = match next {
                    Node::Gap { layer, edge, .. } if ctx.target_edge.contains_key(&(layer, edge)) => (np + nb.to(&portals, self.board.pads[ctx.target_edge[&(layer, edge)]].anchor), 0.0),
                    _ => (np + nb.least(&portals), heuristic(pass)),
                };
                if best.get(&next).is_none_or(|b| nc < b.0 - 1e-12) {
                    best.insert(next, (nc, here_idx, states.len() as u32));
                    heap.push(Reverse((OrderedFloat(nc + h), OrderedFloat(nc), next, states.len() as u32)));
                    states.push((nb, np));
                }
            }
        }

        let (goal_node, goal_kind) = goal?;
        // the wire's length: its band, ended at the target pad's anchor or the vertex it ends at
        let (band, _) = states[best[&goal_node].2 as usize];
        let geo_len = match goal_kind {
            Goal::Pad(pi) => band.to(&portals, self.board.pads[pi].anchor),
            Goal::Plane | Goal::Vertex => band.to(&portals, self.node_point(goal_node, who, width / 2.0)),
        };
        // the goal is the node expanded last
        let mut chain: Vec<Node> = Vec::new();
        let mut k = settled.len() as u32 - 1;
        while k != NONE {
            chain.push(settled[k as usize].0);
            k = settled[k as usize].1;
        }
        chain.reverse();
        let first = start_of[&chain[0]];
        let mut steps = vec![first];
        let mut gaps = Vec::new();
        let mut nodes = Vec::new();
        if let Node::Branch { layer, wire, step } = chain[0] {
            nodes.push((layer, wire, step));
        }
        let last = chain.len() - 1;
        for (i, n) in chain.iter().enumerate() {
            let pt = self.node_point(*n, who, width / 2.0);
            match *n {
                Node::Gap { layer, edge, gap, .. } => {
                    steps.push(Step::Cross { layer, edge });
                    gaps.push((layer, edge, gap, ctx.width_at(pt)));
                }
                Node::Site { changed: true, .. } => {}
                Node::Branch { layer, wire, step } => {
                    if i == last {
                        steps.push(Step::Node { site: usize::MAX, layer });
                        nodes.push((layer, wire, step));
                    }
                }
                Node::Site { site, layer, changed: false } if i == last && matches!(goal_kind, Goal::Vertex) => {
                    steps.push(Step::Node { site, layer });
                }
                Node::Site { site, layer, changed: false } => {
                    let to = match chain.get(i + 1) {
                        Some(Node::Site { layer: l2, changed: true, .. }) => *l2,
                        _ => layer,
                    };
                    steps.push(Step::Via { site, from: layer, to });
                }
            }
        }
        if let Goal::Pad(pi) = goal_kind {
            steps.push(Step::PadEnd(pi));
        }
        Some(Found { steps, gaps, who, geo_len, nodes })
    }

    /// The vertices of a net's tree on the given wires, per layer: its vias (on every layer)
    /// and branch nodes (on theirs), away from the net's pads.
    fn tree_vertices(&self, net: usize, wires: &[usize]) -> HashSet<(usize, usize)> {
        let mut out = HashSet::default();
        for &w in wires {
            for st in &self.sketch.wires[w].steps {
                match *st {
                    Step::Via { site, .. } => out.extend((0..self.tris.len()).filter(|&l| self.sketch.site_vertex[site][l] != usize::MAX).map(|l| (site, l))),
                    Step::Node { site, layer } => {
                        out.insert((site, layer));
                    }
                    _ => {}
                }
            }
        }
        out.retain(|&(s, _)| self.junction_ok(net, self.sites.pts[s]));
        out
    }

    /// Where a new branch node could split one of the given wires: every piece of them inside
    /// a triangle, away from the net's pads: (layer, wire, step before, triangle).
    fn branch_chords(&self, net: usize, wires: &[usize]) -> Vec<(usize, usize, usize, usize)> {
        let mut out = Vec::new();
        for &w in wires {
            let steps = &self.sketch.wires[w].steps;
            for i in 0..steps.len().saturating_sub(1) {
                // a chord between two crossings: one from a vertex to the new node would run
                // along their edge
                let (Step::Cross { layer, .. }, Step::Cross { .. }) = (steps[i], steps[i + 1]) else { continue };
                let Some(ti) = self.sketch.between(&self.tris[layer], layer, w, i) else { continue };
                if self.junction_ok(net, self.branch_point(layer, w, i)) {
                    out.push((layer, w, i, ti));
                }
            }
        }
        out
    }

    /// Where wire `w` is (estimated) at its step `i` on `layer`: a crossing spread evenly along
    /// its edge with the others there, a vertex at its point.
    fn step_point(&self, layer: usize, w: usize, i: usize) -> V {
        let t = &self.tris[layer];
        match self.sketch.wires[w].steps[i] {
            Step::Cross { edge, .. } => {
                let cs = &self.sketch.edges[layer][edge].crossings;
                let k = cs.iter().position(|c| c.wire == w && c.step == i).unwrap_or(0);
                let e = &t.edges[edge];
                t.verts[e.a].p.lerp(t.verts[e.b].p, (k + 1) as f64 / (cs.len() + 1) as f64)
            }
            Step::Via { site, .. } | Step::Node { site, .. } => self.sites.pts[site],
            Step::PadStart(p) | Step::PadEnd(p) => self.board.pads[p].center,
        }
    }

    /// Where a new branch node on wire `w` between its steps `i` and `i + 1` goes: the middle
    /// of that piece of it (the embedding moves it to the Steiner point later).
    pub(super) fn branch_point(&self, layer: usize, w: usize, i: usize) -> V {
        self.step_point(layer, w, i).lerp(self.step_point(layer, w, i + 1), 0.5)
    }

    /// The regions of triangle `ti` beside wire `w` between its steps `i` and `i + 1`: those of
    /// the gaps next to its crossings there.
    fn chord_regions(&self, tl: usize, ti: usize, w: usize, i: usize) -> Vec<usize> {
        let t = &self.tris[tl];
        let loc = self.sketch.local(t, tl, ti);
        let tri = &t.tris[ti];
        let n = loc.items.len();
        let mut out = Vec::new();
        for (idx, it) in loc.items.iter().enumerate() {
            if let BoundaryItem::Cross { k, i: ci } = *it {
                let c = self.sketch.edges[tl][tri.edges[k]].crossings[ci];
                if c.wire == w && (c.step == i || c.step == i + 1) {
                    out.push(loc.region[(idx + n - 1) % n]);
                    out.push(loc.region[(idx + 1) % n]);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// The connected parts of a net as its wires join them: a union-find over its pads and the
    /// vias and branch nodes its wires end at or pass. Returns the part of every pad of the net
    /// (by index into net.pads) and every wire of the net with its part.
    fn net_components(&self, net: usize) -> (Vec<usize>, Vec<(usize, usize)>) {
        let pads = &self.board.nets[net].pads;
        let mut parent: Vec<usize> = (0..pads.len()).collect();
        let mut site_item: HashMap<usize, usize> = HashMap::default();
        fn find(parent: &mut [usize], x: usize) -> usize {
            let mut r = x;
            while parent[r] != r {
                r = parent[r];
            }
            let mut c = x;
            while parent[c] != r {
                let n = parent[c];
                parent[c] = r;
                c = n;
            }
            r
        }
        // pads joined in copper (by the fixed wiring)
        for (i, &p) in pads.iter().enumerate() {
            if let Some(j) = pads.iter().position(|&q| q == self.board.pads[p].joined) {
                let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                parent[a] = b;
            }
        }
        let mut wires: Vec<(usize, usize)> = Vec::new();
        for (wi, w) in self.sketch.wires.iter().enumerate().filter(|(_, w)| w.alive && w.net == net) {
            let items: Vec<usize> = w
                .steps
                .iter()
                .filter_map(|st| match *st {
                    Step::PadStart(p) | Step::PadEnd(p) => pads.iter().position(|&q| q == p),
                    Step::Via { site, .. } | Step::Node { site, .. } => Some(*site_item.entry(site).or_insert_with(|| {
                        parent.push(parent.len());
                        parent.len() - 1
                    })),
                    Step::Cross { .. } => None,
                })
                .collect();
            let Some(&first) = items.first() else { continue };
            for &x in &items[1..] {
                let (a, b) = (find(&mut parent, first), find(&mut parent, x));
                parent[a] = b;
            }
            wires.push((wi, first));
        }
        let comp: Vec<usize> = (0..pads.len()).map(|i| find(&mut parent, i)).collect();
        let wires = wires.into_iter().map(|(w, x)| (w, find(&mut parent, x))).collect();
        (comp, wires)
    }
}
