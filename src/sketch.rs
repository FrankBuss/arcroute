//! The rubber-band sketch: routed wires as ordered crossings of triangulation edges.
//!
//! Every wire is a sequence of steps. Within a layer, consecutive steps cross edges of the
//! same triangle (or end at a via that is one of its corners). The crossings on an edge are
//! kept in order from vertex `a` to vertex `b`, which makes the sketch a planar subdivision:
//! inside a triangle the wire pieces are non-crossing chords between its boundary items, and
//! they cut the triangle into regions. A new wire moving through a triangle stays inside one
//! region.
//!
//! The triangulation changes when vias are placed or removed. Such an edit replaces the
//! triangles of a polygon by a new triangulation of it, and the wires are carried across
//! topologically: a wire passing through the polygon crosses a new diagonal exactly when its
//! entry and exit lie on different sides of the diagonal on the polygon's boundary.

use crate::board::{Board, Who, NO_PAD};
use crate::geom::{orient, point_seg_dist, segs_intersect, V};
use crate::space::{point_tree, Lump, PointTree, Space, WireKind};
use crate::tri::{covering, LayerTri};
use rstar::AABB;
use rustc_hash::{FxHashMap, FxHashSet};
use crate::cache::Cache;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

/// The revisions handed out so far, to all sketches.
static REVISIONS: AtomicU64 = AtomicU64::new(0);

/// A revision no other sketch state has had.
fn fresh_revision() -> u64 {
    REVISIONS.fetch_add(1, Ordering::Relaxed) + 1
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Step {
    /// start at a pad (index into board.pads)
    PadStart(usize),
    /// cross edge `edge` of layer `layer`
    Cross { layer: usize, edge: usize },
    /// change layer at a via site
    Via { site: usize, from: usize, to: usize },
    /// end at a pad
    PadEnd(usize),
    /// a vertex of the net's tree on one layer that is not a pad: a branch node, or a via of
    /// the net the wire does not change layer at; a wire starts, ends or passes there
    Node { site: usize, layer: usize },
}

#[derive(Debug, Clone)]
pub struct Wire {
    pub net: usize,
    pub width: f64,
    pub steps: Vec<Step>,
    pub alive: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Crossing {
    pub wire: usize,
    pub step: usize,
    /// width of the wire at this crossing (necked down near narrow pads)
    pub width: f64,
}

#[derive(Debug, Clone, Default)]
pub struct EdgeState {
    /// crossings ordered from vertex a to vertex b
    pub crossings: Vec<Crossing>,
    /// negotiated-congestion history cost
    pub history: f64,
}

/// A wire to be inserted at gap `gap` of an edge: what it is to copper and its half width.
#[derive(Debug, Clone, Copy)]
pub struct Insert {
    pub gap: usize,
    pub who: Who,
    pub half: f64,
}

/// What to assume about an edge's surroundings: wires gone (ripped up), via sites freed, or
/// no vias at all.
#[derive(Debug, Clone, Copy, Default)]
pub struct Assume<'a> {
    pub gone: &'a [usize],
    pub freed: &'a [usize],
    pub no_vias: bool,
}


/// Where a wire piece inside a triangle attaches: a boundary crossing or a vertex (via), and
/// the gaps between them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoundaryItem {
    /// gap number g on triangle edge slot k (0..3), g in 0..=crossings
    Gap { k: usize, g: usize },
    /// crossing number i on triangle edge slot k
    Cross { k: usize, i: usize },
    /// triangle corner k (between edge slot k-1 and k)
    Corner { k: usize },
}

/// The wires inside one triangle: its boundary items in counter-clockwise order, the chords
/// the wires draw between them (pairs of item indices, smaller first), the region of every
/// item and the regions every corner touches (wires ending at a via split the corner).
#[derive(Debug, Clone)]
pub struct Local {
    pub items: Vec<BoundaryItem>,
    pub chords: Vec<(usize, usize)>,
    pub region: Vec<usize>,
    pub corner_regions: [Vec<usize>; 3],
}

/// An item of a polygon's boundary cycle that a new vertex is placed right after.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Anchor {
    Corner(usize),
    Cross(usize, usize),
}

/// A wire's way through a polygon being re-triangulated: the steps where it enters and
/// leaves (crossings of the polygon's boundary or a via at a corner) and their positions on
/// the boundary cycle.
struct Passage {
    wire: usize,
    enter: usize,
    leave: usize,
    pos_in: f64,
    pos_out: f64,
    width: f64,
    /// it runs from a vertex (a via or branch node) to a vertex
    vertices: bool,
}

/// A site closer than this to an edge of its triangle is not used (the split would be
/// degenerate).
pub const SITE_EDGE_GAP: f64 = 1e-4;

/// Per layer, per triangle: its local structure with the versions of its edges it was built
/// from.
type LocalCache = Vec<Vec<Option<([u32; 3], Arc<Local>)>>>;

/// A passage crossing a new diagonal (a, b) of a retriangulated polygon: the offset of its end
/// on the boundary arc from a to b, the offset of its other end, its wire, step key and width.
type EdgePassage = (f64, f64, usize, usize, f64);

#[derive(Clone)]
pub struct Sketch {
    pub wires: Vec<Wire>,
    /// per layer, per edge
    pub edges: Vec<Vec<EdgeState>>,
    /// via site -> net of the via or branch node placed (or reserved) there
    pub site_net: Vec<Option<usize>>,
    /// via site -> the half width of the wires of the branch node placed there (a node is a
    /// vertex of one layer, no via)
    pub site_node: Vec<Option<f64>>,
    /// per via site: the live wires that use it
    pub site_wires: Vec<Vec<usize>>,
    /// radius of every via (the largest via of the design)
    pub via_radius: f64,
    /// site -> vertex per layer (usize::MAX while it is not a vertex there)
    pub site_vertex: Vec<Vec<usize>>,
    /// per layer, per edge: bumped on every change of its crossings
    edge_version: Vec<Vec<u32>>,
    /// per layer, per triangle: the wires inside it, with the edge versions it was built from
    cache: Cache<LocalCache>,
    /// edges made by edits of the triangulation since the last `take_touched`
    touched: Vec<(usize, usize)>,
    /// the fixed copper around the edges
    space: Arc<Space>,
    /// every via site
    site_tree: PointTree,
    /// rooms computed: (layer, edge, gap, inserted wire as the copper near the edge sees it,
    /// half) -> (edge version, the last change of a site near the edge, room)
    rooms: Cache<FxHashMap<RoomKey, (u32, u64, f64)>>,
    /// per site: when its via or branch node last came, went or changed (a count of changes)
    site_changed: Vec<u64>,
    changes: u64,
    /// whether a wire passes an edge past the fixed copper alone: (layer, edge, wire as the
    /// copper near the edge sees it, half)
    passes: Cache<FxHashMap<(usize, usize, Who, u64), bool>>,
    /// this state's revision: a fresh one on every change of the wires, vias, branch nodes or
    /// sites, so two states with one revision are the same (a clone keeps it)
    revision: u64,
}

type RoomKey = (usize, usize, usize, Option<Who>, u64);

impl Sketch {
    pub fn new(b: &Board, tris: &[LayerTri], site_pts: &[V], via_radius: f64) -> Sketch {
        let n_sites = site_pts.len();
        Sketch {
            wires: Vec::new(),
            edges: tris.iter().map(|t| vec![EdgeState::default(); t.edges.len()]).collect(),
            site_net: vec![None; n_sites],
            site_node: vec![None; n_sites],
            site_wires: vec![Vec::new(); n_sites],
            via_radius,
            site_vertex: vec![vec![usize::MAX; tris.len()]; n_sites],
            edge_version: tris.iter().map(|t| vec![0u32; t.edges.len()]).collect(),
            cache: Cache::new(tris.iter().map(|t| vec![None; t.tris.len()]).collect()),
            touched: Vec::new(),
            space: Arc::new(Space::new(b, tris, via_radius)),
            site_tree: point_tree(site_pts.iter().copied().zip(0..)),
            rooms: Cache::new(FxHashMap::default()),
            site_changed: vec![0; site_pts.len()],
            changes: 0,
            passes: Cache::new(FxHashMap::default()),
            revision: fresh_revision(),
        }
    }

    /// The revision of this state (see `revision`).
    pub fn revision(&self) -> u64 {
        self.revision
    }

    /// The copper vertices of a layer within a box: samples of the obstacles and the outline,
    /// and the vertices of the vias and branch nodes placed.
    pub fn copper_in(&self, layer: usize, lo: V, hi: V) -> Vec<usize> {
        let sites = self.site_tree.locate_in_envelope(AABB::from_corners([lo.x, lo.y], [hi.x, hi.y])).filter_map(|g| {
            let v = self.site_vertex[g.data][layer];
            (v != usize::MAX && self.site_net[g.data].is_some()).then_some(v)
        });
        self.space.samples_in(layer, lo, hi).chain(sites).collect()
    }

    /// Give a via site to a net (or free it, which also ends a branch node there).
    pub fn set_site_net(&mut self, site: usize, net: Option<usize>) {
        if self.site_net[site] == net {
            return;
        }
        self.site_net[site] = net;
        if net.is_none() {
            self.site_node[site] = None;
        }
        self.site_change(site);
    }

    /// The edges made by triangulation edits since the last call.
    pub fn take_touched(&mut self) -> Vec<(usize, usize)> {
        std::mem::take(&mut self.touched)
    }

    /// Grow the per-edge and per-triangle state to a triangulation that gained elements.
    fn sync(&mut self, t: &LayerTri, layer: usize) {
        self.edges[layer].resize(t.edges.len(), EdgeState::default());
        self.edge_version[layer].resize(t.edges.len(), 0);
        self.cache.get_mut()[layer].resize(t.tris.len(), None);
    }

    /// Centre-line distance a wire of `net`, `half` its width wide on either side, keeps from
    /// vertex `vi`: from a sample of an obstacle's or the outline's copper the clearance, a
    /// little more so that the disks of neighbouring samples cover the outline between them;
    /// from a via its radius and the clearance, from a branch node the spacing of two wires;
    /// nothing from copper the wire may touch (`Board::touches`) or from a vertex without
    /// copper.
    pub fn vertex_margin(&self, b: &Board, t: &LayerTri, vi: usize, who: Who, half: f64, assume: &Assume) -> f64 {
        let net = who.net;
        let vert = &t.verts[vi];
        if let Some(site) = vert.site {
            if assume.no_vias || assume.freed.contains(&site) || self.site_net[site].is_none() {
                return 0.0;
            }
            return match (self.site_node[site], self.site_net[site]) {
                (_, Some(n)) if n == net => 0.0,
                (Some(h), Some(n)) => b.wire_spacing(net, half, n, h),
                _ => b.wire_via_margin(net, half, self.site_net[site], self.via_radius).unwrap_or(0.0),
            };
        }
        match vert.owner {
            None => covering(b.wire_edge_margin(net, half)),
            Some(oi) => b.wire_margin(who, half, oi).map_or(0.0, covering),
        }
    }

    /// What wire `wi` is to copper: its net and the pads it ends at.
    pub fn who(&self, b: &Board, wi: usize) -> Who {
        let w = &self.wires[wi];
        let start = match w.steps.first() {
            Some(Step::PadStart(p)) => *p,
            _ => NO_PAD,
        };
        let end = match w.steps.last() {
            Some(Step::PadEnd(p)) => *p,
            _ => NO_PAD,
        };
        b.who(w.net, [start, end])
    }

    /// Whether a wire may touch the copper at vertex v: a via or branch node of its net, or an
    /// obstacle it touches (`Board::touches`).
    fn touches(&self, b: &Board, t: &LayerTri, v: usize, who: Who) -> bool {
        match (t.verts[v].site, t.verts[v].owner) {
            (Some(site), _) => self.site_net[site] == Some(who.net),
            (None, Some(oi)) => b.touches(oi, who),
            (None, None) => false,
        }
    }

    /// Whether two wires both meet the copper at vertex v (both may touch it): around it they
    /// keep no spacing from each other.
    pub fn meet_at(&self, b: &Board, t: &LayerTri, v: usize, wa: Who, wb: Who) -> bool {
        wa.net == wb.net && self.touches(b, t, v, wa) && self.touches(b, t, v, wb)
    }

    /// Free length of an edge (a cut between two obstacles): its length minus what the wires
    /// crossing it need, in their order, with `ins` inserted. Negative when over full.
    ///
    /// Copper near the edge whose clearance zone overlaps the zone of one of its ends (directly
    /// or through other such copper) is glued to that end: no wire can pass between them, so
    /// the wires keep its distance too, on that end's side (see `space`; the vias placed are
    /// added here). The wires nest around both ends: the
    /// k-th wire from an end keeps from every copper of that end its own margin or the
    /// distance of the wire inside it plus their spacing, whichever is more (the stack the
    /// embedding uses). The room is the least, over the wires, of the edge's length minus how
    /// far the copper of both ends reaches along it at that wire's distances.
    pub fn room(&self, b: &Board, t: &LayerTri, layer: usize, edge: usize, ins: Option<&Insert>, assume: &Assume) -> f64 {
        if !assume.gone.is_empty() || !assume.freed.is_empty() || assume.no_vias {
            return self.room_uncached(b, t, layer, edge, ins, assume);
        }
        // the room is as before while the edge's wires and the vias and branch nodes as far
        // around it as `room_uncached` looks are
        let depth = (self.edges[layer][edge].crossings.len() + usize::from(ins.is_some())).saturating_sub(1);
        let near = self.near_edge(t, edge, self.space.reach(depth));
        let key = ins.map_or((layer, edge, usize::MAX, None, 0), |n| (layer, edge, n.gap, Some(Self::who_in(b, n.who, &near)), n.half.to_bits()));
        let version = self.edge_version[layer][edge];
        let changed = self.site_tree.locate_in_envelope(near).map(|g| self.site_changed[g.data]).max().unwrap_or(0);
        if let Some(&(v, c, r)) = self.rooms.lock().get(&key) {
            if v == version && c == changed {
                return r;
            }
        }
        let r = self.room_uncached(b, t, layer, edge, ins, assume);
        self.rooms.lock().insert(key, (version, changed, r));
        r
    }

    /// A wire as the copper within a box sees it (`Board::who_within`).
    fn who_in(b: &Board, who: Who, bx: &AABB<[f64; 2]>) -> Who {
        let (lo, hi) = (bx.lower(), bx.upper());
        b.who_within(who, V { x: lo[0], y: lo[1] }, V { x: hi[0], y: hi[1] })
    }

    /// The box around edge `edge` as far as `r`.
    fn near_edge(&self, t: &LayerTri, edge: usize, r: f64) -> AABB<[f64; 2]> {
        let (pa, pb) = (t.verts[t.edges[edge].a].p, t.verts[t.edges[edge].b].p);
        AABB::from_corners([pa.x.min(pb.x) - r, pa.y.min(pb.y) - r], [pa.x.max(pb.x) + r, pa.y.max(pb.y) + r])
    }

    /// A site's via or branch node came, went or changed.
    fn site_change(&mut self, site: usize) {
        self.revision = fresh_revision();
        self.changes += 1;
        self.site_changed[site] = self.changes;
    }

    /// The sites of the vias and branch nodes placed whose copper `room` may count on an edge
    /// with `depth` wires nesting inside one another.
    pub fn vias_near(&self, t: &LayerTri, layer: usize, edge: usize, depth: usize) -> Vec<usize> {
        let r = self.space.reach(depth);
        let (pa, pb) = (t.verts[t.edges[edge].a].p, t.verts[t.edges[edge].b].p);
        self.site_tree
            .locate_in_envelope(self.near_edge(t, edge, r))
            .map(|g| g.data)
            .filter(|&s| {
                let v = self.site_vertex[s][layer];
                v != usize::MAX && self.site_net[s].is_some() && point_seg_dist(t.verts[v].p, pa, pb) < r
            })
            .collect()
    }

    fn room_uncached(&self, b: &Board, t: &LayerTri, layer: usize, edge: usize, ins: Option<&Insert>, assume: &Assume) -> f64 {
        let e = &t.edges[edge];
        let mut seq: Vec<(Who, f64)> = Vec::new();
        let crossings = &self.edges[layer][edge].crossings;
        for (i, c) in crossings.iter().enumerate() {
            if let Some(n) = ins.filter(|n| n.gap == i) {
                seq.push((n.who, n.half));
            }
            if !assume.gone.contains(&c.wire) {
                seq.push((self.who(b, c.wire), c.width / 2.0));
            }
        }
        if let Some(n) = ins.filter(|n| n.gap >= crossings.len()) {
            seq.push((n.who, n.half));
        }
        if seq.is_empty() {
            return e.len;
        }
        let n = seq.len();
        let spacing: Vec<f64> = seq.windows(2).map(|w| b.wire_spacing(w[0].0.net, w[0].1, w[1].0.net, w[1].1)).collect();
        let (pa, pb) = (t.verts[e.a].p, t.verts[e.b].p);
        let dir = (pb - pa) * (1.0 / e.len);
        // how many wires nest inside one another at most
        let depth = spacing.len();
        // the vias near the edge
        let vias: Vec<usize> = if assume.no_vias { Vec::new() } else { self.vias_near(t, layer, edge, depth).into_iter().filter(|s| !assume.freed.contains(s)).map(|s| self.site_vertex[s][layer]).collect() };
        // the copper of either end every wire keeps its distance from: (end, vertex, wire,
        // along the edge from that end, off its line, radius)
        let mut near: Vec<(usize, usize, usize, f64, f64, f64)> = Vec::new();
        for (k, &(who, half)) in seq.iter().enumerate() {
            let sur = self.space.surround(b, t, layer, edge, WireKind { who, half }, depth);
            if sur.blocked {
                return -e.len;
            }
            // the vias glued to an end: an end itself, or through the lumps glued to it or
            // other such vias
            let margin: Vec<f64> = vias.iter().map(|&v| self.vertex_margin(b, t, v, who, half, assume)).collect();
            let mut via_end: Vec<Option<usize>> = vias.iter().map(|&v| sur.lumps.iter().find(|x| x.0 == Lump::Point(v)).map(|x| x.2)).collect();
            let glued = |i: usize, other: Lump, mo: f64| (margin[i] > 0.0 || mo > 0.0) && self.space.gap(t, Lump::Point(vias[i]), other) < margin[i] + mo;
            let mut changed = true;
            while changed {
                changed = false;
                for i in 0..vias.len() {
                    let others: Vec<(Lump, f64, Option<usize>)> = sur.lumps.iter().map(|x| (x.0, x.1, Some(x.2))).chain((0..vias.len()).filter(|&j| j != i).map(|j| (Lump::Point(vias[j]), margin[j], via_end[j]))).collect();
                    for (l, m, s) in others {
                        let Some(s) = s.filter(|&s| via_end[i] != Some(s) && glued(i, l, m)) else { continue };
                        if via_end[i].is_some() {
                            // copper glued to both ends leaves no room
                            return -e.len;
                        }
                        via_end[i] = Some(s);
                        changed = true;
                    }
                }
            }
            near.extend(sur.verts.iter().map(|x| (sur.lumps[x.lump].2, x.vertex, k, x.along, x.off, x.radius)));
            near.extend(vias.iter().enumerate().filter_map(|(i, &v)| {
                let w = t.verts[v].p - pa;
                let along = w.dot(dir);
                via_end[i].filter(|_| margin[i] > 0.0).map(|s| (s, v, k, if s == 0 { along } else { e.len - along }, w.cross(dir).abs(), margin[i]))
            }));
        }
        // the wires nest around both ends: the k-th from an end keeps from every copper of
        // that end its own distance, or the distance of the wire inside it plus their spacing
        near.sort_unstable_by_key(|x| (x.0, x.1, x.2));
        let mut far = vec![[0.0f64; 2]; n];
        let mut radius: Vec<Option<f64>> = vec![None; n];
        for group in near.chunk_by(|x, y| (x.0, x.1) == (y.0, y.1)) {
            let (s, v, _, along, off, _) = group[0];
            radius.fill(None);
            for x in group {
                radius[x.2] = Some(x.5);
            }
            let mut rho = f64::NEG_INFINITY;
            let mut prev: Option<usize> = None;
            for step in 0..n {
                let k = if s == 0 { step } else { n - 1 - step };
                let sp = prev.map_or(f64::NEG_INFINITY, |p| if self.meet_at(b, t, v, seq[k].0, seq[p].0) { 0.0 } else { spacing[k.min(p)] });
                // a wire that keeps no distance from this copper (its own) still nests the
                // wires outside it
                rho = radius[k].map_or(rho + sp, |r| r.max(rho + sp));
                prev = Some(k);
                if rho > off {
                    far[k][s] = far[k][s].max(along + (rho * rho - off * off).sqrt());
                }
            }
        }
        far.iter().map(|f| e.len - f[0] - f[1]).fold(f64::INFINITY, f64::min)
    }

    /// Whether a wire fits through an edge at all, with every via and wire gone.
    pub fn passable(&self, b: &Board, t: &LayerTri, layer: usize, edge: usize, who: Who, half: f64) -> bool {
        let key = (layer, edge, Self::who_in(b, who, &self.near_edge(t, edge, self.space.reach(0))), half.to_bits());
        if let Some(&p) = self.passes.lock().get(&key) {
            return p;
        }
        let gone: Vec<usize> = self.edges[layer][edge].crossings.iter().map(|c| c.wire).collect();
        let p = self.room(b, t, layer, edge, Some(&Insert { gap: 0, who, half }), &Assume { gone: &gone, no_vias: true, ..Default::default() }) >= 0.0;
        self.passes.lock().insert(key, p);
        p
    }

    /// Add a wire and insert its crossings at the given gaps (layer, edge, gap, width), in step
    /// order. Its vias take their sites.
    pub fn add_wire(&mut self, w: Wire, gaps: &[(usize, usize, usize, f64)]) -> usize {
        let wi = self.wires.len();
        self.revision = fresh_revision();
        let steps = w.steps.clone();
        let net = w.net;
        self.wires.push(w);
        let mut k = 0;
        // gaps are numbered on the edges as they were: earlier crossings of this wire on the
        // same edge shift the later ones
        let mut placed: FxHashMap<(usize, usize), Vec<usize>> = FxHashMap::default();
        for (si, st) in steps.iter().enumerate() {
            match *st {
                Step::Cross { layer, edge } => {
                    let (gl, ge, g, wd) = gaps[k];
                    debug_assert_eq!((gl, ge), (layer, edge));
                    let before = placed.entry((layer, edge)).or_default();
                    let shift = before.iter().filter(|&&x| x < g).count();
                    before.push(g);
                    let cs = &mut self.edges[layer][edge].crossings;
                    let g = g + shift;
                    debug_assert!(g <= cs.len(), "gap {} beyond the {} crossings of edge {}", g, cs.len(), edge);
                    cs.insert(g, Crossing { wire: wi, step: si, width: wd });
                    self.edge_version[layer][edge] += 1;
                    k += 1;
                }
                Step::Via { site, .. } | Step::Node { site, .. } => {
                    self.set_site_net(site, Some(net));
                    if !self.site_wires[site].contains(&wi) {
                        self.site_wires[site].push(wi);
                    }
                }
                _ => {}
            }
        }
        wi
    }

    /// Take a wire out of the sketch. Returns the via sites no wire uses any more (their
    /// vertices are to be removed).
    pub fn remove_wire(&mut self, wi: usize) -> Vec<usize> {
        let steps = std::mem::take(&mut self.wires[wi].steps);
        self.revision = fresh_revision();
        self.wires[wi].alive = false;
        let mut orphans = Vec::new();
        for st in &steps {
            match *st {
                Step::Cross { layer, edge } => {
                    self.edges[layer][edge].crossings.retain(|c| c.wire != wi);
                    self.edge_version[layer][edge] += 1;
                }
                Step::Via { site, .. } | Step::Node { site, .. } => {
                    self.site_wires[site].retain(|&w| w != wi);
                    if self.site_wires[site].is_empty() && self.site_net[site].is_some() {
                        self.set_site_net(site, None);
                        orphans.push(site);
                    }
                }
                _ => {}
            }
        }
        orphans
    }

    /// The vertex a step stands at on `layer`: a via's, or a branch node's of that layer.
    fn step_vertex(&self, st: Step, layer: usize) -> Option<usize> {
        let site = match st {
            Step::Via { site, .. } => site,
            Step::Node { site, layer: l } if l == layer => site,
            _ => return None,
        };
        Some(self.site_vertex[site][layer]).filter(|&v| v != usize::MAX)
    }

    /// The triangle a wire runs through between steps i and i + 1 on layer `layer`.
    pub fn between(&self, t: &LayerTri, layer: usize, wi: usize, i: usize) -> Option<usize> {
        let steps = &self.wires[wi].steps;
        let at = |s: &Step| -> Option<(Option<usize>, Option<usize>)> {
            match *s {
                Step::Cross { layer: l, edge } if l == layer => Some((Some(edge), None)),
                st => self.step_vertex(st, layer).map(|v| (None, Some(v))),
            }
        };
        let (a, b) = (at(steps.get(i)?)?, at(steps.get(i + 1)?)?);
        let faces = |e: usize| t.edges[e].faces.into_iter().flatten().filter(|&f| t.tris[f].alive);
        let ends = |e: usize| [t.edges[e].a, t.edges[e].b];
        // the face of edge e the wire is in at its step j, on the other side of its crossing of e
        let towards = |e: usize, j: usize| -> Option<usize> {
            match *steps.get(j)? {
                Step::Cross { layer: l, edge } if l == layer => faces(e).find(|&f| faces(edge).any(|g| g == f)),
                Step::PadStart(_) | Step::PadEnd(_) => faces(e).find(|&f| !t.is_free(f)),
                st => self.step_vertex(st, layer).filter(|u| !ends(e).contains(u)).and_then(|u| faces(e).find(|&f| t.tris[f].verts.contains(&u))),
            }
        };
        // a crossing and a vertex: the face of the edge at the vertex; for an end of the edge
        // (both faces have it) the face the wire is not in on the crossing's other side
        let at_vertex = |e: usize, v: usize, other: usize| -> Option<usize> {
            if ends(e).contains(&v) {
                let near = towards(e, other)?;
                faces(e).find(|&f| f != near)
            } else {
                faces(e).find(|&f| t.tris[f].verts.contains(&v))
            }
        };
        match (a, b) {
            ((Some(e1), _), (Some(e2), _)) => faces(e1).find(|&f| faces(e2).any(|g| g == f)),
            ((Some(e), _), (_, Some(v))) => at_vertex(e, v, i.checked_sub(1)?),
            ((_, Some(v)), (Some(e), _)) => at_vertex(e, v, i + 2),
            _ => None,
        }
    }

    /// Replace the triangles `old` (a polygon) by a new triangulation of the same polygon:
    /// `diagonals` are its inner edges and `tris` its triangles, possibly around a new inner
    /// vertex that sits, seen from the wires, right after the boundary item `q`. Carries the
    /// wires across. Returns the new triangles and inner edges, or None (and changes nothing)
    /// when a wire would run along a new diagonal (from one of its ends to the other).
    #[allow(clippy::too_many_arguments)]
    fn retriangulate(&mut self, t: &mut LayerTri, layer: usize, old: &[usize], diagonals: &[(usize, usize)], tris: &[[usize; 3]], q: Option<(usize, Anchor)>, site_pts: &[V]) -> Option<(Vec<usize>, Vec<usize>)> {
        let old_set: FxHashSet<usize> = old.iter().copied().collect();
        // the boundary cycle, counter-clockwise, and the inner edges
        let (corners, bedges) = boundary(t, old);
        let mut inner_old: FxHashSet<usize> = FxHashSet::default();
        for &ti in old {
            for e in t.tris[ti].edges {
                if t.across(e, ti).is_some_and(|o| old_set.contains(&o)) {
                    inner_old.insert(e);
                }
            }
        }
        // positions of the corners and of the crossings on the boundary
        let mut pos_corner: FxHashMap<usize, f64> = FxHashMap::default();
        let mut pos_cross: FxHashMap<(usize, usize), f64> = FxHashMap::default();
        let mut p = 0.0;
        for (j, &cj) in corners.iter().enumerate() {
            pos_corner.insert(cj, p);
            p += 1.0;
            let e = bedges[j];
            let cs = &self.edges[layer][e].crossings;
            let forward = t.edges[e].a == cj;
            for i in 0..cs.len() {
                let c = cs[if forward { i } else { cs.len() - 1 - i }];
                pos_cross.insert((c.wire, c.step), p);
                p += 1.0;
            }
        }
        let n_pos = p;
        // the wires' passages
        let mut cand: Vec<usize> = Vec::new();
        for &e in bedges.iter().chain(inner_old.iter()) {
            cand.extend(self.edges[layer][e].crossings.iter().map(|c| c.wire));
        }
        for &cj in &corners {
            if let Some(site) = t.verts[cj].site {
                cand.extend(self.site_wires[site].iter().copied());
            }
        }
        cand.sort_unstable();
        cand.dedup();
        let mut passages: Vec<Passage> = Vec::new();
        for &wi in &cand {
            let steps = &self.wires[wi].steps;
            let mut i = 0;
            while i + 1 < steps.len() {
                if !self.between(t, layer, wi, i).is_some_and(|f| old_set.contains(&f)) {
                    i += 1;
                    continue;
                }
                let mut k = i + 1;
                while k + 1 < steps.len() && matches!(steps[k], Step::Cross { layer: l, edge } if l == layer && inner_old.contains(&edge)) {
                    k += 1;
                }
                let pos = |s: usize| match steps[s] {
                    Step::Cross { .. } => pos_cross.get(&(wi, s)).copied(),
                    st => self.step_vertex(st, layer).and_then(|v| pos_corner.get(&v).copied()),
                };
                if let (Some(pi), Some(po)) = (pos(i), pos(k)) {
                    let width_of = |s: usize| match steps[s] {
                        Step::Cross { layer: l, edge } => self.edges[l][edge].crossings.iter().find(|c| c.wire == wi && c.step == s).map(|c| c.width),
                        _ => None,
                    };
                    let width = [i, k].into_iter().filter_map(width_of).fold(self.wires[wi].width, f64::min);
                    let vertices = ![i, k].iter().any(|&s| matches!(steps[s], Step::Cross { .. }));
                    passages.push(Passage { wire: wi, enter: i, leave: k, pos_in: pi, pos_out: po, width, vertices });
                }
                i = k;
            }
        }
        let q_pos = q.map(|(qv, anchor)| {
            let at = match anchor {
                Anchor::Corner(c) => pos_corner[&c],
                Anchor::Cross(w, s) => pos_cross[&(w, s)],
            };
            (qv, at + 0.5)
        });
        let vpos = |v: usize| -> f64 {
            match q_pos {
                Some((qv, qp)) if qv == v => qp,
                _ => pos_corner[&v],
            }
        };
        let same = |x: f64, y: f64| (x - y).abs() < 1e-9;
        // strictly inside the cyclic open interval from x to y (going forward)
        let inside = |v: f64, x: f64, y: f64| -> bool {
            let (dv, dy) = ((v - x).rem_euclid(n_pos), (y - x).rem_euclid(n_pos));
            dv > 1e-9 && dv < dy - 1e-9
        };
        // whether passage ps crosses new edge (x, y): its ends lie on either side
        let crosses = |ps: &Passage, x: f64, y: f64| ![x, y].iter().any(|&e| same(e, ps.pos_in) || same(e, ps.pos_out)) && inside(ps.pos_in, x, y) != inside(ps.pos_out, x, y);
        // a wire from a vertex to a vertex that no new edge separates would run along an edge
        // from one end to the other, on no side of it
        if passages.iter().any(|ps| ps.vertices && !diagonals.iter().any(|&(a, b)| crosses(ps, vpos(a), vpos(b)))) {
            return None;
        }
        // replace the triangles
        let mut homeless = Vec::new();
        for &ti in old {
            homeless.extend(t.kill_tri(ti));
        }
        for &e in &inner_old {
            t.kill_edge(e);
            self.edges[layer][e].crossings.clear();
        }
        let new_edges: Vec<usize> = diagonals.iter().map(|&(a, b)| t.add_edge(a, b)).collect();
        let new_tris: Vec<usize> = tris.iter().map(|&vs| t.add_tri(vs)).collect();
        t.rehome(&homeless, site_pts, &new_tris);
        self.sync(t, layer);
        // the new steps of every passage, and the passages crossing every new edge
        let mut on_edge: Vec<Vec<EdgePassage>> = vec![Vec::new(); new_edges.len()];
        let mut by_wire: FxHashMap<usize, Vec<(usize, usize, Vec<usize>)>> = FxHashMap::default();
        for ps in &passages {
            let mut ds: Vec<(f64, usize)> = Vec::new();
            for (d, &(a, b)) in diagonals.iter().enumerate() {
                let (x, y) = (vpos(a), vpos(b));
                if !crosses(ps, x, y) {
                    continue;
                }
                // the length of the side holding the entry: smaller means nearer the entry
                let arc = (y - x).rem_euclid(n_pos);
                ds.push((if inside(ps.pos_in, x, y) { arc } else { n_pos - arc }, d));
                let (near, far) = if inside(ps.pos_in, x, y) { (ps.pos_in, ps.pos_out) } else { (ps.pos_out, ps.pos_in) };
                on_edge[d].push(((near - x).rem_euclid(n_pos), (far - x).rem_euclid(n_pos), ps.wire, ps.enter, ps.width));
            }
            ds.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            by_wire.entry(ps.wire).or_default().push((ps.enter, ps.leave, ds.into_iter().map(|(_, d)| d).collect()));
        }
        // rewrite the wires' steps, and the crossings that refer to them
        for (wi, mut runs) in by_wire {
            runs.sort_by_key(|r| r.0);
            let old_steps = std::mem::take(&mut self.wires[wi].steps);
            let mut steps = Vec::with_capacity(old_steps.len());
            let mut map: Vec<Option<usize>> = vec![None; old_steps.len()];
            let mut new_at: FxHashMap<(usize, usize), usize> = FxHashMap::default();
            let mut r = 0;
            let mut i = 0;
            while i < old_steps.len() {
                map[i] = Some(steps.len());
                steps.push(old_steps[i]);
                if r < runs.len() && runs[r].0 == i {
                    for &d in &runs[r].2 {
                        new_at.insert((i, d), steps.len());
                        steps.push(Step::Cross { layer, edge: new_edges[d] });
                    }
                    i = runs[r].1;
                    r += 1;
                    continue;
                }
                i += 1;
            }
            let mut seen: FxHashSet<(usize, usize)> = FxHashSet::default();
            for (si, st) in old_steps.iter().enumerate() {
                if let (Step::Cross { layer: l, edge }, Some(_)) = (*st, map[si]) {
                    if seen.insert((l, edge)) {
                        for c in self.edges[l][edge].crossings.iter_mut().filter(|c| c.wire == wi) {
                            if let Some(n) = map[c.step] {
                                c.step = n;
                            }
                        }
                    }
                }
            }
            self.wires[wi].steps = steps;
            for (d, list) in on_edge.iter_mut().enumerate() {
                for item in list.iter_mut().filter(|x| x.2 == wi) {
                    item.3 = new_at[&(item.3, d)];
                }
            }
        }
        for (d, mut list) in on_edge.into_iter().enumerate() {
            // nearest the start of the edge first: the entry nearest a, the other end farthest
            list.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap().then(y.1.partial_cmp(&x.1).unwrap()));
            let e = new_edges[d];
            self.edges[layer][e].crossings = list.into_iter().map(|(_, _, wire, step, width)| Crossing { wire, step, width }).collect();
            self.edge_version[layer][e] += 1;
            self.touched.push((layer, e));
        }
        for &e in &bedges {
            self.edge_version[layer][e] += 1;
        }
        Some((new_tris, new_edges))
    }

    /// Flip edges that are not locally Delaunay, starting from `stack`, carrying the wires.
    fn legalize(&mut self, t: &mut LayerTri, layer: usize, mut stack: Vec<usize>, site_pts: &[V]) {
        while let Some(e) = stack.pop() {
            if !t.should_flip(e) {
                continue;
            }
            let ed = t.edges[e].clone();
            let (Some(t1), Some(t2)) = (ed.faces[0], ed.faces[1]) else { continue };
            let far = |ti: usize| t.tris[ti].verts.into_iter().find(|&x| x != ed.a && x != ed.b).unwrap();
            let (p, q) = (far(t1), far(t2));
            let outer: Vec<usize> = [t1, t2].iter().flat_map(|&ti| t.tris[ti].edges).filter(|&x| x != e).collect();
            if self.retriangulate(t, layer, &[t1, t2], &[(p, q)], &[[p, q, ed.a], [q, p, ed.b]], None, site_pts).is_some() {
                stack.extend(outer);
            }
        }
    }

    /// Whether a via could become a vertex at `site` on this layer.
    pub fn site_usable(&self, t: &LayerTri, site: usize, site_pts: &[V]) -> bool {
        let ti = t.site_tri[site];
        if ti == usize::MAX || !t.is_free(ti) {
            return false;
        }
        let p = site_pts[site];
        let tri = &t.tris[ti];
        (0..3).all(|k| point_seg_dist(p, t.verts[tri.verts[k]].p, t.verts[tri.verts[(k + 1) % 3]].p) > SITE_EDGE_GAP)
    }

    /// The gap (an item index of `local`) of triangle `ti` in which the wires see a via at p:
    /// the one whose estimated point sees p across the fewest wires (crossings spread evenly
    /// along their edges), the nearest of those.
    pub fn site_gap(&self, t: &LayerTri, layer: usize, ti: usize, p: V) -> usize {
        let loc = self.local(t, layer, ti);
        let tri = &t.tris[ti];
        let corner = |k: usize| t.verts[tri.verts[k]].p;
        let n_on = |k: usize| self.edges[layer][tri.edges[k]].crossings.len();
        // estimated points of the crossings and corners, by item
        let mut pts: Vec<Option<V>> = vec![None; loc.items.len()];
        let mut j_on = [0usize; 3];
        for (idx, it) in loc.items.iter().enumerate() {
            match *it {
                BoundaryItem::Corner { k } => pts[idx] = Some(corner(k)),
                BoundaryItem::Cross { k, .. } => {
                    j_on[k] += 1;
                    pts[idx] = Some(corner(k).lerp(corner((k + 1) % 3), j_on[k] as f64 / (n_on(k) + 1) as f64));
                }
                BoundaryItem::Gap { .. } => {}
            }
        }
        let n = loc.items.len();
        let mut best = (usize::MAX, f64::INFINITY, 1);
        for idx in 0..n {
            if !matches!(loc.items[idx], BoundaryItem::Gap { .. }) {
                continue;
            }
            let g = pts[(idx + n - 1) % n].unwrap().lerp(pts[(idx + 1) % n].unwrap(), 0.5);
            let hits = loc.chords.iter().filter(|&&(a, b)| segs_intersect(g, p, pts[a].unwrap(), pts[b].unwrap())).count();
            let d = g.dist(p);
            if hits < best.0 || (hits == best.0 && d < best.1) {
                best = (hits, d, idx);
            }
        }
        best.2
    }

    /// The triangle a vertex at `site` would go into on this layer and the boundary item it
    /// sits right after, seen from the wires (the region `site_gap` sees it in).
    fn vertex_anchor(&self, t: &LayerTri, layer: usize, site: usize, site_pts: &[V]) -> Option<(usize, Anchor)> {
        if !self.site_usable(t, site, site_pts) {
            return None;
        }
        let ti = t.site_tri[site];
        let gap = self.site_gap(t, layer, ti, site_pts[site]);
        let loc = self.local(t, layer, ti);
        let tri = &t.tris[ti];
        let anchor = match loc.items[gap - 1] {
            BoundaryItem::Corner { k } => Anchor::Corner(tri.verts[k]),
            BoundaryItem::Cross { k, i } => {
                let c = self.edges[layer][tri.edges[k]].crossings[i];
                Anchor::Cross(c.wire, c.step)
            }
            BoundaryItem::Gap { .. } => unreachable!("gaps alternate with crossings and corners"),
        };
        Some((ti, anchor))
    }

    /// Make `site` a vertex of triangle `ti` sitting after `anchor`, carrying the wires.
    fn place_vertex(&mut self, t: &mut LayerTri, layer: usize, site: usize, site_pts: &[V], ti: usize, anchor: Anchor) -> bool {
        let p = site_pts[site];
        let corners = t.tris[ti].verts;
        let qv = t.add_vertex(p, site);
        self.site_vertex[site][layer] = qv;
        self.site_change(site);
        let diagonals: Vec<(usize, usize)> = corners.iter().map(|&c| (qv, c)).collect();
        let tris: Vec<[usize; 3]> = (0..3).map(|j| [corners[j], corners[(j + 1) % 3], qv]).collect();
        let Some((new_tris, _)) = self.retriangulate(t, layer, &[ti], &diagonals, &tris, Some((qv, anchor)), site_pts) else {
            self.site_vertex[site][layer] = usize::MAX;
            return false;
        };
        let outer: Vec<usize> = new_tris.iter().flat_map(|&x| t.tris[x].edges).filter(|&e| t.edges[e].a != qv && t.edges[e].b != qv).collect();
        self.legalize(t, layer, outer, site_pts);
        true
    }

    /// Place the via at `site` as a vertex of layer `layer`, in the region `site_gap` sees it
    /// in. Returns false where it cannot.
    pub fn insert_via(&mut self, t: &mut LayerTri, layer: usize, site: usize, site_pts: &[V]) -> bool {
        if self.site_vertex[site][layer] != usize::MAX {
            return true;
        }
        let Some((ti, anchor)) = self.vertex_anchor(t, layer, site, site_pts) else { return false };
        self.place_vertex(t, layer, site, site_pts, ti, anchor)
    }

    /// Place a branch node at `site` on this layer, splitting wire `wi` between its crossings
    /// `i` and `i + 1`: the site lies in the triangle the wire runs through there, and the
    /// vertex goes right beside crossing i, so the wire passes it. Returns false where it
    /// cannot (nothing changes).
    pub fn insert_node(&mut self, t: &mut LayerTri, layer: usize, site: usize, site_pts: &[V], wi: usize, i: usize) -> bool {
        let ti = t.site_tri[site];
        if self.site_vertex[site][layer] != usize::MAX || self.between(t, layer, wi, i) != Some(ti) || !self.site_usable(t, site, site_pts) {
            return false;
        }
        if !matches!((self.wires[wi].steps[i], self.wires[wi].steps[i + 1]), (Step::Cross { .. }, Step::Cross { .. })) {
            return false;
        }
        // the wire runs to the vertex and on from it: no passage of it through the triangle
        // is left to carry across the new diagonals
        self.insert_step(wi, i + 1, Step::Node { site, layer });
        let anchor = Anchor::Cross(wi, i);
        if !self.place_vertex(t, layer, site, site_pts, ti, anchor) {
            self.remove_step(wi, i + 1);
            return false;
        }
        let (net, width) = (self.wires[wi].net, self.wires[wi].width);
        self.set_site_net(site, Some(net));
        self.site_node[site] = Some(width / 2.0);
        self.site_wires[site].push(wi);
        true
    }

    /// A site (a branch node's) moved from `from` to `to`; its vertex is one of the given edges'
    /// ends on `layer`.
    pub fn moved_site(&mut self, site: usize, from: V, to: V, layer: usize, edges: &[usize]) {
        self.revision = fresh_revision();
        self.site_tree.remove(&rstar::primitives::GeomWithData::new([from.x, from.y], site));
        self.site_tree.insert(rstar::primitives::GeomWithData::new([to.x, to.y], site));
        // (rooms near where it was do not see it go: all are computed again)
        self.rooms.get_mut().clear();
        self.passes.get_mut().retain(|k, _| k.0 != layer || !edges.contains(&k.1));
        for &e in edges {
            self.edge_version[layer][e] += 1;
        }
    }

    /// A new site at p (for a branch node), on `layers` layers.
    pub fn add_site(&mut self, p: V, layers: usize) {
        self.revision = fresh_revision();
        let site = self.site_net.len();
        self.site_net.push(None);
        self.site_node.push(None);
        self.site_wires.push(Vec::new());
        self.site_vertex.push(vec![usize::MAX; layers]);
        self.site_changed.push(0);
        self.site_tree.insert(rstar::primitives::GeomWithData::new([p.x, p.y], site));
    }

    /// Insert a step into a wire's steps, renumbering its crossings after it.
    fn insert_step(&mut self, wi: usize, at: usize, st: Step) {
        self.renumber(wi, at, 1);
        self.wires[wi].steps.insert(at, st);
    }

    /// Remove a step (no crossing) from a wire's steps, renumbering its crossings after it.
    fn remove_step(&mut self, wi: usize, at: usize) {
        self.wires[wi].steps.remove(at);
        self.renumber(wi, at + 1, -1);
    }

    /// Shift the step numbers of a wire's crossings from step `from` on by `by`.
    fn renumber(&mut self, wi: usize, from: usize, by: isize) {
        // every edge once: a wire may cross an edge more than once
        let edges: FxHashSet<(usize, usize)> = self.wires[wi].steps.iter().filter_map(|st| if let Step::Cross { layer, edge } = *st { Some((layer, edge)) } else { None }).collect();
        for (layer, edge) in edges {
            let mut hit = false;
            for c in self.edges[layer][edge].crossings.iter_mut().filter(|c| c.wire == wi && c.step >= from) {
                c.step = c.step.wrapping_add_signed(by);
                hit = true;
            }
            if hit {
                self.edge_version[layer][edge] += 1;
            }
        }
    }

    /// Remove the vertex of a via no wire uses any more, re-triangulating the hole around it.
    /// Returns false where it cannot (it stays a vertex without copper).
    pub fn remove_via(&mut self, t: &mut LayerTri, layer: usize, site: usize, site_pts: &[V]) -> bool {
        let v = self.site_vertex[site][layer];
        if v == usize::MAX {
            return true;
        }
        let mut star: Vec<usize> = t.vert_edges[v].iter().flat_map(|&e| t.edges[e].faces).flatten().collect();
        star.sort_unstable();
        star.dedup();
        let (ring, _) = boundary(t, &star);
        let Some((diagonals, tris)) = ear_clip(t, &ring) else { return false };
        let Some((_, new_edges)) = self.retriangulate(t, layer, &star, &diagonals, &tris, None, site_pts) else { return false };
        self.site_vertex[site][layer] = usize::MAX;
        self.site_change(site);
        self.legalize(t, layer, new_edges, site_pts);
        true
    }

    /// The wires inside triangle `ti`, cached by the versions of its three edges.
    pub fn local(&self, t: &LayerTri, layer: usize, ti: usize) -> Arc<Local> {
        let tri = &t.tris[ti];
        let ver = tri.edges.map(|e| self.edge_version[layer][e]);
        if let Some(Some((v, loc))) = self.cache.lock()[layer].get(ti) {
            if *v == ver {
                return loc.clone();
            }
        }
        let loc = Arc::new(self.local_uncached(t, layer, ti));
        let mut cache = self.cache.lock();
        if cache[layer].len() <= ti {
            cache[layer].resize(ti + 1, None);
        }
        cache[layer][ti] = Some((ver, loc.clone()));
        loc
    }

    fn local_uncached(&self, t: &LayerTri, layer: usize, ti: usize) -> Local {
        let tri = &t.tris[ti];
        let mut items: Vec<BoundaryItem> = Vec::new();
        // boundary walk: corner0, edge0 (v0->v1), corner1, edge1 (v1->v2), corner2, edge2 (v2->v0)
        for k in 0..3 {
            items.push(BoundaryItem::Corner { k });
            let ei = tri.edges[k];
            let n = self.edges[layer][ei].crossings.len();
            let forward = t.edges[ei].a == tri.verts[k];
            items.push(BoundaryItem::Gap { k, g: if forward { 0 } else { n } });
            for j in 0..n {
                let i = if forward { j } else { n - 1 - j };
                items.push(BoundaryItem::Cross { k, i });
                items.push(BoundaryItem::Gap { k, g: if forward { i + 1 } else { i } });
            }
        }
        let pos_of = |it: BoundaryItem| items.iter().position(|x| *x == it).unwrap();
        let mut chords: Vec<(usize, usize)> = Vec::new();
        for k in 0..3 {
            let ei = tri.edges[k];
            for (i, c) in self.edges[layer][ei].crossings.iter().enumerate() {
                let w = &self.wires[c.wire];
                let here = pos_of(BoundaryItem::Cross { k, i });
                for next in [c.step + 1, c.step.wrapping_sub(1)] {
                    let Some(ns) = w.steps.get(next) else { continue };
                    match *ns {
                        Step::Cross { layer: l2, edge: e2 } if l2 == layer => {
                            if let Some(k2) = (0..3).find(|&kk| tri.edges[kk] == e2).filter(|&k2| k2 > k) {
                                if let Some(i2) = self.edges[layer][e2].crossings.iter().position(|cc| cc.wire == c.wire && cc.step == next) {
                                    let there = pos_of(BoundaryItem::Cross { k: k2, i: i2 });
                                    chords.push((here.min(there), here.max(there)));
                                }
                            }
                        }
                        st => {
                            let Some(vv) = self.step_vertex(st, layer) else { continue };
                            // (the vertex may be an end of the crossed edge: then both its
                            // triangles have it, and the wire runs in one of them)
                            if self.between(t, layer, c.wire, c.step.min(next)) != Some(ti) {
                                continue;
                            }
                            if let Some(k2) = (0..3).find(|&kk| tri.verts[kk] == vv) {
                                let there = pos_of(BoundaryItem::Corner { k: k2 });
                                chords.push((here.min(there), here.max(there)));
                            }
                        }
                    }
                }
            }
        }
        chords.sort_unstable();
        chords.dedup();
        // region ids by a stack walk; a chord (p,q) opens a new region at p and closes it at q
        let mut region = vec![0usize; items.len()];
        let mut stack: Vec<usize> = vec![0];
        let mut next_region = 1;
        let mut opens: Vec<usize> = vec![0; items.len()];
        let mut closes: Vec<usize> = vec![0; items.len()];
        for &(p, q) in &chords {
            opens[p] += 1;
            closes[q] += 1;
        }
        let mut corner_regions: [Vec<usize>; 3] = Default::default();
        for idx in 0..items.len() {
            region[idx] = *stack.last().unwrap();
            let mut touch = vec![region[idx]];
            for _ in 0..closes[idx] {
                stack.pop();
                if stack.is_empty() {
                    stack.push(0);
                }
                touch.push(*stack.last().unwrap());
            }
            for _ in 0..opens[idx] {
                stack.push(next_region);
                touch.push(next_region);
                next_region += 1;
            }
            if let BoundaryItem::Corner { k } = items[idx] {
                touch.dedup();
                corner_regions[k] = touch;
            }
        }
        Local { items, chords, region, corner_regions }
    }

    /// Consistency of the sketch on a layer: the number of pairs of wire chords that cross
    /// inside a triangle, and of consecutive steps of a wire that share no triangle (both 0
    /// for a planar sketch).
    pub fn defects(&self, t: &LayerTri, layer: usize) -> (usize, usize) {
        let mut crossing = 0;
        for ti in 0..t.tris.len() {
            if !t.is_free(ti) {
                continue;
            }
            let loc = self.local(t, layer, ti);
            for (i, &(a, b)) in loc.chords.iter().enumerate() {
                for &(c, d) in &loc.chords[i + 1..] {
                    if (a < c && c < b && b < d) || (c < a && a < d && d < b) {
                        crossing += 1;
                    }
                }
            }
        }
        let mut loose = 0;
        for (wi, w) in self.wires.iter().enumerate() {
            if !w.alive {
                continue;
            }
            for i in 0..w.steps.len().saturating_sub(1) {
                let on = |s: &Step| match *s {
                    Step::Cross { layer: l, .. } => l == layer,
                    st => self.step_vertex(st, layer).is_some(),
                };
                if on(&w.steps[i]) && on(&w.steps[i + 1]) && !matches!((w.steps[i], w.steps[i + 1]), (Step::Via { .. }, Step::Via { .. })) && self.between(t, layer, wi, i).is_none() {
                    loose += 1;
                }
            }
        }
        (crossing, loose)
    }

    /// The wires a via of `net` at p inside triangle `ti`, in its gap `at`, leaves without
    /// room: the edge from the via to every corner must hold the wires between them.
    #[allow(clippy::too_many_arguments)]
    pub fn via_victims(&self, b: &Board, t: &LayerTri, layer: usize, ti: usize, p: V, at: usize, net: usize) -> Vec<usize> {
        let loc = self.local(t, layer, ti);
        let tri = &t.tris[ti];
        let n = loc.items.len() as f64;
        let q = at as f64;
        let inside = |x: f64, a: f64, c: f64| {
            let (dx, dc) = ((x - a).rem_euclid(n), (c - a).rem_euclid(n));
            dx > 1e-9 && dx < dc - 1e-9
        };
        let wire_at = |i: usize| -> Option<(usize, f64)> {
            match loc.items[i] {
                BoundaryItem::Cross { k, i } => {
                    let c = self.edges[layer][tri.edges[k]].crossings[i];
                    Some((c.wire, c.width / 2.0))
                }
                _ => None,
            }
        };
        let mut out = Vec::new();
        for k in 0..3 {
            let ck = loc.items.iter().position(|x| *x == BoundaryItem::Corner { k }).unwrap() as f64;
            // the wires separating the via from corner k, nearest the via first
            let mut sep: Vec<(f64, usize, f64)> = loc
                .chords
                .iter()
                .filter(|&&(a, c)| inside(q, a as f64, c as f64) != inside(ck, a as f64, c as f64))
                .filter_map(|&(a, c)| {
                    let arc = (c as f64 - a as f64).rem_euclid(n);
                    let via_side = if inside(q, a as f64, c as f64) { arc } else { n - arc };
                    let (w, h) = wire_at(a).or(wire_at(c))?;
                    Some((via_side, w, h))
                })
                .collect();
            if sep.is_empty() {
                continue;
            }
            sep.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
            let v = tri.verts[k];
            let corner = t.verts[v].p;
            let (first, last) = (sep[0], sep[sep.len() - 1]);
            let mut need = b.wire_via_margin(self.wires[first.1].net, first.2, Some(net), self.via_radius).unwrap_or(0.0);
            need += self.vertex_margin(b, t, v, self.who(b, last.1), last.2, &Assume::default());
            for w in sep.windows(2) {
                need += b.wire_spacing(self.wires[w[0].1].net, w[0].2, self.wires[w[1].1].net, w[1].2);
            }
            if need > p.dist(corner) {
                out.extend(sep.iter().map(|s| s.1).filter(|&w| self.wires[w].net != net));
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

/// The corners of the polygon formed by the triangles `tris`, counter-clockwise, and the
/// boundary edge after each corner.
fn boundary(t: &LayerTri, tris: &[usize]) -> (Vec<usize>, Vec<usize>) {
    let set: FxHashSet<usize> = tris.iter().copied().collect();
    let mut next: FxHashMap<usize, (usize, usize)> = FxHashMap::default();
    for &ti in tris {
        let tri = &t.tris[ti];
        for k in 0..3 {
            if !t.across(tri.edges[k], ti).is_some_and(|o| set.contains(&o)) {
                next.insert(tri.verts[k], (tri.verts[(k + 1) % 3], tri.edges[k]));
            }
        }
    }
    let start = *next.keys().min().unwrap();
    let (mut corners, mut edges) = (Vec::new(), Vec::new());
    let mut c = start;
    loop {
        let (n, e) = next[&c];
        corners.push(c);
        edges.push(e);
        c = n;
        if c == start {
            break;
        }
    }
    (corners, edges)
}

/// Triangulate a simple counter-clockwise polygon by ear clipping: its inner diagonals and
/// its triangles. None when it finds no ear (degenerate polygon).
#[allow(clippy::type_complexity)]
fn ear_clip(t: &LayerTri, ring: &[usize]) -> Option<(Vec<(usize, usize)>, Vec<[usize; 3]>)> {
    let mut poly: Vec<usize> = ring.to_vec();
    let mut tris = Vec::new();
    let mut diagonals = Vec::new();
    let p = |v: usize| t.verts[v].p;
    while poly.len() > 3 {
        let n = poly.len();
        let ear = (0..n).find(|&i| {
            let (a, b, c) = (poly[(i + n - 1) % n], poly[i], poly[(i + 1) % n]);
            orient(p(a), p(b), p(c)) > 1e-12 && poly.iter().all(|&x| x == a || x == b || x == c || !(orient(p(a), p(b), p(x)) >= 0.0 && orient(p(b), p(c), p(x)) >= 0.0 && orient(p(c), p(a), p(x)) >= 0.0))
        })?;
        let (a, b, c) = (poly[(ear + n - 1) % n], poly[ear], poly[(ear + 1) % n]);
        tris.push([a, b, c]);
        diagonals.push((a, c));
        poly.remove(ear);
    }
    if orient(p(poly[0]), p(poly[1]), p(poly[2])) <= 1e-12 {
        return None;
    }
    tris.push([poly[0], poly[1], poly[2]]);
    Some((diagonals, tris))
}
