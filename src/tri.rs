//! Per-layer constrained Delaunay triangulation of the obstacles: pad, keepout and fixed copper
//! outlines and the board outline, and the vias once they are placed. Every edge between two
//! different obstacles is a cut (Maley): the wires crossing it must fit between them. Free via
//! sites are not vertices; a via becomes one when a wire places it (see the sketch's edits).

use crate::board::{Board, LayerId, ObstacleKind};
use crate::geom::{orient, v, Poly, V};
use anyhow::{bail, Result};
use rstar::primitives::{GeomWithData, Rectangle};
use rstar::{RTree, RTreeObject, AABB};
use rustc_hash::FxHashMap;
use spade::{ConstrainedDelaunayTriangulation, HasPosition, Point2, Triangulation};
use std::collections::HashMap;

/// A vertex: an obstacle corner, a point of the outline, or a via.
#[derive(Debug, Clone)]
pub struct Vertex {
    pub p: V,
    /// obstacle this corner belongs to (index into board.obstacles)
    pub owner: Option<usize>,
    /// via site, if this vertex is a via
    pub site: Option<usize>,
}

#[derive(Debug, Clone)]
pub struct Edge {
    pub a: usize,
    pub b: usize,
    pub constraint: bool,
    /// adjacent triangles (None = outer face)
    pub faces: [Option<usize>; 2],
    pub len: f64,
    pub alive: bool,
}

#[derive(Debug, Clone)]
pub struct Tri {
    /// counter-clockwise
    pub verts: [usize; 3],
    /// edges[k] joins verts[k] and verts[k + 1]
    pub edges: [usize; 3],
    /// obstacle whose interior this triangle lies in (or outside the board)
    pub blocked: Option<Block>,
    pub alive: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Block {
    Outside,
    Obstacle(usize),
}

#[derive(Clone)]
pub struct LayerTri {
    pub layer: LayerId,
    pub verts: Vec<Vertex>,
    pub edges: Vec<Edge>,
    pub tris: Vec<Tri>,
    /// edges incident to a vertex, in counter-clockwise order (by angle)
    pub vert_edges: Vec<Vec<usize>>,
    /// per via site: the free triangle it lies in (usize::MAX: outside every free triangle)
    pub site_tri: Vec<usize>,
    /// per triangle: the via sites inside it
    pub tri_sites: Vec<Vec<usize>>,
}

#[derive(Clone, Copy)]
struct Pt {
    p: Point2<f64>,
    owner: Option<usize>,
}

impl HasPosition for Pt {
    type Scalar = f64;
    fn position(&self) -> Point2<f64> {
        self.p
    }
}

fn snap(x: f64) -> f64 {
    (x * 1e6).round() / 1e6
}

/// Obstacle spatial index entry.
#[derive(Debug, Clone)]
pub struct ObsBox {
    pub obstacle: usize,
    pub bb: AABB<[f64; 2]>,
}

impl RTreeObject for ObsBox {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> AABB<[f64; 2]> {
        self.bb
    }
}

/// Obstacles relevant on a layer (own layer or all layers).
pub fn layer_obstacles(b: &Board, layer: LayerId) -> Vec<usize> {
    b.obstacles
        .iter()
        .enumerate()
        .filter(|(_, o)| o.layer.map(|l| l == layer).unwrap_or(true))
        .map(|(i, _)| i)
        .collect()
}

pub fn obstacle_index(b: &Board, ids: &[usize]) -> RTree<ObsBox> {
    RTree::bulk_load(
        ids.iter()
            .map(|&i| {
                let (lo, hi) = b.obstacles[i].poly.bbox();
                ObsBox { obstacle: i, bb: AABB::from_corners([lo.x, lo.y], [hi.x, hi.y]) }
            })
            .collect(),
    )
}

/// Copper outlines (obstacles, the board outline) get a vertex at least this often (mm): all
/// copper is then point features, each a disk a little larger than the clearance, and the disks
/// of neighbouring samples cover the outline between them (see `covering`).
pub const SAMPLE: f64 = 0.1;

/// The radius around every sample of an outline that keeps distance m from the whole outline:
/// between two samples the outline is at most half a sample interval from both.
pub fn covering(m: f64) -> f64 {
    (m * m + (SAMPLE / 2.0).powi(2)).sqrt()
}

/// The largest margin whose covering radius is d (the inverse of `covering`).
pub fn covered(d: f64) -> f64 {
    (d * d - (SAMPLE / 2.0).powi(2)).max(0.0).sqrt()
}

impl LayerTri {
    /// Build the triangulation of one signal layer from the board obstacles (pads, keepouts,
    /// wire keepouts, fixed wires and vias) and the outline, and locate the via sites in it.
    pub fn build(b: &Board, layer: LayerId, sites: &[V]) -> Result<LayerTri> {
        let mut cdt: ConstrainedDelaunayTriangulation<Pt> = ConstrainedDelaunayTriangulation::new();
        let mut handles: HashMap<(i64, i64), spade::handles::FixedVertexHandle> = HashMap::new();
        let mut insert = |cdt: &mut ConstrainedDelaunayTriangulation<Pt>, p: V, owner: Option<usize>| -> spade::handles::FixedVertexHandle {
            let key = ((snap(p.x) * 1e6).round() as i64, (snap(p.y) * 1e6).round() as i64);
            if let Some(h) = handles.get(&key) {
                return *h;
            }
            let h = cdt.insert(Pt { p: Point2::new(snap(p.x), snap(p.y)), owner }).expect("vertex insertion failed");
            handles.insert(key, h);
            h
        };
        // constraint polygons: the outline and the hulls of the obstacles to wires (a via
        // keepout is none), sampled every SAMPLE
        let blocking: Vec<(usize, Poly)> = layer_obstacles(b, layer).into_iter().filter(|&oi| b.obstacles[oi].kind != ObstacleKind::ViaKeepout).map(|oi| (oi, b.obstacles[oi].poly.convex_hull())).filter(|(_, h)| h.pts.len() >= 3).collect();
        let mut polygons: Vec<(Vec<V>, Option<usize>)> = vec![(b.outline.pts.clone(), None)];
        polygons.extend(blocking.iter().map(|(oi, h)| (h.pts.clone(), Some(*oi))));
        for (pts, owner) in polygons {
            for i in 0..pts.len() {
                let (a, c) = (pts[i], pts[(i + 1) % pts.len()]);
                let n = (a.dist(c) / SAMPLE).ceil().max(1.0) as usize;
                let mut prev = insert(&mut cdt, a, owner);
                for k in 1..=n {
                    let h = insert(&mut cdt, a.lerp(c, k as f64 / n as f64), owner);
                    if h != prev {
                        cdt.add_constraint_and_split(prev, h, |p| Pt { p: p.position(), owner });
                    }
                    prev = h;
                }
            }
        }
        // extract
        let mut verts = Vec::with_capacity(cdt.num_vertices());
        let mut vmap: HashMap<spade::handles::FixedVertexHandle, usize> = HashMap::new();
        for vh in cdt.vertices() {
            let d = vh.data();
            vmap.insert(vh.fix(), verts.len());
            verts.push(Vertex { p: v(d.p.x, d.p.y), owner: d.owner, site: None });
        }
        let mut fmap: HashMap<spade::handles::FixedFaceHandle<spade::handles::InnerTag>, usize> = HashMap::new();
        let mut tris = Vec::with_capacity(cdt.num_inner_faces());
        for f in cdt.inner_faces() {
            let vs = f.vertices();
            let (a, bb, c) = (vmap[&vs[0].fix()], vmap[&vs[1].fix()], vmap[&vs[2].fix()]);
            let (a, bb, c) = if orient(verts[a].p, verts[bb].p, verts[c].p) < 0.0 { (a, c, bb) } else { (a, bb, c) };
            fmap.insert(f.fix(), tris.len());
            tris.push(Tri { verts: [a, bb, c], edges: [usize::MAX; 3], blocked: None, alive: true });
        }
        let mut edges = Vec::with_capacity(cdt.num_undirected_edges());
        let mut emap: HashMap<(usize, usize), usize> = HashMap::new();
        for e in cdt.undirected_edges() {
            let [va, vb] = e.vertices();
            let (a, bb) = (vmap[&va.fix()], vmap[&vb.fix()]);
            let (a, bb) = if a < bb { (a, bb) } else { (bb, a) };
            let mut faces = [None, None];
            let de = e.as_directed();
            for (k, f) in [de.face(), de.rev().face()].iter().enumerate() {
                if let Some(inner) = f.as_inner() {
                    faces[k] = fmap.get(&inner.fix()).copied();
                }
            }
            emap.insert((a, bb), edges.len());
            edges.push(Edge { a, b: bb, constraint: e.is_constraint_edge(), faces, len: verts[a].p.dist(verts[bb].p), alive: true });
        }
        for t in tris.iter_mut() {
            for k in 0..3 {
                let (a, bb) = (t.verts[k], t.verts[(k + 1) % 3]);
                t.edges[k] = emap[&(a.min(bb), a.max(bb))];
            }
        }
        // classify triangles: outside the board or inside an obstacle's hull (the constraint)
        let hull_of: FxHashMap<usize, &Poly> = blocking.iter().map(|(oi, h)| (*oi, h)).collect();
        let oindex = obstacle_index(b, &blocking.iter().map(|x| x.0).collect::<Vec<_>>());
        for t in tris.iter_mut() {
            let c = (verts[t.verts[0]].p + verts[t.verts[1]].p + verts[t.verts[2]].p) * (1.0 / 3.0);
            if !b.outline.contains(c) {
                t.blocked = Some(Block::Outside);
                continue;
            }
            if let Some(ob) = oindex.locate_in_envelope_intersecting(AABB::from_point([c.x, c.y])).find(|ob| hull_of[&ob.obstacle].contains(c)) {
                t.blocked = Some(Block::Obstacle(ob.obstacle));
            }
        }
        if tris.is_empty() {
            bail!("empty triangulation on layer {}", b.layers[layer].name);
        }
        let mut lt = LayerTri { layer, verts, edges, tris, vert_edges: Vec::new(), site_tri: vec![usize::MAX; sites.len()], tri_sites: Vec::new() };
        lt.vert_edges = vec![Vec::new(); lt.verts.len()];
        for ei in 0..lt.edges.len() {
            let (a, bb) = (lt.edges[ei].a, lt.edges[ei].b);
            lt.vert_edges[a].push(ei);
            lt.vert_edges[bb].push(ei);
        }
        for vi in 0..lt.verts.len() {
            lt.sort_vert_edges(vi);
        }
        lt.tri_sites = vec![Vec::new(); lt.tris.len()];
        let tri_index = RTree::bulk_load(
            (0..lt.tris.len())
                .filter(|&ti| lt.is_free(ti))
                .map(|ti| {
                    let (lo, hi) = crate::geom::bbox(&lt.tris[ti].verts.map(|x| lt.verts[x].p));
                    GeomWithData::new(Rectangle::from_corners([lo.x, lo.y], [hi.x, hi.y]), ti)
                })
                .collect::<Vec<_>>(),
        );
        for (si, &p) in sites.iter().enumerate() {
            if let Some(ti) = tri_index.locate_in_envelope_intersecting(AABB::from_point([p.x, p.y])).map(|o| o.data).find(|&ti| lt.contains(ti, p)) {
                lt.site_tri[si] = ti;
                lt.tri_sites[ti].push(si);
            }
        }
        Ok(lt)
    }

    /// A summary for the log: vertices, edges, free triangles, located via sites.
    pub fn stats(&self) -> String {
        let free = (0..self.tris.len()).filter(|&t| self.is_free(t)).count();
        let located = self.site_tri.iter().filter(|&&t| t != usize::MAX).count();
        format!("{} vertices, {} edges, {} triangles ({} free), {} of {} via sites inside", self.verts.len(), self.edges.len(), self.tris.len(), free, located, self.site_tri.len())
    }

    pub fn edge_mid(&self, e: usize) -> V {
        let ed = &self.edges[e];
        (self.verts[ed.a].p + self.verts[ed.b].p) * 0.5
    }

    /// The triangle on the other side of edge e from triangle t.
    pub fn across(&self, e: usize, t: usize) -> Option<usize> {
        let f = self.edges[e].faces;
        if f[0] == Some(t) {
            f[1]
        } else if f[1] == Some(t) {
            f[0]
        } else {
            None
        }
    }

    pub fn is_free(&self, t: usize) -> bool {
        self.tris[t].alive && self.tris[t].blocked.is_none()
    }

    /// Whether point p lies in triangle t (boundary included).
    pub fn contains(&self, t: usize, p: V) -> bool {
        let [a, b, c] = self.tris[t].verts.map(|x| self.verts[x].p);
        orient(a, b, p) >= 0.0 && orient(b, c, p) >= 0.0 && orient(c, a, p) >= 0.0
    }

    /// The edge joining vertices a and b, if any.
    pub fn edge_between(&self, a: usize, b: usize) -> Option<usize> {
        self.vert_edges[a].iter().copied().find(|&e| {
            let ed = &self.edges[e];
            (ed.a == a && ed.b == b) || (ed.a == b && ed.b == a)
        })
    }

    /// The other end of an edge.
    pub fn other(&self, e: usize, v: usize) -> usize {
        let ed = &self.edges[e];
        if ed.a == v {
            ed.b
        } else {
            ed.a
        }
    }

    fn sort_vert_edges(&mut self, vi: usize) {
        let p = self.verts[vi].p;
        let mut es = std::mem::take(&mut self.vert_edges[vi]);
        es.sort_by(|&x, &y| {
            let ax = (self.verts[self.other(x, vi)].p - p).angle();
            let ay = (self.verts[self.other(y, vi)].p - p).angle();
            ax.partial_cmp(&ay).unwrap()
        });
        self.vert_edges[vi] = es;
    }

    /// A new vertex for the via or branch node at `site`.
    pub(crate) fn add_vertex(&mut self, p: V, site: usize) -> usize {
        self.verts.push(Vertex { p, owner: None, site: Some(site) });
        self.vert_edges.push(Vec::new());
        self.verts.len() - 1
    }

    pub(crate) fn add_edge(&mut self, a: usize, b: usize) -> usize {
        let len = self.verts[a].p.dist(self.verts[b].p);
        self.edges.push(Edge { a, b, constraint: false, faces: [None, None], len, alive: true });
        let e = self.edges.len() - 1;
        self.vert_edges[a].push(e);
        self.vert_edges[b].push(e);
        self.sort_vert_edges(a);
        self.sort_vert_edges(b);
        e
    }

    pub(crate) fn kill_edge(&mut self, e: usize) {
        self.edges[e].alive = false;
        self.edges[e].faces = [None, None];
        let (a, b) = (self.edges[e].a, self.edges[e].b);
        self.vert_edges[a].retain(|&x| x != e);
        self.vert_edges[b].retain(|&x| x != e);
    }

    /// Add a free triangle on three vertices whose edges exist; returns its index.
    pub(crate) fn add_tri(&mut self, vs: [usize; 3]) -> usize {
        let [a, b, c] = vs;
        let (a, b, c) = if orient(self.verts[a].p, self.verts[b].p, self.verts[c].p) < 0.0 { (a, c, b) } else { (a, b, c) };
        let verts = [a, b, c];
        let edges = [0, 1, 2].map(|k| self.edge_between(verts[k], verts[(k + 1) % 3]).expect("triangle edge missing"));
        self.tris.push(Tri { verts, edges, blocked: None, alive: true });
        self.tri_sites.push(Vec::new());
        let t = self.tris.len() - 1;
        for e in edges {
            let f = &mut self.edges[e].faces;
            if f[0].is_none() {
                f[0] = Some(t);
            } else {
                f[1] = Some(t);
            }
        }
        t
    }

    /// Remove a triangle: its edges forget it, its via sites become homeless.
    pub(crate) fn kill_tri(&mut self, t: usize) -> Vec<usize> {
        self.tris[t].alive = false;
        for e in self.tris[t].edges {
            for f in self.edges[e].faces.iter_mut() {
                if *f == Some(t) {
                    *f = None;
                }
            }
        }
        for &s in &self.tri_sites[t] {
            self.site_tri[s] = usize::MAX;
        }
        std::mem::take(&mut self.tri_sites[t])
    }

    /// Put homeless via sites into the given triangles.
    pub(crate) fn rehome(&mut self, sites: &[usize], pts: &[V], tris: &[usize]) {
        for &s in sites {
            if let Some(&t) = tris.iter().find(|&&t| self.contains(t, pts[s])) {
                self.site_tri[s] = t;
                self.tri_sites[t].push(s);
            }
        }
    }

    /// Whether the edge between two free triangles is not locally Delaunay (the far vertex of
    /// one triangle lies inside the circumcircle of the other).
    pub fn should_flip(&self, e: usize) -> bool {
        let ed = &self.edges[e];
        if ed.constraint || !ed.alive {
            return false;
        }
        let (Some(t1), Some(t2)) = (ed.faces[0], ed.faces[1]) else { return false };
        if !self.is_free(t1) || !self.is_free(t2) {
            return false;
        }
        let far = |t: usize| self.tris[t].verts.into_iter().find(|&x| x != ed.a && x != ed.b).unwrap();
        let [a, b, c] = self.tris[t1].verts.map(|x| self.verts[x].p);
        let d = self.verts[far(t2)].p;
        // the quadrilateral must be convex for the flip to be possible
        let (p, q) = (self.verts[far(t1)].p, d);
        let (u, w) = (self.verts[ed.a].p, self.verts[ed.b].p);
        if orient(p, q, u) * orient(p, q, w) >= 0.0 {
            return false;
        }
        in_circle(a, b, c, d)
    }
}

/// Whether d lies strictly inside the circumcircle of the counter-clockwise triangle abc.
fn in_circle(a: V, b: V, c: V, d: V) -> bool {
    let (ax, ay) = (a.x - d.x, a.y - d.y);
    let (bx, by) = (b.x - d.x, b.y - d.y);
    let (cx, cy) = (c.x - d.x, c.y - d.y);
    let det = (ax * ax + ay * ay) * (bx * cy - cx * by) - (bx * bx + by * by) * (ax * cy - cx * ay) + (cx * cx + cy * cy) * (ax * by - bx * ay);
    det > 1e-12
}
