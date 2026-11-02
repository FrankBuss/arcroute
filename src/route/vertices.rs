//! Vias and branch nodes as vertices of the triangulations: placing, moving and removing them.

use super::*;

/// How far a branch node that moves keeps from the far sides of the triangles around it (mm).
const NODE_CLEAR: f64 = 0.01;
/// Bisection steps of how far a branch node moves.
const MOVE_BISECTIONS: usize = 12;

impl Router<'_> {
    /// Place a new branch node on wire `w` between its steps `i` and `i + 1` on `layer`: a new
    /// site there (inside the triangle, clear of its sides), the wire split at it. Returns the
    /// site, or None where it cannot go.
    pub(super) fn place_node(&mut self, layer: usize, w: usize, i: usize) -> Option<usize> {
        let t = &self.tris[layer];
        let ti = self.sketch.between(t, layer, w, i)?;
        let corners = t.tris[ti].verts.map(|v| t.verts[v].p);
        let centre = (corners[0] + corners[1] + corners[2]) * (1.0 / 3.0);
        // from the middle of the wire's piece towards the triangle's centre until it is clear
        // of the sides
        let mut p = self.branch_point(layer, w, i);
        for _ in 0..20 {
            if t.contains(ti, p) && (0..3).all(|k| point_seg_dist(p, corners[k], corners[(k + 1) % 3]) > crate::sketch::SITE_EDGE_GAP) {
                break;
            }
            p = p.lerp(centre, 0.25);
        }
        let site = self.add_site(p, layer, ti);
        if self.sketch.insert_node(&mut self.tris[layer], layer, site, &self.sites.pts, w, i) {
            Some(site)
        } else {
            // the site is no place for anything
            self.tris[layer].tri_sites[ti].retain(|&s| s != site);
            self.tris[layer].site_tri[site] = usize::MAX;
            None
        }
    }

    /// Move the branch node at `site` towards p, as far as the triangles around it stay
    /// triangles clear of it and it stays a junction (`junction_ok`). Returns where it was, or
    /// None where it does not move.
    pub fn move_node(&mut self, site: usize, p: V) -> Option<V> {
        let layer = (0..self.tris.len()).find(|&l| self.sketch.site_vertex[site][l] != usize::MAX)?;
        let net = self.sketch.wires[*self.sketch.site_wires[site].first()?].net;
        let t = &self.tris[layer];
        let v = self.sketch.site_vertex[site][layer];
        let from = t.verts[v].p;
        let mut faces: Vec<usize> = t.vert_edges[v].iter().flat_map(|&e| t.edges[e].faces).flatten().collect();
        faces.sort_unstable();
        faces.dedup();
        let fits = |q: V| {
            faces.iter().all(|&f| {
                let vs = t.tris[f].verts;
                let k = vs.iter().position(|&x| x == v).unwrap_or(0);
                let (a, b) = (t.verts[vs[(k + 1) % 3]].p, t.verts[vs[(k + 2) % 3]].p);
                orient(q, a, b) > 0.0 && point_seg_dist(q, a, b) > NODE_CLEAR
            }) && self.junction_ok(net, q)
        };
        // the farthest point of the way that fits (it fits at the start)
        let mut lo = if fits(p) { 1.0 } else { 0.0 };
        let mut hi = 1.0;
        for _ in 0..MOVE_BISECTIONS {
            if lo == 1.0 {
                break;
            }
            let mid = (lo + hi) / 2.0;
            if fits(from.lerp(p, mid)) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let to = from.lerp(p, lo);
        if to.dist(from) < 1e-6 {
            return None;
        }
        self.set_node(site, to);
        Some(from)
    }

    /// Put the branch node at `site` at p (where it was, or a place `move_node` found).
    pub fn set_node(&mut self, site: usize, p: V) {
        let Some(layer) = (0..self.tris.len()).find(|&l| self.sketch.site_vertex[site][l] != usize::MAX) else { return };
        let v = self.sketch.site_vertex[site][layer];
        let t = &mut self.tris[layer];
        let from = t.verts[v].p;
        let edges: Vec<usize> = t.vert_edges[v].clone();
        t.verts[v].p = p;
        for &e in &edges {
            t.edges[e].len = t.verts[t.edges[e].a].p.dist(t.verts[t.edges[e].b].p);
        }
        self.sites.pts[site] = p;
        self.sketch.moved_site(site, from, p, layer, &edges);
    }

    /// A new site at p, inside triangle `ti` of `layer` (a place for a branch node there; no
    /// via, it is in no other layer's triangles).
    fn add_site(&mut self, p: V, layer: usize, ti: usize) -> usize {
        let site = self.sites.pts.len();
        self.sites.pts.push(p);
        self.sites.blocking.push(0);
        self.sites.neighbors.push(Vec::new());
        self.sites.close.push(Vec::new());
        self.site_hist.push(0.0);
        self.sketch.add_site(p, self.tris.len());
        for (tl, t) in self.tris.iter_mut().enumerate() {
            t.site_tri.push(if tl == layer { ti } else { usize::MAX });
        }
        self.tris[layer].tri_sites[ti].push(site);
        site
    }

    /// Make the via at `site` a vertex of every signal layer, reserved for `net`.
    pub(super) fn place_via(&mut self, site: usize, net: usize) -> bool {
        for tl in 0..self.tris.len() {
            let ok = self.sketch.insert_via(&mut self.tris[tl], tl, site, &self.sites.pts);
            if !ok {
                for l in 0..tl {
                    if !self.sketch.remove_via(&mut self.tris[l], l, site, &self.sites.pts) {
                        self.orphans.push(site);
                    }
                }
                return false;
            }
        }
        self.sketch.set_site_net(site, Some(net));
        true
    }

    /// Bring the sketch back into a legal state after changes: remove the vertices of vias no
    /// wire uses, and rip up the cheapest wires (but `protect`) on edges the edits left
    /// without room.
    pub(super) fn settle(&mut self, protect: Option<usize>) {
        for _ in 0..50 {
            for s in std::mem::take(&mut self.orphans) {
                if self.sketch.site_net[s].is_none() {
                    for tl in 0..self.tris.len() {
                        // where it cannot go it stays a vertex without copper
                        self.sketch.remove_via(&mut self.tris[tl], tl, s, &self.sites.pts);
                    }
                }
            }
            let mut victims: Vec<usize> = Vec::new();
            for (tl, e) in self.sketch.take_touched() {
                let t = &self.tris[tl];
                if !t.edges[e].alive || self.sketch.edges[tl][e].crossings.is_empty() || self.sketch.room(self.board, t, tl, e, None, &Assume::default()) >= 0.0 {
                    continue;
                }
                if let Some((v, _)) = self.edge_victims(tl, e, None, protect) {
                    victims.extend(v);
                }
            }
            if victims.is_empty() {
                break;
            }
            self.rip_all(victims, &mut Found::default());
        }
    }
}
