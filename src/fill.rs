//! Copper grown into the free room of a layer: every net takes the part of the layer nearer to
//! its copper than to any other copper by the clearance between them, so that only the gaps
//! between the nets stay free (as on a board made by isolation milling).
//!
//! The copper of the layer (wires as centre points with their half width, vias as centre
//! points with their radius, pads and fixed wiring as outline points) is sampled finely; a
//! point p of net A is filled when, for every point b of another net B,
//! `|pb| - r_b >= |pa| - r_a + g` for the point a of A whose Voronoi cell holds p (g: the
//! clearance between the fill and b's copper, at least that between two wires of A and B).
//! Then the fills of A and B are at least that apart, and a fill keeps its clearance from
//! the copper of other nets: the distances to the sampled copper are 1-Lipschitz. Each such
//! region is the convex side of a hyperbola branch; the tangent at its vertex (perpendicular
//! to ab) bounds it from the safe side, so a cell is clipped by half-planes. The cells of a
//! net are merged, the board outside its edge clearance and the keepouts and copper of no
//! net with their clearance cut out, and the parts cut off from the net's copper dropped.

use crate::board::{Board, LayerId, ObstacleKind, MARGIN};
use crate::embed::{Embedding, Piece};
use crate::geom::{Poly, V};
use crate::rules::Obj;
use i_overlay::core::fill_rule::FillRule;
use i_overlay::core::overlay_rule::OverlayRule;
use i_overlay::float::single::SingleFloatOverlay;
use rayon::prelude::*;
use rstar::primitives::GeomWithData;
use rstar::RTree;
use rustc_hash::FxHashMap as HashMap;
use spade::{DelaunayTriangulation, HasPosition, Point2, Triangulation};

/// The copper a net grew into on a layer: shapes, each its outline followed by its holes.
#[derive(Debug, Clone)]
pub struct Fill {
    pub net: usize,
    pub layer: LayerId,
    pub shapes: Vec<Vec<Vec<V>>>,
}

/// A sampled point of copper: its net (None: the frame around the board), the half width of
/// the copper around it, its type and the obstacle it is on (for its clearance rule).
#[derive(Clone, Copy)]
struct Site {
    p: V,
    r: f64,
    net: Option<usize>,
    obj: Obj,
    obstacle: Option<usize>,
}

struct Pt {
    p: Point2<f64>,
    site: usize,
}

impl HasPosition for Pt {
    type Scalar = f64;
    fn position(&self) -> Point2<f64> {
        self.p
    }
}

type Contour = Vec<[f64; 2]>;

/// How far every cell grows before the cells of a net are merged: neighbouring cells share
/// their edges only up to the rounding of the clipping, and would leave hairline seams.
const SEAM: f64 = MARGIN / 16.0;

fn contour(pts: &[V]) -> Contour {
    let c: Contour = pts.iter().map(|p| [p.x, p.y]).collect();
    if crate::geom::signed_area(pts) < 0.0 {
        c.into_iter().rev().collect()
    } else {
        c
    }
}

/// The centre line of a piece as points at most `step` apart (its arcs followed).
fn centre_line(pc: &Piece, step: f64) -> Vec<V> {
    let mut out = vec![pc.pts[0]];
    for i in 0..pc.pts.len() - 1 {
        let (a, b) = (pc.pts[i], pc.pts[i + 1]);
        match pc.arcs.iter().find(|r| r.lo <= i && i < r.hi) {
            Some(arc) => {
                let (p, q) = (a - arc.c, b - arc.c);
                let sweep = p.cross(q).atan2(p.dot(q));
                let n = (sweep.abs() * arc.r / step).ceil().max(1.0) as usize;
                out.extend((1..=n).map(|k| arc.c + p.rotate((sweep * k as f64 / n as f64).to_degrees())));
            }
            None => {
                let n = (a.dist(b) / step).ceil().max(1.0) as usize;
                out.extend((1..=n).map(|k| a.lerp(b, k as f64 / n as f64)));
            }
        }
    }
    out
}

/// The outline of a polygon as points at most `step` apart.
fn outline(poly: &Poly, step: f64) -> Vec<V> {
    poly.edges().flat_map(|(a, b)| {
        let n = (a.dist(b) / step).ceil().max(1.0) as usize;
        (0..n).map(move |k| a.lerp(b, k as f64 / n as f64))
    }).collect()
}

/// The area within `d` of the edges of a polygon: a quadrilateral along every edge and a
/// polygon containing the circle at every corner.
fn band(poly: &Poly, d: f64) -> Vec<Contour> {
    let mut out = Vec::new();
    for (a, b) in poly.edges() {
        if a.dist(b) > 0.0 {
            let n = (b - a).norm().perp() * d;
            out.push(contour(&[a + n, a - n, b - n, b + n]));
        }
        out.push(contour(&Poly::circle(a, d, 16).pts));
    }
    out
}

/// The part of a convex polygon on the side of the line through m normal to u that u points
/// away from.
fn clip(cell: &[V], m: V, u: V) -> Vec<V> {
    let mut out = Vec::with_capacity(cell.len() + 1);
    for i in 0..cell.len() {
        let (p, q) = (cell[i], cell[(i + 1) % cell.len()]);
        let (dp, dq) = ((p - m).dot(u), (q - m).dot(u));
        if dp <= 0.0 {
            out.push(p);
        }
        if (dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0) {
            out.push(p.lerp(q, dp / (dp - dq)));
        }
    }
    out
}

/// Whether a shape (its outline and holes) holds any of the points.
fn holds_any(shape: &[Vec<V>], pts: &[V]) -> bool {
    let polys: Vec<Poly> = shape.iter().map(|c| Poly::new(c.clone())).collect();
    let (lo, hi) = polys[0].bbox();
    pts.iter().any(|p| p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y && polys.iter().filter(|c| c.contains(*p)).count() % 2 == 1)
}

/// The copper of `layer` grown into its free room, per net.
pub fn fill(b: &Board, emb: &Embedding, layer: LayerId) -> Vec<Fill> {
    // sampled this finely, a distance to copper is too large by less than MARGIN / 2 (the
    // sagitta of the sample step seen from the nearest clearance)
    let step = (4.0 * b.rules.min_clearance().max(MARGIN) * MARGIN).sqrt();
    let mut sites: Vec<Site> = Vec::new();
    for w in &emb.wires {
        let net = Some(w.who.net);
        for pc in w.pieces.iter().filter(|pc| pc.layer == layer && !pc.pts.is_empty()) {
            sites.extend(centre_line(pc, step).into_iter().map(|p| Site { p, r: pc.width / 2.0, net, obj: Obj::Wire, obstacle: None }));
        }
        let r = b.class_of(w.who.net).via.diameter / 2.0;
        sites.extend(w.vias.iter().map(|v| Site { p: v.at, r, net, obj: Obj::Via, obstacle: None }));
    }
    let on_layer = |oi: usize| b.obstacles[oi].layer.is_none_or(|l| l == layer);
    for oi in (0..b.obstacles.len()).filter(|&oi| on_layer(oi)) {
        let o = &b.obstacles[oi];
        if o.net.is_some() && matches!(o.kind, ObstacleKind::Pad(_) | ObstacleKind::Wire(_) | ObstacleKind::Via(_)) {
            sites.extend(outline(&o.poly, step).into_iter().map(|p| Site { p, r: 0.0, net: o.net, obj: b.obstacle_obj(oi), obstacle: Some(oi) }));
        }
    }
    // a frame around the board, farther from it than any point of it is from its copper: every
    // cell of copper is bounded, and no point of the board is in a cell of the frame
    let (lo, hi) = b.outline.bbox();
    let d = 2.0 * lo.dist(hi);
    for p in [V { x: lo.x - d, y: lo.y - d }, V { x: hi.x + d, y: lo.y - d }, V { x: hi.x + d, y: hi.y + d }, V { x: lo.x - d, y: hi.y + d }] {
        sites.push(Site { p, r: 0.0, net: None, obj: Obj::Area, obstacle: None });
    }
    let Ok(dt) = DelaunayTriangulation::<Pt>::bulk_load(sites.iter().enumerate().map(|(i, s)| Pt { p: Point2::new(s.p.x, s.p.y), site: i }).collect()) else {
        return Vec::new();
    };
    // the Voronoi cell of every copper site, cut to the board's box
    let mut cells: Vec<(usize, Vec<V>)> = Vec::new();
    for vh in dt.vertices() {
        let si = vh.data().site;
        if sites[si].net.is_none() {
            continue;
        }
        let c = sites[si].p;
        let mut cell: Vec<V> = Vec::new();
        for e in vh.out_edges() {
            let Some(f) = e.face().as_inner() else { continue };
            let [p, q, r] = f.vertices().map(|v| V { x: v.position().x, y: v.position().y });
            let (bq, cr) = (q - p, r - p);
            let d = 2.0 * bq.cross(cr);
            cell.push(p + V { x: cr.y * bq.len2() - bq.y * cr.len2(), y: bq.x * cr.len2() - cr.x * bq.len2() } * (1.0 / d));
        }
        cell.sort_by(|x, y| (*x - c).angle().total_cmp(&(*y - c).angle()));
        for (m, u) in [(lo, V { x: -1.0, y: 0.0 }), (lo, V { x: 0.0, y: -1.0 }), (hi, V { x: 1.0, y: 0.0 }), (hi, V { x: 0.0, y: 1.0 })] {
            cell = clip(&cell, m, u);
        }
        if cell.len() >= 3 {
            cells.push((si, cell));
        }
    }
    let tree = RTree::bulk_load(sites.iter().enumerate().filter(|(_, s)| s.net.is_some()).map(|(i, s)| GeomWithData::new([s.p.x, s.p.y], i)).collect());
    let reach = b.rules.max_clearance() + MARGIN + 2.0 * sites.iter().map(|s| s.r).fold(0.0, f64::max);
    // every cell clipped by the hyperbola tangents of the other nets' copper near it
    let clipped: Vec<(usize, Vec<V>)> = cells
        .into_par_iter()
        .filter_map(|(si, mut cell)| {
            let a = sites[si];
            let na = a.net?;
            let radius = cell.iter().map(|p| p.dist(a.p)).fold(0.0, f64::max);
            let within = 2.0 * radius + reach;
            for x in tree.locate_within_distance([a.p.x, a.p.y], within * within) {
                let o = sites[x.data];
                let Some(nb) = o.net.filter(|&nb| nb != na) else { continue };
                let wires = b.clearance(Some(na), Obj::Wire, Some(nb), Obj::Wire);
                let copper = match o.obstacle {
                    Some(oi) => b.obstacle_clearance(Some(na), Obj::Wire, oi),
                    None => b.clearance(Some(na), Obj::Wire, Some(nb), o.obj),
                };
                let k = wires.max(copper) + o.r - a.r + MARGIN + SEAM;
                let ab = a.p.dist(o.p);
                let u = (o.p - a.p) * (1.0 / ab);
                cell = clip(&cell, a.p + u * ((ab - k) / 2.0), u);
                if cell.len() < 3 {
                    return None;
                }
            }
            // (points the clipping left closer than rounding are one)
            cell.dedup_by(|p, q| p.dist(*q) < SEAM / 4.0);
            (cell.len() >= 3).then(|| (na, Poly::new(cell).offset_convex(SEAM, 1).pts))
        })
        .collect();
    let mut per_net: HashMap<usize, Vec<Contour>> = HashMap::default();
    for (net, cell) in clipped {
        per_net.entry(net).or_default().push(contour(&cell));
    }
    // what no net may fill: the board's edge and the keepouts and copper of no net, each with
    // the clearance of the net's class
    let board = vec![contour(&b.outline.pts)];
    let mut forbidden: HashMap<usize, Vec<Contour>> = HashMap::default();
    let mut nets: Vec<(usize, Vec<Contour>)> = per_net.into_iter().collect();
    nets.sort_by_key(|n| n.0);
    let mut out = Vec::new();
    for (net, cells) in nets {
        let class = b.nets[net].class;
        let cut = forbidden.entry(class).or_insert_with(|| {
            let mut cut = band(&b.outline, b.clearance(Some(net), Obj::Wire, None, Obj::Area) + MARGIN);
            for oi in (0..b.obstacles.len()).filter(|&oi| on_layer(oi)) {
                let o = &b.obstacles[oi];
                let foreign = match o.kind {
                    ObstacleKind::Keepout | ObstacleKind::WireKeepout => true,
                    ObstacleKind::Pad(_) | ObstacleKind::Wire(_) | ObstacleKind::Via(_) => o.net.is_none(),
                    ObstacleKind::ViaKeepout => false,
                };
                if foreign {
                    cut.push(contour(&o.poly.pts));
                    cut.extend(band(&o.poly, b.obstacle_clearance(Some(net), Obj::Wire, oi) + MARGIN));
                }
            }
            cut
        });
        let grown = cells.overlay(&Vec::<Contour>::new(), OverlayRule::Subject, FillRule::NonZero);
        let grown = grown.overlay(&board, OverlayRule::Intersect, FillRule::NonZero);
        let grown = grown.overlay(cut, OverlayRule::Difference, FillRule::NonZero);
        let own: Vec<V> = sites.iter().filter(|s| s.net == Some(net)).map(|s| s.p).collect();
        let shapes: Vec<Vec<Vec<V>>> = grown
            .into_iter()
            .map(|shape| shape.into_iter().map(|c| c.into_iter().map(|[x, y]| V { x, y }).collect()).collect())
            .filter(|shape: &Vec<Vec<V>>| holds_any(shape, &own))
            .collect();
        if !shapes.is_empty() {
            out.push(Fill { net, layer, shapes });
        }
    }
    out
}
