//! Board model derived from a DSN design: layers, pads with their copper polygons, nets with
//! design rules, keepouts, fixed wiring. This is what the router works on.

use crate::dsn::{Dsn, KeepoutKind, LayerKind, Shape, WireKind};
use crate::geom::{v, Poly, V};
use crate::rules::{Obj, RuleSet, Rules};
use anyhow::{anyhow, bail, Result};
use std::collections::HashMap;

pub type LayerId = usize;

/// Distance kept beyond every clearance, for rounding: the shapes are exact or slightly
/// larger than the copper, so this only covers floating point and the 0.1 um resolution of
/// the session file.
pub const MARGIN: f64 = 0.002;

#[derive(Debug, Clone)]
pub struct LayerInfo {
    pub name: String,
    pub signal: bool,
}

#[derive(Debug, Clone)]
pub struct Pad {
    pub reference: String,
    pub pin: String,
    pub net: Option<usize>,
    pub center: V,
    /// Copper polygon per layer (convex hull of the pad shape)
    pub shapes: Vec<(LayerId, Poly)>,
    pub through_hole: bool,
    /// widest wire that may leave this pad straight: the pad width, limited by the room to the
    /// nearest other-net pad on its layer
    pub neck: f64,
    /// where wires attach: the point of the pad nearest its centre at which a wire of the
    /// neck width keeps its clearance from all other copper
    pub anchor: V,
    /// the first pad of its copper: the pads of its net joined with it in copper (overlapping,
    /// or through the fixed wiring) are one copper with it
    pub joined: usize,
    /// the clearance of its padstack's own rule, if it has one
    pub clearance: Option<f64>,
    /// the box round that copper
    pub joined_box: (V, V),
}

/// A wire end at no pad (at a via or a branch node).
pub const NO_PAD: usize = usize::MAX;

/// A wire as copper sees it: its net and the copper of the pads it ends at (`Pad::joined`, or
/// `NO_PAD`). It may touch the copper of its net except the pads it does not end at: it keeps
/// its clearance from those as from other copper, since copper between it and such a pad
/// would join pads it does not connect (a solder bridge in reflow); so it also leaves its own
/// pads straight, between their neighbours.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Who {
    pub net: usize,
    pub ends: [usize; 2],
}

impl Default for Who {
    fn default() -> Who {
        Who { net: 0, ends: [NO_PAD; 2] }
    }
}

/// how far from a pad's outline a wire leaving it keeps the pad's neck width (mm)
const NECK_REACH: f64 = 0.4;

/// Whether two wires leaving one pad in directions a and b (the outward normals of the sides
/// they cross) run side by side: less than a right angle apart, so the copper between them
/// would form an acute wedge. Wires of a rectangular pad may leave through any two different
/// sides; past that, the router branches off the wire already there (rubber band length
/// decides which). The tolerance takes sides at exactly a right angle as apart.
pub fn side_by_side(a: V, b: V) -> bool {
    a.dot(b) > 1e-6
}

impl Pad {
    pub fn name(&self) -> String {
        format!("{}-{}", self.reference, self.pin)
    }

    /// The direction a wire leaves this pad in when it crosses its outline on `layer` at p:
    /// the outward normal of the side of the outline nearest p.
    pub fn exit_dir(&self, layer: LayerId, p: V) -> Option<V> {
        let (_, poly) = self.shapes.iter().find(|(l, _)| *l == layer)?;
        let (a, b) = poly.edges().min_by(|x, y| crate::geom::point_seg_dist(p, x.0, x.1).total_cmp(&crate::geom::point_seg_dist(p, y.0, y.1)))?;
        let n = (b - a).perp().norm();
        Some(if n.dot((a + b) * 0.5 - self.center) < 0.0 { n * -1.0 } else { n })
    }

    /// Whether a wire leaving this pad is still necked at p, reaching `slack` further.
    pub fn necked_at(&self, p: V, slack: f64) -> bool {
        let (r, (lo, hi)) = (NECK_REACH + slack, self.joined_box);
        if p.x < lo.x - r || p.y < lo.y - r || p.x > hi.x + r || p.y > hi.y + r {
            return false;
        }
        self.shapes.first().map(|(_, poly)| poly.dist(p) < r).unwrap_or(false)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ObstacleKind {
    /// a pad (index into pads)
    Pad(usize),
    /// no copper (tracks and vias)
    Keepout,
    /// no vias
    ViaKeepout,
    /// no tracks
    WireKeepout,
    /// fixed track segment (ordinal)
    Wire(usize),
    /// fixed via (ordinal)
    Via(usize),
}

#[derive(Debug, Clone)]
pub struct Obstacle {
    /// None = all copper layers
    pub layer: Option<LayerId>,
    pub poly: Poly,
    pub kind: ObstacleKind,
    pub net: Option<usize>,
}

#[derive(Debug, Clone)]
pub struct ViaSpec {
    pub padstack: String,
    pub diameter: f64,
}

#[derive(Debug, Clone)]
pub struct ClassInfo {
    pub width: f64,
    pub via: ViaSpec,
}

#[derive(Debug, Clone)]
pub struct NetInfo {
    pub name: String,
    pub pads: Vec<usize>,
    pub class: usize,
    /// layers carrying a plane of this net
    pub plane_layers: Vec<LayerId>,
}

#[derive(Debug, Clone)]
pub struct Board {
    pub layers: Vec<LayerInfo>,
    pub outline: Poly,
    pub pads: Vec<Pad>,
    pub obstacles: Vec<Obstacle>,
    pub nets: Vec<NetInfo>,
    pub classes: Vec<ClassInfo>,
    /// the clearance rules of the design and of every class (same order as `classes`)
    pub rules: Rules,
}

fn shape_poly(s: &Shape) -> Option<Poly> {
    match s {
        Shape::Circle { diameter, center, .. } => Some(Poly::circle(v(center.x, center.y), diameter / 2.0, 24)),
        Shape::Rect { a, b, .. } => Some(Poly::rect(v(a.x, a.y), v(b.x, b.y))),
        Shape::Polygon { pts, width, .. } => {
            let p: Vec<V> = pts.iter().map(|p| v(p.x, p.y)).collect();
            if p.len() < 3 {
                return None;
            }
            let poly = Poly::new(p).circumscribe_arcs();
            if *width > 0.0 {
                Some(poly.convex_hull().offset_convex(width / 2.0, 4))
            } else {
                Some(poly)
            }
        }
        Shape::Path { pts, width, .. } => {
            let p: Vec<V> = pts.iter().map(|p| v(p.x, p.y)).collect();
            if p.is_empty() {
                return None;
            }
            Some(Poly::path_outline(&p, *width))
        }
    }
}

fn via_spec(d: &Dsn, name: &str) -> Result<ViaSpec> {
    let ps = d.padstacks.get(name).ok_or_else(|| anyhow!("via padstack {:?} not in library", name))?;
    let mut diameter: f64 = 0.0;
    for s in &ps.shapes {
        if let Shape::Circle { diameter: dd, .. } = s {
            diameter = diameter.max(*dd);
        } else if let Some(p) = shape_poly(s) {
            let (lo, hi) = p.bbox();
            diameter = diameter.max((hi.x - lo.x).max(hi.y - lo.y));
        }
    }
    Ok(ViaSpec { padstack: name.to_string(), diameter })
}

impl Board {
    pub fn layer_id(&self, name: &str) -> Option<LayerId> {
        self.layers.iter().position(|l| l.name == name)
    }

    pub fn signal_layers(&self) -> impl Iterator<Item = LayerId> + '_ {
        self.layers.iter().enumerate().filter(|(_, l)| l.signal).map(|(i, _)| i)
    }

    /// The radius of the largest via of the design.
    pub fn via_radius(&self) -> f64 {
        self.classes.iter().map(|c| c.via.diameter / 2.0).fold(0.0, f64::max)
    }

    /// Half the width of the widest wire of the design.
    pub fn widest_half(&self) -> f64 {
        self.classes.iter().map(|c| c.width / 2.0).fold(0.0, f64::max)
    }

    pub fn class_of(&self, net: usize) -> &ClassInfo {
        &self.classes[self.nets[net].class]
    }

    pub fn width_of(&self, net: usize) -> f64 {
        self.class_of(net).width
    }

    /// Clearance between an object of net `na` and one of net `nb` (None: no net).
    pub fn clearance(&self, na: Option<usize>, a: Obj, nb: Option<usize>, b: Obj) -> f64 {
        let class = |n: Option<usize>| n.map(|n| self.nets[n].class);
        self.rules.clearance(class(na), a, class(nb), b)
    }

    /// Clearance between an object of net `net` (None: any class) and type `obj` and obstacle
    /// `oi`: the larger of what the two ask for. A pad whose padstack has a rule of its own asks
    /// for that, and no typed rule names it: the object keeps its class's default from it.
    pub fn obstacle_clearance(&self, net: Option<usize>, obj: Obj, oi: usize) -> f64 {
        let o = &self.obstacles[oi];
        let kind = self.obstacle_obj(oi);
        let class = |n: Option<usize>| n.map(|n| self.nets[n].class);
        let own_rule = match o.kind {
            ObstacleKind::Pad(p) => self.pads[p].clearance,
            _ => None,
        };
        let ours = |c: Option<usize>| if own_rule.is_some() { self.rules.untyped(c) } else { self.rules.side(c, obj, kind) };
        let ours = match net {
            Some(_) => ours(class(net)),
            None => (0..self.classes.len()).map(|c| ours(Some(c))).fold(0.0, f64::max),
        };
        ours.max(own_rule.unwrap_or_else(|| self.rules.side(class(o.net), kind, obj)))
    }

    /// The rule type of an obstacle.
    pub fn obstacle_obj(&self, oi: usize) -> Obj {
        match self.obstacles[oi].kind {
            ObstacleKind::Pad(pi) if self.pads[pi].through_hole => Obj::Pin,
            ObstacleKind::Pad(_) => Obj::Smd,
            ObstacleKind::Wire(_) => Obj::Wire,
            ObstacleKind::Via(_) => Obj::Via,
            ObstacleKind::Keepout | ObstacleKind::ViaKeepout | ObstacleKind::WireKeepout => Obj::Area,
        }
    }

    /// Whether an obstacle is copper of the given net (a via may overlap it).
    pub fn own_copper(&self, oi: usize, net: usize) -> bool {
        let o = &self.obstacles[oi];
        o.net == Some(net) && matches!(o.kind, ObstacleKind::Pad(_) | ObstacleKind::Wire(_) | ObstacleKind::Via(_))
    }

    /// Whether a wire may touch an obstacle: copper of its net, but of the pads only those it
    /// ends at (see `Who`).
    pub fn touches(&self, oi: usize, who: Who) -> bool {
        let o = &self.obstacles[oi];
        o.net == Some(who.net)
            && match o.kind {
                ObstacleKind::Pad(p) => who.ends.contains(&self.pads[p].joined),
                ObstacleKind::Wire(_) | ObstacleKind::Via(_) => true,
                _ => false,
            }
    }

    /// A wire of `net` ending at the given pads (or `NO_PAD`).
    pub fn who(&self, net: usize, ends: [usize; 2]) -> Who {
        Who { net, ends: ends.map(|p| if p == NO_PAD { NO_PAD } else { self.pads[p].joined }) }
    }

    /// The wire as copper within the box lo..hi sees it: its end pads outside the box are no
    /// different from none (what the room and the space cache are keyed by).
    pub fn who_within(&self, who: Who, lo: V, hi: V) -> Who {
        let inside = |p: usize| {
            let (a, c) = self.pads[p].joined_box;
            a.x <= hi.x && c.x >= lo.x && a.y <= hi.y && c.y >= lo.y
        };
        Who { net: who.net, ends: who.ends.map(|p| if p != NO_PAD && inside(p) { p } else { NO_PAD }) }
    }

    /// Centre-line distance a wire, `half` its width wide on either side, keeps from the
    /// outline of obstacle `oi`; None where it may touch it (`touches`, a keepout of vias only).
    pub fn wire_margin(&self, who: Who, half: f64, oi: usize) -> Option<f64> {
        if self.touches(oi, who) || self.obstacles[oi].kind == ObstacleKind::ViaKeepout {
            return None;
        }
        Some(self.obstacle_clearance(Some(who.net), Obj::Wire, oi) + half + MARGIN)
    }

    /// Centre distance a wire keeps from a via of another net (None for its own net).
    pub fn wire_via_margin(&self, net: usize, half: f64, via_net: Option<usize>, radius: f64) -> Option<f64> {
        (via_net != Some(net)).then(|| self.clearance(Some(net), Obj::Wire, via_net, Obj::Via) + radius + half + MARGIN)
    }

    /// Centre distance of two wires (of one net: side by side, touching).
    pub fn wire_spacing(&self, na: usize, half_a: f64, nb: usize, half_b: f64) -> f64 {
        if na == nb {
            // wires of one net may touch but not overlap (they meet only at copper of their net,
            // see `Sketch::meet_at`)
            return half_a + half_b;
        }
        self.clearance(Some(na), Obj::Wire, Some(nb), Obj::Wire) + half_a + half_b + MARGIN
    }

    /// Centre-line distance a wire keeps from the board outline.
    pub fn wire_edge_margin(&self, net: usize, half: f64) -> f64 {
        self.clearance(Some(net), Obj::Wire, None, Obj::Area) + half + MARGIN
    }

    /// Distance a via of radius r keeps from the outline of an obstacle (None where it may
    /// overlap it: its own copper), for a via of `net`, or of any class when the net is not
    /// known yet.
    pub fn via_margin(&self, net: Option<usize>, radius: f64, oi: usize) -> Option<f64> {
        let o = &self.obstacles[oi];
        if net.is_some_and(|n| self.own_copper(oi, n)) || o.kind == ObstacleKind::WireKeepout {
            return None;
        }
        Some(self.obstacle_clearance(net, Obj::Via, oi) + radius + MARGIN)
    }

    /// Distance a via keeps from the board outline (any class).
    pub fn via_edge_margin(&self, radius: f64) -> f64 {
        (0..self.classes.len()).map(|c| self.rules.clearance(Some(c), Obj::Via, None, Obj::Area)).fold(0.0, f64::max) + radius + MARGIN
    }

    /// Centre distance of two vias of different nets (any classes).
    pub fn via_spacing(&self, radius: f64) -> f64 {
        let n = self.classes.len();
        let c = (0..n).flat_map(|a| (0..n).map(move |b| (a, b))).map(|(a, b)| self.rules.clearance(Some(a), Obj::Via, Some(b), Obj::Via)).fold(0.0, f64::max);
        c + 2.0 * radius + MARGIN
    }

    /// The pads of one net joined in copper, directly or through the fixed wiring of the net
    /// (wires and vias the router keeps), are one copper (`Pad::joined`).
    fn join_pads(&mut self) {
        // pads first, then the fixed copper
        let fixed: Vec<usize> = (0..self.obstacles.len()).filter(|&oi| matches!(self.obstacles[oi].kind, ObstacleKind::Wire(_) | ObstacleKind::Via(_)) && self.obstacles[oi].net.is_some()).collect();
        let n = self.pads.len();
        let mut first: Vec<usize> = (0..n + fixed.len()).collect();
        fn root(first: &mut [usize], mut p: usize) -> usize {
            while first[p] != p {
                first[p] = first[first[p]];
                p = first[p];
            }
            p
        }
        // every item as (net, its copper per layer: None on all layers)
        type Copper<'a> = (Option<usize>, Vec<(Option<LayerId>, &'a Poly)>);
        let items: Vec<Copper> = self
            .pads
            .iter()
            .map(|p| (p.net, p.shapes.iter().map(|(l, q)| (Some(*l), q)).collect()))
            .chain(fixed.iter().map(|&oi| (self.obstacles[oi].net, vec![(self.obstacles[oi].layer, &self.obstacles[oi].poly)])))
            .collect();
        let boxes: Vec<(V, V)> = items.iter().map(|(_, cu)| crate::geom::bbox(&cu.iter().flat_map(|(_, q)| q.pts.iter().copied()).collect::<Vec<V>>())).collect();
        let touch = |a: &Poly, b: &Poly| a.edges().any(|(p, q)| b.seg_dist(p, q) <= 0.0) || b.edges().any(|(p, q)| a.seg_dist(p, q) <= 0.0);
        for i in 0..items.len() {
            for j in i + 1..items.len() {
                let ((ni, ci), (nj, cj)) = (&items[i], &items[j]);
                let (a, b) = (boxes[i], boxes[j]);
                if ni.is_none() || ni != nj || a.0.x > b.1.x || b.0.x > a.1.x || a.0.y > b.1.y || b.0.y > a.1.y {
                    continue;
                }
                let shared = |l: Option<LayerId>, m: Option<LayerId>| l.is_none() || m.is_none() || l == m;
                if ci.iter().any(|(l, qi)| cj.iter().any(|(m, qj)| shared(*l, *m) && touch(qi, qj))) {
                    let (ri, rj) = (root(&mut first, i), root(&mut first, j));
                    first[ri.max(rj)] = ri.min(rj);
                }
            }
        }
        // a pad is joined with the first pad of its copper (the root: the least item, and the
        // pads come first); the box is of that copper's pads
        let joined: Vec<usize> = (0..n).map(|p| root(&mut first, p)).collect();
        let mut group_box = boxes[..n].to_vec();
        for p in 0..n {
            let (b, g) = (boxes[p], &mut group_box[joined[p]]);
            *g = (V { x: g.0.x.min(b.0.x), y: g.0.y.min(b.0.y) }, V { x: g.1.x.max(b.1.x), y: g.1.y.max(b.1.y) });
        }
        for (p, pad) in self.pads.iter_mut().enumerate() {
            pad.joined = joined[p];
            pad.joined_box = group_box[joined[p]];
        }
    }

    /// Neck widths: the widest wire that leaves a pad straight from its centre and keeps its
    /// clearance from the other pads beside it (of its net too, see `Who`) and from wires as
    /// wide leaving them (never below the narrowest class width).
    fn necks(&mut self) {
        let narrowest = self.classes.iter().map(|c| c.width).fold(f64::INFINITY, f64::min);
        let pad_obs: Vec<usize> = (0..self.obstacles.len()).filter(|&oi| matches!(self.obstacles[oi].kind, ObstacleKind::Pad(_)) && self.obstacles[oi].layer.is_some()).collect();
        let tree = rstar::RTree::bulk_load(
            pad_obs
                .iter()
                .map(|&oi| {
                    let (lo, hi) = self.obstacles[oi].poly.bbox();
                    crate::tri::ObsBox { obstacle: oi, bb: rstar::AABB::from_corners([lo.x, lo.y], [hi.x, hi.y]) }
                })
                .collect(),
        );
        // copper further from a pad's centre than this leaves room for the widest wire, and a
        // wire as wide leaving it too
        let reach = crate::tri::covering(4.0 * self.widest_half() + self.rules.max_clearance() + MARGIN);
        let mut necks = vec![f64::INFINITY; self.pads.len()];
        for (pi, p) in self.pads.iter().enumerate() {
            let (Some((layer, _)), Some(net)) = (p.shapes.first(), p.net) else { continue };
            let env = rstar::AABB::from_corners([p.center.x - reach, p.center.y - reach], [p.center.x + reach, p.center.y + reach]);
            let mut neck = f64::INFINITY;
            for ob in tree.locate_in_envelope_intersecting(env) {
                let o = &self.obstacles[ob.obstacle];
                if o.layer != Some(*layer) {
                    continue;
                }
                // (none for the pad's own copper)
                let Some(m) = self.wire_margin(self.who(net, [pi, NO_PAD]), 0.0, ob.obstacle) else { continue };
                // the other pad is sampled copper: its samples' disks must fit (see tri::covering),
                // with room to spare for rounding
                neck = neck.min(2.0 * (crate::tri::covered(o.poly.dist(p.center)) - m - MARGIN));
                // and a wire leaving the other pad, necked as much, keeps its clearance too
                if let ObstacleKind::Pad(pj) = o.kind {
                    let c = self.clearance(Some(net), Obj::Wire, o.net, Obj::Wire);
                    neck = neck.min(p.center.dist(self.pads[pj].center) - c - MARGIN);
                }
            }
            necks[pi] = neck.max(narrowest);
        }
        for (p, n) in self.pads.iter_mut().zip(necks) {
            p.neck = n;
        }
    }

    /// Anchors: where the centre of a pad is too close to other copper for a wire of its neck
    /// width (by the measure the neck is taken with), the nearest point of the pad that is not,
    /// searched on rings of growing radius.
    fn anchors(&mut self) {
        const RING_STEP: f64 = 0.005;
        const RING_POINTS: usize = 72;
        let mut anchors: Vec<V> = self.pads.iter().map(|p| p.center).collect();
        for (pi, p) in self.pads.iter().enumerate() {
            let (Some((_, poly)), Some(net)) = (p.shapes.first(), p.net) else { continue };
            let half = self.width_of(net).min(p.neck) / 2.0;
            let layers: Vec<LayerId> = p.shapes.iter().map(|s| s.0).collect();
            // the anchor lies in the pad: no further from its centre than this
            let reach = poly.pts.iter().map(|q| q.dist(p.center)).fold(0.0, f64::max);
            // as for the neck: the copper is sampled, so the disks of its samples must keep the
            // margin, with room to spare for rounding (none for the pad's own copper)
            let near: Vec<(usize, f64)> = (0..self.obstacles.len())
                .filter(|&oi| self.obstacles[oi].layer.is_none_or(|l| layers.contains(&l)))
                .filter_map(|oi| self.wire_margin(self.who(net, [pi, NO_PAD]), half, oi).map(|m| (oi, m + MARGIN)))
                .filter(|&(oi, m)| self.obstacles[oi].poly.dist(p.center) < crate::tri::covering(m) + reach)
                .collect();
            let edge = self.wire_edge_margin(net, half) + MARGIN;
            let clear = |q: V| crate::tri::covered(self.outline.edge_dist(q)) >= edge && near.iter().all(|&(oi, m)| crate::tri::covered(self.obstacles[oi].poly.dist(q)) >= m);
            if clear(p.center) {
                continue;
            }
            let rings = (reach / RING_STEP).ceil() as usize;
            let found = (1..=rings).find_map(|k| {
                let r = k as f64 * RING_STEP;
                (0..RING_POINTS).map(|j| p.center + V { x: r, y: 0.0 }.rotate(360.0 * j as f64 / RING_POINTS as f64)).find(|&q| poly.contains(q) && clear(q))
            });
            if let Some(q) = found {
                anchors[pi] = q;
            }
        }
        for (p, a) in self.pads.iter_mut().zip(anchors) {
            p.anchor = a;
        }
    }

    pub fn from_dsn(d: &Dsn) -> Result<Board> {
        // layers: copper layers in index order
        let layers: Vec<LayerInfo> = d
            .layers
            .iter()
            .map(|l| LayerInfo { name: l.name.clone(), signal: l.kind == LayerKind::Signal })
            .collect();
        let lnames: Vec<String> = layers.iter().map(|l| l.name.clone()).collect();
        let lsignal: Vec<bool> = layers.iter().map(|l| l.signal).collect();
        let nlayers = layers.len();
        let layer_id = |name: &str| lnames.iter().position(|l| l == name);
        let all_layers: Vec<LayerId> = (0..nlayers).collect();
        let layers_of = |shape_layer: &str| -> Vec<LayerId> {
            match shape_layer {
                "pcb" | "signal" | "all" => all_layers.clone(),
                "power" => lsignal.iter().enumerate().filter(|(_, s)| !**s).map(|(i, _)| i).collect(),
                n => layer_id(n).map(|i| vec![i]).unwrap_or_default(),
            }
        };

        // the obstacles of a keepout (placement keepouts are none), mapped to the board
        let keepout = |k: &crate::dsn::Keepout, to_board: &dyn Fn(V) -> V, map_layer: &dyn Fn(LayerId) -> LayerId| -> Vec<Obstacle> {
            let kind = match k.kind {
                KeepoutKind::All => ObstacleKind::Keepout,
                KeepoutKind::Via => ObstacleKind::ViaKeepout,
                KeepoutKind::Wire => ObstacleKind::WireKeepout,
                KeepoutKind::Place => return Vec::new(),
            };
            let Some(local) = shape_poly(&k.shape) else { return Vec::new() };
            let poly = Poly::new(local.pts.iter().map(|&p| to_board(p)).collect());
            let ls = layers_of(k.shape.layer());
            if ls.len() == nlayers {
                vec![Obstacle { layer: None, poly, kind, net: None }]
            } else {
                ls.into_iter().map(|li| Obstacle { layer: Some(map_layer(li)), poly: poly.clone(), kind, net: None }).collect()
            }
        };

        let outline = Poly::new(d.boundary.iter().map(|p| v(p.x, p.y)).collect());
        if outline.pts.len() < 3 {
            bail!("board boundary has fewer than 3 points");
        }

        // classes
        let default_width = d.rule.width.ok_or_else(|| anyhow!("the design rule gives no wire width"))?;
        let default_via = via_spec(d, d.via_padstacks.first().ok_or_else(|| anyhow!("the design names no via padstack"))?)?;
        let mut classes = Vec::new();
        let mut class_rules = Vec::new();
        let mut net_class: HashMap<String, usize> = HashMap::new();
        for c in &d.classes {
            let via = match c.use_via.first() {
                Some(n) => via_spec(d, n)?,
                None => default_via.clone(),
            };
            let ci = classes.len();
            classes.push(ClassInfo { width: c.rule.width.unwrap_or(default_width), via });
            class_rules.push(RuleSet::from_dsn(&c.rule));
            for n in &c.nets {
                net_class.insert(n.clone(), ci);
            }
        }
        // nets of no class follow the design's rules
        let default_class = classes.len();
        classes.push(ClassInfo { width: default_width, via: default_via.clone() });
        class_rules.push(RuleSet::default());
        let pad_rules: Vec<f64> = d.padstacks.values().filter_map(|p| p.clearance).collect();
        let rules = Rules::new(&RuleSet::from_dsn(&d.rule), &class_rules, &pad_rules);

        // nets
        let mut nets: Vec<NetInfo> = Vec::new();
        let mut net_index: HashMap<String, usize> = HashMap::new();
        for n in &d.nets {
            if n.name.is_empty() {
                continue;
            }
            net_index.insert(n.name.clone(), nets.len());
            nets.push(NetInfo {
                name: n.name.clone(),
                pads: Vec::new(),
                class: *net_class.get(&n.name).unwrap_or(&default_class),
                plane_layers: Vec::new(),
            });
        }
        for pl in &d.planes {
            if let Some(&ni) = net_index.get(&pl.net) {
                for li in layers_of(pl.shape.layer()) {
                    nets[ni].plane_layers.push(li);
                }
            }
        }

        // pin -> net
        let mut pin_net: HashMap<(String, String), usize> = HashMap::new();
        for n in &d.nets {
            if let Some(&ni) = net_index.get(&n.name) {
                for (r, p) in &n.pins {
                    pin_net.insert((r.clone(), p.clone()), ni);
                }
            }
        }

        // pads
        let mut pads: Vec<Pad> = Vec::new();
        let mut obstacles: Vec<Obstacle> = Vec::new();
        for place in &d.places {
            let image = d.images.get(&place.image).ok_or_else(|| anyhow!("image {:?} of {} not in library", place.image, place.reference))?;
            let origin = v(place.at.x, place.at.y);
            // image -> board transform: optional mirror for the back side, then rotation, then translation
            let xform = |p: V| -> V {
                let p = if place.front { p } else { v(-p.x, p.y) };
                p.rotate(place.rotation) + origin
            };
            let map_layer = |li: LayerId| -> LayerId {
                if place.front {
                    li
                } else {
                    // back side: outer layers swap, inner layers mirror in order
                    nlayers - 1 - li
                }
            };
            for pin in &image.pins {
                let ps = d.padstacks.get(&pin.padstack).ok_or_else(|| anyhow!("padstack {:?} of {} not in library", pin.padstack, place.reference))?;
                let net = pin_net.get(&(place.reference.clone(), pin.id.clone())).copied();
                let center = xform(v(pin.at.x, pin.at.y));
                let mut shapes: Vec<(LayerId, Poly)> = Vec::new();
                for s in &ps.shapes {
                    let Some(local) = shape_poly(s) else { continue };
                    // shape is relative to the pin: rotate by the pin rotation, then by the placement
                    let local = local.rotate(pin.rotate);
                    let local = local.translate(v(pin.at.x, pin.at.y));
                    let world = Poly::new(local.pts.iter().map(|&p| xform(p)).collect()).convex_hull();
                    for li in layers_of(s.layer()) {
                        shapes.push((map_layer(li), world.clone()));
                    }
                }
                let layer_count = shapes.iter().map(|(l, _)| *l).collect::<std::collections::HashSet<_>>().len();
                let through_hole = layer_count >= nlayers && nlayers > 1;
                let pi = pads.len();
                for (li, poly) in &shapes {
                    obstacles.push(Obstacle { layer: Some(*li), poly: poly.clone(), kind: ObstacleKind::Pad(pi), net });
                }
                if let Some(ni) = net {
                    nets[ni].pads.push(pi);
                }
                pads.push(Pad { reference: place.reference.clone(), pin: pin.id.clone(), net, center, shapes, through_hole, neck: f64::INFINITY, anchor: center, joined: pi, joined_box: (center, center), clearance: ps.clearance });
            }
            // image keepouts are in the image's coordinates, like its pins
            for k in &image.keepouts {
                obstacles.extend(keepout(k, &xform, &map_layer));
            }
        }
        for k in &d.keepouts {
            obstacles.extend(keepout(k, &|p| p, &|li| li));
        }

        // fixed wiring
        let mut n_wires = 0usize;
        let mut n_vias = 0usize;
        for w in &d.wires {
            if w.kind == WireKind::Route {
                // routed wires (type route, not fix or protect) are the router's to replace
                continue;
            }
            let Some(li) = layer_id(&w.layer) else { continue };
            let net = net_index.get(&w.net).copied();
            for seg in w.pts.windows(2) {
                let a = v(seg[0].x, seg[0].y);
                let b = v(seg[1].x, seg[1].y);
                obstacles.push(Obstacle { layer: Some(li), poly: Poly::path_outline(&[a, b], w.width), kind: ObstacleKind::Wire(n_wires), net });
                n_wires += 1;
            }
        }
        for via in &d.vias {
            if via.kind == WireKind::Route {
                continue;
            }
            let spec = via_spec(d, &via.padstack)?;
            let at = v(via.at.x, via.at.y);
            let net = net_index.get(&via.net).copied();
            obstacles.push(Obstacle { layer: None, poly: Poly::circle(at, spec.diameter / 2.0, 24), kind: ObstacleKind::Via(n_vias), net });
            n_vias += 1;
        }

        let mut board = Board { layers, outline, pads, obstacles, nets, classes, rules };
        board.join_pads();
        board.necks();
        board.anchors();
        Ok(board)
    }
}

