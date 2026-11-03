//! SVG rendering of the board model and routing results, for inspection.

use crate::board::{Board, ObstacleKind};
use crate::geom::{Poly, V};
use std::fmt::Write;

pub const LAYER_COLORS: [&str; 6] = ["#d04040", "#40a040", "#c0b020", "#4060d0", "#a040a0", "#40a0a0"];

pub struct Svg {
    body: String,
    lo: V,
    hi: V,
}

/// The path data through the points (y up in the model, down in SVG).
fn path_data(pts: &[V]) -> String {
    let mut d = String::new();
    for (i, q) in pts.iter().enumerate() {
        let _ = write!(d, "{}{:.4},{:.4} ", if i == 0 { "M" } else { "L" }, q.x, -q.y);
    }
    d
}

impl Svg {
    pub fn new(lo: V, hi: V) -> Svg {
        Svg { body: String::new(), lo, hi }
    }

    pub fn poly(&mut self, p: &Poly, fill: &str, stroke: &str, width: f64, opacity: f64) {
        if p.pts.is_empty() {
            return;
        }
        let d = path_data(&p.pts) + "Z";
        let _ = writeln!(self.body, "<path d=\"{}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"{:.4}\" opacity=\"{}\"/>", d, fill, stroke, width, opacity);
    }

    /// A shape with holes (its outline, then the holes; filled even-odd).
    pub fn shape(&mut self, contours: &[Vec<V>], fill: &str, opacity: f64) {
        let d: String = contours.iter().map(|c| path_data(c) + "Z ").collect();
        let _ = writeln!(self.body, "<path d=\"{}\" fill=\"{}\" fill-rule=\"evenodd\" opacity=\"{}\"/>", d, fill, opacity);
    }

    pub fn line(&mut self, a: V, b: V, stroke: &str, width: f64, opacity: f64) {
        let _ = writeln!(
            self.body,
            "<line x1=\"{:.4}\" y1=\"{:.4}\" x2=\"{:.4}\" y2=\"{:.4}\" stroke=\"{}\" stroke-width=\"{:.4}\" stroke-linecap=\"round\" opacity=\"{}\"/>",
            a.x, -a.y, b.x, -b.y, stroke, width, opacity
        );
    }

    pub fn polyline(&mut self, pts: &[V], stroke: &str, width: f64, opacity: f64) {
        if pts.len() < 2 {
            return;
        }
        let d = path_data(pts);
        let _ = writeln!(
            self.body,
            "<path d=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{:.4}\" stroke-linecap=\"round\" stroke-linejoin=\"round\" opacity=\"{}\"/>",
            d, stroke, width, opacity
        );
    }

    pub fn circle(&mut self, c: V, r: f64, fill: &str, stroke: &str, width: f64, opacity: f64) {
        let _ = writeln!(
            self.body,
            "<circle cx=\"{:.4}\" cy=\"{:.4}\" r=\"{:.4}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"{:.4}\" opacity=\"{}\"/>",
            c.x, -c.y, r, fill, stroke, width, opacity
        );
    }

    pub fn finish(&self) -> String {
        let w = self.hi.x - self.lo.x;
        let h = self.hi.y - self.lo.y;
        format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"{:.3} {:.3} {:.3} {:.3}\" width=\"{:.0}\" height=\"{:.0}\">\n<rect x=\"{:.3}\" y=\"{:.3}\" width=\"{:.3}\" height=\"{:.3}\" fill=\"#1b2a1b\"/>\n{}</svg>\n",
            self.lo.x - 1.0,
            -self.hi.y - 1.0,
            w + 2.0,
            h + 2.0,
            (w + 2.0) * 12.0,
            (h + 2.0) * 12.0,
            self.lo.x - 1.0,
            -self.hi.y - 1.0,
            w + 2.0,
            h + 2.0,
            self.body
        )
    }
}

/// Draw the fills, faintly in their layer's colour.
pub fn draw_fills(s: &mut Svg, fills: &[crate::fill::Fill]) {
    for f in fills {
        for shape in &f.shapes {
            s.shape(shape, LAYER_COLORS[f.layer % LAYER_COLORS.len()], 0.45);
        }
    }
}

/// Draw the embedded geometry: polylines per layer and vias.
pub fn draw_embedding(s: &mut Svg, b: &Board, emb: &crate::embed::Embedding) {
    for w in &emb.wires {
        for pc in &w.pieces {
            s.polyline(&pc.pts, LAYER_COLORS[pc.layer % LAYER_COLORS.len()], pc.width, 0.95);
        }
        let r = b.class_of(w.who.net).via.diameter / 2.0;
        for v in &w.vias {
            s.circle(v.at, r, "#e0e0e0", "none", 0.0, 0.9);
        }
    }
}

pub fn board_svg(b: &Board, top_layer: Option<&str>) -> String {
    let (lo, hi) = b.outline.bbox();
    let mut s = Svg::new(lo, hi);
    draw_board(&mut s, b, top_layer);
    s.finish()
}

pub fn draw_board(s: &mut Svg, b: &Board, top_layer: Option<&str>) {
    s.poly(&b.outline, "#243824", "#e0e0a0", 0.1, 1.0);
    let top = top_layer.and_then(|n| b.layer_id(n));
    for o in &b.obstacles {
        let (color, op) = match o.layer {
            Some(l) => (LAYER_COLORS[l % LAYER_COLORS.len()], if top.map(|t| t == l).unwrap_or(true) { 0.9 } else { 0.25 }),
            None => ("#ffffff", 0.5),
        };
        match o.kind {
            ObstacleKind::Pad(_) => s.poly(&o.poly, color, "none", 0.0, op),
            ObstacleKind::Keepout => s.poly(&o.poly, "#ff40ff", "#ff40ff", 0.03, 0.35),
            ObstacleKind::ViaKeepout => s.poly(&o.poly, "none", "#ff80ff", 0.03, 0.8),
            ObstacleKind::WireKeepout => s.poly(&o.poly, "none", "#ffa0a0", 0.03, 0.8),
            ObstacleKind::Wire(_) => s.poly(&o.poly, color, "none", 0.0, op),
            ObstacleKind::Via(_) => s.poly(&o.poly, "#c0c0c0", "none", 0.0, 0.9),
        }
    }
    for p in &b.pads {
        if p.pin == "1" {
            s.circle(p.center, 0.08, "#ffffff", "none", 0.0, 0.8);
        }
    }
}
