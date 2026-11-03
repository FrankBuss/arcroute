//! Specctra session (SES) writer, in the dialect KiCad imports.

use crate::board::Board;
use crate::dsn::{Dsn, Shape};
use crate::embed::Embedding;
use crate::fill::Fill;
use crate::geom::V;
use std::fmt::Write;

/// route resolution: units per millimetre (resolution um 10 = 0.1 um)
const UPM: f64 = 10000.0;

fn q(s: &str) -> String {
    if s.is_empty() || s.contains(|c: char| c.is_whitespace() || c == '(' || c == ')' || c == '"') {
        format!("\"{}\"", s.replace('"', ""))
    } else {
        s.to_string()
    }
}

fn u(x: f64) -> i64 {
    (x * UPM).round() as i64
}

/// How far the written copper may lie from the embedded one: half the margin every distance
/// the router keeps has on top of the clearance (the other half is for the rounding of the
/// written coordinates and of the reader).
const TOL: f64 = crate::board::MARGIN / 2.0;

/// Drop the points of a polyline that lie within `tol` of the line through their
/// neighbours (Douglas-Peucker), so that KiCad does not get runs of near-collinear
/// micro-segments.
fn simplify(pts: &[V], tol: f64) -> Vec<V> {
    if pts.len() < 3 {
        return pts.to_vec();
    }
    let (a, b) = (pts[0], pts[pts.len() - 1]);
    let (mut worst, mut at) = (0.0, 0);
    for (i, &p) in pts.iter().enumerate().skip(1).take(pts.len() - 2) {
        let d = crate::geom::point_seg_dist(p, a, b);
        if d > worst {
            worst = d;
            at = i;
        }
    }
    if worst <= tol {
        return vec![a, b];
    }
    let mut left = simplify(&pts[..=at], tol);
    let right = simplify(&pts[at..], tol);
    left.pop();
    left.extend(right);
    left
}

/// A closed polygon without the points within `TOL` of the line through their neighbours.
fn ring(c: &[V]) -> Vec<V> {
    let mut closed = c.to_vec();
    closed.push(c[0]);
    let mut out = simplify(&closed, TOL);
    out.pop();
    out
}

/// An arc around c of radius r through the points `pts` (in order) as a polygon outside it,
/// tangent to it at its ends and between, within `TOL` of it: it keeps from the copper the arc
/// bends around at least the arc's distance.
fn tangent_polygon(c: V, r: f64, pts: &[V]) -> Vec<V> {
    let sweep: f64 = pts.windows(2).map(|w| (w[0] - c).cross(w[1] - c).atan2((w[0] - c).dot(w[1] - c))).sum();
    // a side tangent at its middle strays r (1 / cos(half) - 1) from the arc at its ends
    let k = (sweep.abs() / (2.0 * (r / (r + TOL)).acos())).ceil().max(1.0);
    let half = sweep / (2.0 * k);
    let a0 = (pts[0] - c).y.atan2((pts[0] - c).x);
    let mut out = vec![pts[0]];
    out.extend((0..k as usize).map(|j| {
        let t = a0 + (2 * j + 1) as f64 * half;
        c + V { x: t.cos(), y: t.sin() } * (r / half.cos())
    }));
    out.push(pts[pts.len() - 1]);
    out
}

/// How far an arc around c through the points `pts` (in order) strays from its chord.
fn sagitta(c: V, pts: &[V]) -> f64 {
    let sweep: f64 = pts.windows(2).map(|w| (w[0] - c).cross(w[1] - c).atan2((w[0] - c).dot(w[1] - c)).abs()).sum();
    let r = pts[0].dist(c);
    if sweep >= std::f64::consts::PI { r } else { crate::geom::sagitta(r, pts[0].dist(pts[pts.len() - 1])) }
}

/// The session: the routes of the embedding, the fixed wiring and the fills, each fill shape as
/// a polygon wire with its holes as windows.
pub fn write_ses(d: &Dsn, b: &Board, emb: &Embedding, fills: &[Fill]) -> String {
    let mut s = String::new();
    let name = std::path::Path::new(&d.name).file_stem().map(|x| x.to_string_lossy().into_owned()).unwrap_or_else(|| d.name.clone());
    let _ = writeln!(s, "(session {}", q(&name));
    let _ = writeln!(s, "  (base_design {})", q(&name));
    // placement, as in the design
    let _ = writeln!(s, "  (placement");
    let _ = writeln!(s, "    (resolution um 10)");
    let mut by_image: Vec<(&str, Vec<&crate::dsn::Place>)> = Vec::new();
    for p in &d.places {
        match by_image.iter_mut().find(|(n, _)| *n == p.image.as_str()) {
            Some((_, v)) => v.push(p),
            None => by_image.push((p.image.as_str(), vec![p])),
        }
    }
    for (img, places) in by_image {
        let _ = writeln!(s, "    (component {}", q(img));
        for p in places {
            let _ = writeln!(s, "      (place {} {} {} {} {})", q(&p.reference), u(p.at.x), u(p.at.y), if p.front { "front" } else { "back" }, p.rotation);
        }
        let _ = writeln!(s, "    )");
    }
    let _ = writeln!(s, "  )");
    let _ = writeln!(s, "  (was_is");
    let _ = writeln!(s, "  )");
    let _ = writeln!(s, "  (routes");
    let _ = writeln!(s, "    (resolution um 10)");
    let _ = writeln!(s, "    (parser");
    let _ = writeln!(s, "      (host_cad arcroute)");
    let _ = writeln!(s, "      (host_version 0.1)");
    let _ = writeln!(s, "    )");
    // the fixed wiring (wires and vias the router kept) goes out as it came in
    let fixed_wires: Vec<&crate::dsn::Wire> = d.wires.iter().filter(|w| w.kind != crate::dsn::WireKind::Route).collect();
    let fixed_vias: Vec<&crate::dsn::Via> = d.vias.iter().filter(|v| v.kind != crate::dsn::WireKind::Route).collect();
    // via padstacks used
    let mut used: Vec<&str> = Vec::new();
    for name in b.classes.iter().map(|c| c.via.padstack.as_str()).chain(fixed_vias.iter().map(|v| v.padstack.as_str())) {
        if !used.contains(&name) {
            used.push(name);
        }
    }
    let _ = writeln!(s, "    (library_out");
    for name in &used {
        if let Some(ps) = d.padstacks.get(*name) {
            let _ = writeln!(s, "      (padstack {}", q(name));
            for sh in &ps.shapes {
                match sh {
                    Shape::Circle { layer, diameter, center } => {
                        let _ = writeln!(s, "        (shape (circle {} {} {} {}))", q(layer), u(*diameter), u(center.x), u(center.y));
                    }
                    Shape::Rect { layer, a, b: bb } => {
                        let _ = writeln!(s, "        (shape (rect {} {} {} {} {}))", q(layer), u(a.x), u(a.y), u(bb.x), u(bb.y));
                    }
                    Shape::Polygon { layer, width, pts } | Shape::Path { layer, width, pts } => {
                        let kind = if matches!(sh, Shape::Polygon { .. }) { "polygon" } else { "path" };
                        let mut line = format!("        (shape ({} {} {}", kind, q(layer), u(*width));
                        for p in pts {
                            let _ = write!(line, " {} {}", u(p.x), u(p.y));
                        }
                        let _ = writeln!(s, "{}))", line);
                    }
                }
            }
            let _ = writeln!(s, "        (attach {})", if ps.attach { "on" } else { "off" });
            let _ = writeln!(s, "      )");
        }
    }
    let _ = writeln!(s, "    )");
    let _ = writeln!(s, "    (network_out");
    for (ni, net) in b.nets.iter().enumerate() {
        let wires: Vec<&crate::embed::WireGeom> = emb.wires.iter().filter(|w| w.who.net == ni && (!w.pieces.is_empty() || !w.vias.is_empty())).collect();
        let (fw, fv): (Vec<_>, Vec<_>) = (fixed_wires.iter().filter(|w| w.net == net.name).collect(), fixed_vias.iter().filter(|v| v.net == net.name).collect());
        let grown: Vec<&Fill> = fills.iter().filter(|f| f.net == ni).collect();
        if wires.is_empty() && fw.is_empty() && fv.is_empty() && grown.is_empty() {
            continue;
        }
        let _ = writeln!(s, "      (net {}", q(&net.name));
        for f in grown {
            let lname = q(&b.layers[f.layer].name);
            let polygon = |c: &[V]| ring(c).iter().fold(format!("(polygon {} 0", lname), |mut line, p| {
                let _ = write!(line, " {} {}", u(p.x), u(p.y));
                line
            }) + ")";
            for shape in &f.shapes {
                let windows: String = shape[1..].iter().map(|h| format!(" (window {})", polygon(h))).collect();
                let _ = writeln!(s, "        (wire {}{})", polygon(&shape[0]), windows);
            }
        }
        for w in fw {
            let mut line = format!("        (wire (path {} {}", q(&w.layer), u(w.width));
            for p in &w.pts {
                let _ = write!(line, " {} {}", u(p.x), u(p.y));
            }
            let _ = writeln!(s, "{}))", line);
        }
        for v in fv {
            let _ = writeln!(s, "        (via {} {} {})", q(&v.padstack), u(v.at.x), u(v.at.y));
        }
        let via_name = &b.classes[net.class].via.padstack;
        let mut via_seen: std::collections::HashSet<(i64, i64)> = std::collections::HashSet::new();
        for w in wires {
            for pc in &w.pieces {
                let lname = &b.layers[pc.layer].name;
                // split the polyline at the arc runs: straight runs become paths, arcs qarcs;
                // an arc within the tolerance of its chord is straight (a qarc that short
                // has no well-defined centre at the output resolution)
                let mut arcs: Vec<_> = pc.arcs.iter().copied().filter(|a| a.lo < a.hi && a.hi < pc.pts.len() && sagitta(a.c, &pc.pts[a.lo..=a.hi]) > TOL).collect();
                // KiCad connects no arc ending in a pad (a segment there it does)
                let in_pad = |x: V| b.nets[w.who.net].pads.iter().any(|&p| b.pads[p].shapes.iter().any(|(l, poly)| *l == pc.layer && poly.contains(x)));
                arcs.sort_by_key(|a| a.lo);
                let mut i = 0usize;
                let emit_path = |s: &mut String, pts: &[V]| {
                    let pts = simplify(pts, TOL);
                    let mut ip: Vec<(i64, i64)> = pts.iter().map(|p| (u(p.x), u(p.y))).collect();
                    ip.dedup();
                    if ip.len() < 2 {
                        return;
                    }
                    let mut line = format!("        (wire (path {} {}", q(lname), u(pc.width));
                    for (x, y) in &ip {
                        let _ = write!(line, " {} {}", x, y);
                    }
                    let _ = writeln!(s, "{}))", line);
                };
                for a in &arcs {
                    if a.lo < i {
                        continue;
                    }
                    emit_path(&mut s, &pc.pts[i..=a.lo]);
                    // a qarc is the minor arc between its ends, so a long sweep goes out in
                    // pieces of at most a quarter circle
                    let swept = |k: usize| {
                        let (p, q) = (pc.pts[k] - a.c, pc.pts[k + 1] - a.c);
                        p.cross(q).atan2(p.dot(q)).abs()
                    };
                    let mut lo = a.lo;
                    while lo < a.hi {
                        let (mut hi, mut sweep) = (lo + 1, swept(lo));
                        while hi < a.hi && sweep + swept(hi) <= std::f64::consts::FRAC_PI_2 {
                            sweep += swept(hi);
                            hi += 1;
                        }
                        let (p0, p1) = (pc.pts[lo], pc.pts[hi]);
                        if in_pad(p0) || in_pad(p1) {
                            emit_path(&mut s, &tangent_polygon(a.c, a.r, &pc.pts[lo..=hi]));
                        } else if (u(p0.x), u(p0.y)) != (u(p1.x), u(p1.y)) {
                            let _ = writeln!(s, "        (wire (qarc {} {} {} {} {} {} {} {}))", q(lname), u(pc.width), u(p0.x), u(p0.y), u(p1.x), u(p1.y), u(a.c.x), u(a.c.y));
                        }
                        lo = hi;
                    }
                    i = a.hi;
                }
                emit_path(&mut s, &pc.pts[i..]);
            }
            for v in &w.vias {
                if !via_seen.insert((u(v.at.x), u(v.at.y))) {
                    continue;
                }
                let _ = writeln!(s, "        (via {} {} {})", q(via_name), u(v.at.x), u(v.at.y));
            }
        }
        let _ = writeln!(s, "      )");
    }
    let _ = writeln!(s, "    )");
    let _ = writeln!(s, "  )");
    let _ = writeln!(s, ")");
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::v;

    /// An arc that bends less than the tolerance goes out as a path: KiCad cannot take the
    /// centre of a qarc only a few resolution steps long and reports its end unconnected.
    #[test]
    fn sagitta_decides_arcs() {
        let c = v(0.0, 0.0);
        let at = |a: f64, r: f64| v(r * a.cos(), r * a.sin());
        // the 0.02 mm wrap round a neighbouring pad seen at a fine pitch pad row
        assert!(sagitta(c, &[at(0.0, 0.4), at(0.054, 0.4)]) < TOL);
        let quarter: Vec<V> = (0..=10).map(|k| at(k as f64 * std::f64::consts::FRAC_PI_2 / 10.0, 1.0)).collect();
        assert!((sagitta(c, &quarter) - (1.0 - std::f64::consts::FRAC_PI_4.cos())).abs() < 1e-12);
        let most: Vec<V> = (0..=20).map(|k| at(k as f64 * 0.2, 0.5)).collect();
        assert_eq!(sagitta(c, &most), 0.5);
    }
}
