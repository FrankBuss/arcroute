mod band;
mod board;
mod cache;
mod dsn;
mod embed;
mod geom;
mod route;
mod rules;
mod ses;
mod sexpr;
mod sites;
mod sketch;
mod space;
mod svg;
mod tri;

use anyhow::{anyhow, Context, Result};
use clap::{Parser, Subcommand};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Parser)]
#[command(name = "arcroute", about = "Topological PCB autorouter: Specctra DSN in, SES out")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Parse a DSN file and print what was found
    Stats { dsn: PathBuf },
    /// Render the board (pads, keepouts, existing wiring) to an SVG for inspection
    Svg {
        dsn: PathBuf,
        out: PathBuf,
        /// Layer to draw on top (others are drawn faintly)
        #[arg(long)]
        layer: Option<String>,
    },
    /// Build the triangulation of a layer and render it
    Tri {
        dsn: PathBuf,
        out: PathBuf,
        #[arg(long, default_value = "F.Cu")]
        layer: String,
        /// via site lattice pitch in mm (0 = no lattice)
        #[arg(long, default_value_t = 1.0)]
        pitch: f64,
    },
    /// Route the board: sketch, embedding with arcs, spreading; write SES and SVG
    Route {
        dsn: PathBuf,
        /// SVG of the result
        #[arg(long, short = 's')]
        svg: Option<PathBuf>,
        /// via site lattice pitch in mm (0 = no lattice)
        #[arg(long, default_value_t = 1.0)]
        pitch: f64,
        /// only route nets whose name contains this text
        #[arg(long)]
        only: Option<String>,
        /// cost of a via (mm of trace)
        #[arg(long, default_value_t = route::RouteParams::default().via_cost)]
        via_cost: f64,
        /// write the result as a Specctra session file
        #[arg(long, short = 'o')]
        out: Option<PathBuf>,
        /// seconds for the improvement passes after routing (fewer vias, shorter wires; 0 = none)
        #[arg(long, default_value_t = 120.0)]
        improve: f64,
        /// spreading: extra spacing between wires, where there is room, of up to this many
        /// trace widths (0 = none)
        #[arg(long, default_value_t = 2.0)]
        spread: f64,
        /// maximum number of negotiation passes
        #[arg(long, default_value_t = MAX_PASSES)]
        max_passes: usize,
        /// seconds for the negotiation before remaining conflicts are accepted
        #[arg(long, default_value_t = route::RouteParams::default().time_budget)]
        time_budget: f64,
        /// rip-up price of a standard wire in the first pass (mm of trace)
        #[arg(long, default_value_t = route::RouteParams::default().ripup_cost)]
        ripup_cost: f64,
        /// history added to a contested edge or via site per conflict
        #[arg(long, default_value_t = route::RouteParams::default().history_cost)]
        history_cost: f64,
        /// seed of the negotiation's random order and rip-up factors
        #[arg(long, default_value_t = route::RouteParams::default().seed)]
        seed: u64,
    },
}

/// Negotiation passes of the routing at most (the time budget usually ends it first: late
/// passes are short and still make progress).
const MAX_PASSES: usize = 200;

fn load(path: &Path) -> Result<(dsn::Dsn, board::Board)> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let d = dsn::load(&text)?;
    let b = board::Board::from_dsn(&d)?;
    Ok((d, b))
}

fn write(path: &Path, text: String) -> Result<()> {
    std::fs::write(path, text).with_context(|| format!("writing {}", path.display()))?;
    println!("wrote {}", path.display());
    Ok(())
}

/// The via sites and the triangulation of every signal layer.
fn setup(b: &board::Board, pitch: f64) -> Result<(sites::Sites, Vec<tri::LayerTri>)> {
    let sites = sites::via_sites(b, pitch);
    let tris = b.signal_layers().map(|li| tri::LayerTri::build(b, li, &sites.pts)).collect::<Result<Vec<_>>>()?;
    Ok((sites, tris))
}

/// The nets to route: those whose name contains `only`, if given.
fn nets(b: &board::Board, only: Option<&str>) -> Vec<usize> {
    (0..b.nets.len()).filter(|&ni| only.is_none_or(|o| b.nets[ni].name.contains(o))).collect()
}

/// The embedding of the sketch and the wires that are bad in it: not laid (the corridor too
/// narrow) or in violation of a rule, each with where.
fn embed_checked(b: &board::Board, r: &route::Router, extra: &band::Spread, apart: &Wires) -> (embed::Embedding, Vec<(usize, geom::V)>) {
    let emb = band::embed(b, &r.tris, &r.sketch, &r.sites.pts, extra, apart, None);
    let mut bad = emb.failed.clone();
    for v in embed::verify(b, &emb) {
        bad.extend(v.wires.iter().map(|&w| (w, v.at)));
    }
    (emb, bad)
}

/// Rounds of routing the wires the band could not lay again before they are given up ...
const LAY_ROUNDS: usize = 3;
/// ... each with at most this many negotiation passes.
const LAY_PASSES: usize = 5;

/// Embed the routed wires. No wire the band cannot lay (its corridor too narrow) or that
/// violates a rule is output: such wires are routed again, with history where they failed,
/// together with the connections still open, and after `LAY_ROUNDS` given up (their
/// connections stay open).
fn lay(b: &board::Board, r: &mut route::Router) -> embed::Embedding {
    for round in 0.. {
        let (emb, bad) = embed_checked(b, r, &band::Spread::default(), &Wires::default());
        if bad.is_empty() && (r.open_count() == 0 || round >= LAY_ROUNDS) {
            return emb;
        }
        let mut names: Vec<&str> = bad.iter().map(|f| b.nets[r.sketch.wires[f.0].net].name.as_str()).collect();
        names.sort_unstable();
        names.dedup();
        if round < LAY_ROUNDS {
            println!("lay round {}: {} wires bad ({}), {} connections open, routing them again", round, bad.len(), names.join(", "), r.open_count());
            r.reroute(&bad, LAY_PASSES);
        } else {
            println!("lay round {}: giving up the wires of {}", round, names.join(", "));
            let wires: Vec<usize> = bad.iter().map(|f| f.0).collect();
            r.give_up(&wires);
        }
    }
    unreachable!()
}

/// Rounds of moving the branch nodes to the Steiner points of their wires.
const STEINER_ROUNDS: usize = 4;

/// Move every branch node towards the point its wires would meet at shortest (the Steiner
/// point of the tree there), lay again, and keep that while every wire is laid and none is in
/// violation.
fn relax(b: &board::Board, r: &mut route::Router, mut emb: embed::Embedding) -> embed::Embedding {
    for round in 0..STEINER_ROUNDS {
        let moved: Vec<(usize, geom::V)> = emb.steiner.iter().filter_map(|&(site, p)| r.move_node(site, p).map(|from| (site, from))).collect();
        if moved.is_empty() {
            break;
        }
        let (next, bad) = embed_checked(b, r, &band::Spread::default(), &Wires::default());
        if !bad.is_empty() {
            for &(site, from) in &moved {
                r.move_node(site, from);
            }
            println!("steiner round {}: {} nodes moved, taken back ({} wires bad)", round, moved.len(), bad.len());
            break;
        }
        println!("steiner round {}: {} nodes moved", round, moved.len());
        emb = next;
    }
    emb
}

/// Rounds of spreading, each taking it back along the wires bad in the one before.
const SPREAD_ROUNDS: usize = 6;

/// The last step: spread the wires apart where there is room (up to `spread` trace widths),
/// and take it back along every wire it makes bad, until it makes none.
fn spread(b: &board::Board, r: &route::Router, emb: embed::Embedding, spread: f64, apart: &Wires) -> embed::Embedding {
    let mut extra = band::spreading(b, &r.tris, &r.sketch, spread);
    for round in 0..SPREAD_ROUNDS {
        let (spread_emb, bad) = embed_checked(b, r, &extra, apart);
        println!("spread round {}: {} wires bad{}", round, bad.len(), if bad.is_empty() { ", kept" } else { "" });
        if bad.is_empty() {
            return spread_emb;
        }
        let wires: Vec<usize> = bad.iter().map(|f| f.0).collect();
        band::calm(&r.tris, &r.sketch, &mut extra, &wires);
    }
    emb
}

/// A set of wires.
type Wires = rustc_hash::FxHashSet<usize>;

/// Rounds of taking the straight exits back.
const STRAIGHT_ROUNDS: usize = 6;

/// Wires leave their pads straight: they keep apart from the pads of their net they do not
/// end at as from other copper, so they come out between their neighbours (as between pads of
/// other nets) instead of fanning together. Laid with all wires so; a wire that is then not
/// laid or in violation takes it back, until none is. Returns the embedding and the wires that
/// keep apart.
fn straighten(b: &board::Board, r: &route::Router, emb: embed::Embedding) -> (embed::Embedding, Wires) {
    let mut apart: Wires = r.sketch.wires.iter().enumerate().filter(|(_, w)| w.alive).map(|(wi, _)| wi).collect();
    for round in 0..STRAIGHT_ROUNDS {
        let (next, bad) = embed_checked(b, r, &band::Spread::default(), &apart);
        println!("straight round {}: {} wires bad{}", round, bad.len(), if bad.is_empty() { ", kept" } else { "" });
        if bad.is_empty() {
            return (next, apart);
        }
        for (w, _) in bad {
            apart.remove(&w);
        }
    }
    (emb, Wires::default())
}

/// What the negotiation left: wires, vias, branch nodes, failures, and any inconsistency of
/// the sketch.
fn report(b: &board::Board, r: &route::Router, failed: usize, took: std::time::Duration) {
    let alive = || r.sketch.wires.iter().filter(|w| w.alive);
    let vias: usize = alive().map(|w| w.steps.iter().filter(|s| matches!(s, sketch::Step::Via { .. })).count()).sum();
    let nodes = r.sketch.site_node.iter().filter(|n| n.is_some()).count();
    for (tl, t) in r.tris.iter().enumerate() {
        let (crossing, loose) = r.sketch.defects(t, tl);
        if crossing + loose > 0 {
            println!("sketch defects on {}: {} crossing chords, {} steps without a common triangle", b.layers[t.layer].name, crossing, loose);
        }
    }
    println!("routed {} wires, {} vias, {} branch nodes, {} failed connections, {} rip-ups in {:?}", alive().count(), vias, nodes, failed, r.rip_count, took);
    for l in &r.log {
        println!("  {}", l);
    }
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::Stats { dsn } => {
            let (d, b) = load(&dsn)?;
            println!("design {:?}: unit {} (scale {}), resolution {}", d.name, d.unit, d.scale, d.resolution);
            println!("layers: {:?}", d.layers.iter().map(|l| format!("{}:{:?}", l.name, l.kind)).collect::<Vec<_>>());
            println!("boundary points {}, planes {}, keepouts {}, via padstacks {:?}", d.boundary.len(), d.planes.len(), d.keepouts.len(), d.via_padstacks);
            println!("default rule {:?}", d.rule);
            println!("components {}, images {}, padstacks {}", d.places.len(), d.images.len(), d.padstacks.len());
            println!("nets {}, classes {}, wires {}, vias {}", d.nets.len(), d.classes.len(), d.wires.len(), d.vias.len());
            for c in &d.classes {
                println!("  class {} ({} nets): width {:?} clearance {:?} via {:?}", c.name, c.nets.len(), c.rule.width, c.rule.default_clearance(), c.use_via);
            }
            println!("board: {} pads, {} obstacles, {} nets to route", b.pads.len(), b.obstacles.len(), b.nets.len());
            println!("nets with >= 2 pads: {}", b.nets.iter().filter(|n| n.pads.len() >= 2).count());
            Ok(())
        }
        Cmd::Svg { dsn, out, layer } => {
            let (_, b) = load(&dsn)?;
            write(&out, svg::board_svg(&b, layer.as_deref()))
        }
        Cmd::Tri { dsn, out, layer, pitch } => {
            let (_, b) = load(&dsn)?;
            let li = b.layer_id(&layer).ok_or_else(|| anyhow!("no layer {}", layer))?;
            let t0 = Instant::now();
            let (sites, tris) = setup(&b, pitch)?;
            let lt = tris.iter().find(|t| t.layer == li).ok_or_else(|| anyhow!("{} is no signal layer", layer))?;
            println!("{} via sites, layer {}: {} in {:?}", sites.pts.len(), layer, lt.stats(), t0.elapsed());
            let (lo, hi) = b.outline.bbox();
            let mut s = svg::Svg::new(lo, hi);
            svg::draw_board(&mut s, &b, Some(&layer));
            for e in &lt.edges {
                let free = e.faces.iter().all(|f| f.is_some_and(|t| lt.is_free(t)));
                let (color, w) = if e.constraint { ("#ffffff", 0.02) } else if free { ("#80c0ff", 0.012) } else { ("#606060", 0.008) };
                s.line(lt.verts[e.a].p, lt.verts[e.b].p, color, w, 0.7);
            }
            for p in &sites.pts {
                s.circle(*p, 0.05, "#ffff00", "none", 0.0, 0.6);
            }
            write(&out, s.finish())
        }
        Cmd::Route { dsn, svg: svg_out, pitch, only, via_cost, out, spread: widths, max_passes, time_budget, ripup_cost, history_cost, seed, improve } => {
            let (d, b) = load(&dsn)?;
            let t0 = Instant::now();
            let (sites, tris) = setup(&b, pitch)?;
            println!("{} via sites", sites.pts.len());
            for t in &tris {
                println!("layer {}: {}", b.layers[t.layer].name, t.stats());
            }
            println!("setup {:?}", t0.elapsed());
            let params = route::RouteParams { via_cost, ripup_cost, history_cost, seed, time_budget, ..Default::default() };
            let mut r = route::Router::new(&b, tris, sites, params);
            r.build_connections(&nets(&b, only.as_deref()));
            r.sort_connections();
            println!("{} connections", r.conns.len());
            let t1 = Instant::now();
            let failed = r.negotiate(max_passes);
            report(&b, &r, failed, t1.elapsed());
            let t2 = Instant::now();
            let mut emb = lay(&b, &mut r);
            if improve > 0.0 {
                let t = Instant::now();
                let kept = r.improve(improve);
                println!("improved {} connections in {:?}", kept, t.elapsed());
                emb = lay(&b, &mut r);
            }
            let mut emb = relax(&b, &mut r, emb);
            println!("embedded in {:?}: {} open connections, {} unconnected in the copper", t2.elapsed(), r.open_count(), embed::unconnected(&b, &emb));
            let (straight, apart) = straighten(&b, &r, emb);
            emb = straight;
            if widths > 0.0 {
                let t3 = Instant::now();
                emb = spread(&b, &r, emb, widths, &apart);
                println!("spread in {:?}", t3.elapsed());
            }
            if let Some(out) = &out {
                write(out, ses::write_ses(&d, &b, &emb))?;
            }
            if let Some(out) = &svg_out {
                let (lo, hi) = b.outline.bbox();
                let mut s = svg::Svg::new(lo, hi);
                svg::draw_board(&mut s, &b, None);
                svg::draw_embedding(&mut s, &b, &emb);
                write(out, s.finish())?;
            }
            Ok(())
        }
    }
}

/// Regression tests on small boards in testdata: every connection routed, every wire laid and
/// no violation (laying leaves no wire that is not laid or in violation).
#[cfg(test)]
mod regression {
    use super::*;

    /// Route a test board and lay it: the board, the open connections and the embedding.
    fn route(dsn: &str) -> (board::Board, usize, embed::Embedding) {
        let (_, b) = load(Path::new(dsn)).unwrap();
        let (sites, tris) = setup(&b, 1.0).unwrap();
        let mut r = route::Router::new(&b, tris, sites, route::RouteParams::default());
        r.build_connections(&nets(&b, None));
        r.sort_connections();
        r.negotiate(MAX_PASSES);
        lay(&b, &mut r);
        r.improve(60.0);
        let emb = lay(&b, &mut r);
        let emb = relax(&b, &mut r, emb);
        let open = r.open_count();
        drop(r);
        (b, open, emb)
    }

    /// A wire from the middle one of three fine pitch pads leaves it straight along the pad,
    /// out past the pad's end, before it turns towards its target (no bend inside the pad).
    #[test]
    fn straight_escape() {
        let (b, open, emb) = route("testdata/escape.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let pad = b.pads.iter().find(|p| p.reference == "U1" && p.pin == "2").unwrap();
        let pts = &emb.wires.iter().find(|w| b.nets[w.net].name == "N").unwrap().pieces[0].pts;
        // the piece runs from either end: take the one at the pad
        let pts: Vec<geom::V> = if pts[0].dist(pad.center) < 1e-6 { pts.clone() } else { pts.iter().rev().copied().collect() };
        let d = pts[1] - pts[0];
        assert!(d.y.abs() < 0.1 * d.x.abs() && d.x.abs() > 0.39, "first segment {:?} -> {:?} does not leave the pad along it", pts[0], pts[1]);
    }

    /// A net of five pads, one in the middle, crossed by another net: it branches at a node,
    /// never at a pad (two wires leaving a pad side by side are a violation).
    #[test]
    fn tree() {
        let (b, open, emb) = route("testdata/tree.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
    }

    /// Eight nets between two rows of fine pitch pads in reversed order: the last ones need
    /// vias, and a via placed on an almost empty layer (whose triangles are fans from the
    /// outline) must be reachable across the edges at it.
    #[test]
    fn reversed_bus() {
        let (b, open, emb) = route("testdata/bus.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
    }

    /// Four adjacent fine-pitch SMD pads of a plane net (0.5 mm, as U6) share one via (the
    /// improvement pass joins the fanouts; the wires leave their pads straight at the end).
    #[test]
    fn adjacent_fanout() {
        let (b, open, emb) = route("testdata/adjacent.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let g = b.nets.iter().position(|n| n.name == "G").unwrap();
        let vias: std::collections::HashSet<(i64, i64)> = emb.wires.iter().filter(|w| w.net == g).flat_map(|w| w.vias.iter().map(|v| ((v.at.x * 1e4).round() as i64, (v.at.y * 1e4).round() as i64))).collect();
        assert_eq!(vias.len(), 1);
    }

    /// Two caps side by side: their plane fanouts share one via (the improvement pass joins
    /// them where the wires stay apart), not a via each.
    #[test]
    fn shared_fanout_via() {
        let (b, open, emb) = route("testdata/caps.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        let g = b.nets.iter().position(|n| n.name == "G").unwrap();
        let vias: std::collections::HashSet<(i64, i64)> = emb.wires.iter().filter(|w| w.net == g).flat_map(|w| w.vias.iter().map(|v| ((v.at.x * 1e4).round() as i64, (v.at.y * 1e4).round() as i64))).collect();
        assert_eq!(vias.len(), 1);
    }

    /// SMD pads of a plane net between signal pads fan out to their plane with vias.
    #[test]
    fn fanout() {
        let (b, open, emb) = route("testdata/fanout.dsn");
        assert_eq!((open, embed::unconnected(&b, &emb)), (0, 0));
        assert_eq!(emb.wires.iter().map(|w| w.vias.len()).sum::<usize>(), 3);
    }
}
