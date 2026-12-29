//! A drift run's story: `cargo run --release -p geoforge-drift --example drift_report -- SEED
//! [DIR] [RESOLUTION_DEG]`. Prints a line every 25 Myr, and at the end the continental crust's
//! area and volume, the plates' sizes, how much continent lies near a plate edge, the
//! continent-against-continent collision front still closing, the past it leaves, and its rifts
//! and joins. With DIR, writes each 25-Myr frame there (`MA_WIDTH.bin`: per cell its plate
//! mod 256, unstretched continent 0/1 and the ocean floor's age, Myr, capped at 255), for
//! `scripts/drift/frames.py` (paleo-maps) and `scripts/drift/masses.py` (continents at the end).

use std::collections::BTreeMap;

use geoforge_core::geom::Vec3;
use geoforge_core::seed::Seed;
use geoforge_drift::{Coarse, Drift, DriftParams};
use geoforge_products::history::Geometry;

const R_KM: f64 = 6371.0;
const SURFACE_SR: f64 = 4.0 * std::f64::consts::PI;

fn main() {
    let arg = |k: usize| std::env::args().nth(k);
    let seed: u64 = arg(1).and_then(|a| a.parse().ok()).unwrap_or(1);
    let dir = arg(2);
    let p = DriftParams { resolution_deg: arg(3).and_then(|a| a.parse().ok()).unwrap_or(1.0), ..Default::default() };
    if let Some(dir) = &dir {
        std::fs::create_dir_all(dir).expect("the frames' directory");
    }
    let d = geoforge_drift::run_observed(Seed(seed), R_KM, 1.0, &p, &mut |ma, d| {
        if (ma.round() as i64) % 25 != 0 {
            return;
        }
        let slabs = d.plate_slabs();
        let speed = slabs.values().map(|s| s.1).sum::<f64>() / slabs.len().max(1) as f64;
        println!(
            "{ma:5.0} Ma plates {:2} continental {:.3} collisions {:2} rifts {:2} (continental {:2}) mean speed {speed:.1} cm/yr",
            d.plate_count(),
            d.continental_sr() / SURFACE_SR,
            d.collisions.len(),
            d.rifts.len(),
            d.rifts.iter().filter(|r| r.continental).count()
        );
        if let Some(dir) = &dir {
            frame(dir, ma, &d.coarse());
        }
    });
    println!(
        "continental crust: {:.4} of the surface at the start, {:.4} at the end, volume {:.4}",
        d.start_continental_sr / SURFACE_SR,
        d.continental_sr() / SURFACE_SR,
        d.continental_volume() / SURFACE_SR
    );
    edges(&d);
    past(&d);
    for r in &d.rifts {
        println!("rift {:.0} Ma {} -> {} {}", r.ma, r.plate, r.new, if r.continental { "continental" } else { "ocean" });
    }
    for c in &d.collisions {
        println!("join {:.0} Ma {} took {}", c.ma, c.kept, c.joined);
    }
}

fn frame(dir: &str, ma: f64, c: &Coarse) {
    let buf: Vec<u8> = (0..c.owner.len()).flat_map(|i| [(c.owner[i] % 256) as u8, u8::from(c.continental[i] && !c.stretched[i]), c.age_ma[i].min(255.0) as u8]).collect();
    std::fs::write(format!("{dir}/{:03}_{}.bin", ma.round() as i64, c.width), buf).expect("a frame");
}

/// The run's grid, with each cell's latitude, position and east and south neighbours.
struct Cells {
    w: usize,
    h: usize,
}

impl Cells {
    fn lat(&self, i: usize) -> f64 {
        (90.0 - ((i / self.w) as f64 + 0.5) * 180.0 / self.h as f64).to_radians()
    }
    fn xyz(&self, i: usize) -> Vec3 {
        let (la, lo) = (self.lat(i), (-180.0 + ((i % self.w) as f64 + 0.5) * 360.0 / self.w as f64).to_radians());
        Vec3::new(la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin())
    }
    /// The east and south neighbours, with the length of edge between, km.
    fn ahead(&self, i: usize) -> Vec<(usize, f64)> {
        let (x, y) = (i % self.w, i / self.w);
        let mut v = vec![(y * self.w + (x + 1) % self.w, 111.2 * 180.0 / self.h as f64)];
        if y + 1 < self.h {
            v.push((i + self.w, 111.2 * self.lat(i).cos() * 360.0 / self.w as f64));
        }
        v
    }
}

/// The plates' sizes, how much continent lies near a plate edge, and the continent against
/// continent still closing.
fn edges(d: &Drift) {
    let c = d.coarse();
    let g = Cells { w: c.width as usize, h: c.owner.len() / c.width as usize };
    let n = c.owner.len();
    let edge: Vec<Vec3> = (0..n).filter(|&i| g.ahead(i).iter().any(|&(j, _)| c.owner[j] != c.owner[i])).map(|i| g.xyz(i)).collect();
    let mut area: BTreeMap<u32, f64> = BTreeMap::new();
    let (mut near, mut continent) = ([0.0_f64; 3], 0.0);
    for i in 0..n {
        let a = g.lat(i).cos();
        *area.entry(c.owner[i]).or_default() += a;
        if c.continental[i] {
            continent += a;
            let km = edge.iter().map(|q| q.dot(g.xyz(i))).fold(-1.0_f64, f64::max).clamp(-1.0, 1.0).acos() * R_KM;
            for (k, limit) in [250.0, 500.0, 1000.0].into_iter().enumerate() {
                if km < limit {
                    near[k] += a;
                }
            }
        }
    }
    let total: f64 = area.values().sum();
    let mut shares: Vec<f64> = area.values().map(|a| (100.0 * a / total).round()).collect();
    shares.sort_by(|a, b| b.total_cmp(a));
    println!("plates, % of the surface: {:?}", &shares[..shares.len().min(8)]);
    println!("continent within 250/500/1000 km of a plate edge: {:.3} {:.3} {:.3} (Earth 0.19 0.33 0.54)", near[0] / continent, near[1] / continent, near[2] / continent);
    let spins = d.spins();
    let (mut front, mut rate) = (0.0, 0.0);
    for i in 0..n {
        for (j, km) in g.ahead(i) {
            let whole = |k: usize| c.continental[k] && !c.stretched[k];
            let (Some(&a), Some(&b)) = (spins.get(&c.owner[i]), spins.get(&c.owner[j])) else { continue };
            if !(whole(i) && whole(j) && c.owner[i] != c.owner[j]) {
                continue;
            }
            let (p, q) = (g.xyz(i), g.xyz(j));
            let across = q - p;
            let closing = (a - b).cross(p).dot(across) / across.norm() * R_KM / 10.0;
            if closing > 0.5 {
                front += km;
                rate += km * closing;
            }
        }
    }
    println!("continent against continent, closing: {front:.0} km at {:.1} cm/yr", rate / front.max(1.0));
}

/// The past the run leaves, by kind.
fn past(d: &Drift) {
    let mut by: BTreeMap<String, (usize, usize, f64)> = BTreeMap::new();
    for e in &d.past().features {
        let kind = e.properties.name.rsplit_once(' ').map_or(e.properties.name.clone(), |(a, _)| a.to_string());
        let points = if let Geometry::MultiPoint { coordinates } = &e.geometry { coordinates.len() } else { 0 };
        let s = by.entry(kind).or_default();
        *s = (s.0 + 1, s.1 + points, s.2 + e.properties.kind.heated_ma() * points as f64);
    }
    for (kind, (events, points, age)) in by {
        println!("past: {kind}: {events} events, {points} points, mean age {:.0} Ma", age / points.max(1) as f64);
    }
}
