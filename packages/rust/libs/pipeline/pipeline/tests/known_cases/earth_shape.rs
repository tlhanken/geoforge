//! Known cases for the shape of Earth's heights, beyond box means: where the coasts fall,
//! how land divides by height, how rough mountains and the sea floor are, whether high
//! ground stands where Earth's does, Tibet's outline, and skill over a model that knows only
//! what the test gives (continents flat at 400 m, the ocean on its age–depth curve).
//!
//! Every statistic is taken from the model and from ETOPO1 on the same half-degree cells,
//! between 60°S and 60°N (ETOPO1 is the ice surface beyond).

use crate::known::{Scorecard, lat_lon, mean};
use geoforge_core::grid::{AnyGrid, Cell, Grid};
use geoforge_products::surface::CrustType;

/// What the shape checks read: the model's heights, ETOPO1's, the crust the test gave and the
/// model's crust ages, all per cell.
pub struct Heights<'a> {
    pub grid: &'a AnyGrid,
    pub model: &'a [f64],
    pub real: &'a [f64],
    pub crust: &'a [CrustType],
    pub age_ma: &'a [f64],
}

/// The ocean's depth by crust age (GDH1, Stein & Stein 1992), m.
fn age_depth(t: f64) -> f64 {
    if t < 20.0 { -(2600.0 + 365.0 * t.max(0.0).sqrt()) } else { -(5651.0 - 2473.0 * (-0.0278 * t).exp()) }
}

impl Heights<'_> {
    pub(crate) fn cells(&self, keep: impl Fn(Cell) -> bool) -> Vec<Cell> {
        self.grid.cells().filter(|&c| lat_lon(self.grid, c).0.abs() < 60.0 && keep(c)).collect()
    }

    pub(crate) fn share(&self, of: &[Cell], keep: impl Fn(Cell) -> bool) -> f64 {
        mean(self.grid, of, |c| f64::from(u8::from(keep(c))))
    }

    /// The highest less the lowest height among a cell and its neighbours, m.
    fn relief(&self, z: &[f64], c: Cell) -> f64 {
        let (lo, hi) = self.grid.neighbors(c).iter().fold((z[c as usize], z[c as usize]), |(lo, hi), n| (lo.min(z[n as usize]), hi.max(z[n as usize])));
        hi - lo
    }

    pub(crate) fn median_relief(&self, z: &[f64], cells: &[Cell]) -> f64 {
        let mut r: Vec<f64> = cells.iter().map(|&c| self.relief(z, c)).collect();
        r.sort_by(f64::total_cmp);
        r.get(r.len() / 2).copied().unwrap_or(f64::NAN)
    }

    fn rmse(&self, z: &dyn Fn(Cell) -> f64, cells: &[Cell]) -> f64 {
        mean(self.grid, cells, |c| (z(c) - self.real[c as usize]).powi(2)).sqrt()
    }

    /// 1 − the model's RMSE over the placeholder's.
    pub(crate) fn skill(&self, cells: &[Cell]) -> f64 {
        let placeholder = |c: Cell| if self.crust[c as usize] == CrustType::Continental { 400.0 } else { age_depth(self.age_ma[c as usize]) };
        1.0 - self.rmse(&|c| self.model[c as usize], cells) / self.rmse(&placeholder, cells)
    }

    /// Intersection over union of the ground above `m` metres.
    pub(crate) fn overlap(&self, m: f64, of: &[Cell]) -> f64 {
        let both = self.share(of, |c| self.model[c as usize] > m && self.real[c as usize] > m);
        let either = self.share(of, |c| self.model[c as usize] > m || self.real[c as usize] > m);
        both / either
    }

    fn area_mkm2(&self, cells: &[Cell]) -> f64 {
        cells.iter().map(|&c| self.grid.area_sr(c)).sum::<f64>() * 6371.0_f64.powi(2) / 1e6
    }

    /// Tibet's northern edge: the mean, over 80–98°E, of the northernmost latitude between
    /// 28° and 42°N where `z` stands above 3.5 km.
    fn tibet_north_edge(&self, z: &[f64]) -> f64 {
        let mut edge: std::collections::BTreeMap<i64, f64> = std::collections::BTreeMap::new();
        for c in self.grid.cells() {
            let (la, lo) = lat_lon(self.grid, c);
            if (80.0..=98.0).contains(&lo) && (28.0..42.0).contains(&la) && z[c as usize] > 3500.0 {
                let e = edge.entry((lo * 4.0).round() as i64).or_insert(la);
                *e = e.max(la);
            }
        }
        edge.values().sum::<f64>() / edge.len().max(1) as f64
    }
}

/// Coasts: land and sea where Earth has them, the shelf and the slope. The model knows only
/// the crust's edge (the 2 km isobath), not where Earth's shelves are wide: a coast drawn a
/// fixed 200 km inside the edge agrees on 0.949 of the surface, drowning 6% of Earth's land
/// and making land of sea 13% as large, and the targets ask for about that.
pub fn coasts(s: &mut Scorecard, h: &Heights) {
    let all = h.cells(|_| true);
    let land = h.cells(|c| h.real[c as usize] >= 0.0);
    let (z, r) = (h.model, h.real);
    s.range("coasts", "land and sea where Earth has them, 60°S–60°N", h.share(&all, |c| (z[c as usize] >= 0.0) == (r[c as usize] >= 0.0)), 0.93..=1.0, "");
    s.range("coasts", "Earth's land under the model's sea, share of Earth's land", h.share(&land, |c| z[c as usize] < 0.0), 0.0..=0.12, "");
    let invented = mean(h.grid, &all, |c| f64::from(u8::from(z[c as usize] >= 0.0 && r[c as usize] < 0.0))) / mean(h.grid, &all, |c| f64::from(u8::from(r[c as usize] >= 0.0)));
    s.range("coasts", "the model's land on Earth's sea, share of Earth's land", invented, 0.0..=0.15, "");
    for (name, lo, hi, want) in [("shelf, 0 to −200 m", -200.0, 0.0, 0.025..=0.05), ("slope, −200 to −2000 m", -2000.0, -200.0, 0.04..=0.07)] {
        let (m, e) = (h.share(&all, |c| (lo..hi).contains(&z[c as usize])), h.share(&all, |c| (lo..hi).contains(&r[c as usize])));
        s.range("coasts", format!("{name}, share of the surface (ETOPO1 {e:.3})"), m, want, "");
        if name.starts_with("slope") {
            s.gap("the slope drops 3 km over one fixed 90 km; Earth's widens and shoals where margins are old and sediment-laden");
        }
    }
}

/// Land by height, skill over the placeholder, overlap of high ground, roughness.
pub fn heights(s: &mut Scorecard, h: &Heights) {
    let (z, r) = (h.model, h.real);
    let land_m = h.cells(|c| z[c as usize] >= 0.0);
    let land_r = h.cells(|c| r[c as usize] >= 0.0);
    let band = |v: &[f64], cells: &[Cell], lo: f64, hi: f64| h.share(cells, |c| (lo..hi).contains(&v[c as usize]));
    s.range("shape", format!("land at 1–2 km, share of land (ETOPO1 {:.2})", band(r, &land_r, 1000.0, 2000.0)), band(z, &land_m, 1000.0, 2000.0), 0.10..=0.20, "")
        .gap("ranges rise as blocks with steep flanks: no wide foothills, no plate-edge uplands (North America's west), no plume domes or high blocks (Africa)");
    s.range("shape", format!("land above 3 km, share of land (ETOPO1 {:.3})", band(r, &land_r, 3000.0, 9000.0)), band(z, &land_m, 3000.0, 9000.0), 0.015..=0.035, "")
        .gap("PB2002's fast Arabia squeezes Iran into a 2.5 km plateau, and the Andean plateau runs on to 37°S");
    let all = h.cells(|_| true);
    let land = h.cells(|c| r[c as usize] >= 0.0);
    let deep = h.cells(|c| r[c as usize] < -2000.0);
    s.range("shape", "skill over flat continents and the age–depth curve, 60°S–60°N", h.skill(&all), 0.15..=1.0, "").gap("most of the error is the missing uplands' and the cliff-sided ranges'");
    s.range("shape", "skill over flat continents at 400 m, Earth's land", h.skill(&land), 0.1..=1.0, "")
        .gap("heights from the plates' crust thickness (proposal 0005, stage 2) miss Iran (a 60 km blob), the central Andes, the uplands on hot mantle, and the plains stand ~300 m high");
    s.range("shape", "skill over the age–depth curve, deep ocean", h.skill(&deep), 0.1..=1.0, "").gap("the sea stands ~100 m off where the continents' isostatic heights move the ocean's volume");
    s.range("shape", "overlap of land above 1 km with Earth's", h.overlap(1000.0, &all), 0.45..=1.0, "")
        .gap("Earth's 1–2 km uplands (the Cordillera, Africa's plateaus, Mongolia) are missing, and the model's high ground follows plate edges in uniform bands");
    s.range("shape", "overlap of land above 3 km with Earth's", h.overlap(3000.0, &all), 0.6..=1.0, "")
        .gap("Iran stands as a plateau on PB2002's fast Arabia, the Andean plateau runs on to 37°S, and Alaska stands as a plateau behind its arc");
    let flanks = |v: &[f64]| h.median_relief(v, &h.cells(|c| (1000.0..2000.0).contains(&v[c as usize])));
    s.range("shape", format!("relief between neighbouring cells on land at 1–2 km (ETOPO1 {:.0})", flanks(r)), flanks(z), 350.0..=750.0, "m")
        .gap("ranges and plateaus are raised whole, with cliff flanks: the 1–2 km band is mostly their steep sides");
    let floor = |v: &[f64]| h.median_relief(v, &h.cells(|c| v[c as usize] < -3000.0));
    s.range("shape", format!("relief between neighbouring cells on the deep sea floor (ETOPO1 {:.0})", floor(r)), floor(z), 220.0..=550.0, "m")
        .gap("no abyssal hills, fracture-zone troughs or seamount fields at this scale");
}

/// Tibet's outline and top.
pub fn tibet(s: &mut Scorecard, h: &Heights) {
    let (z, r) = (h.model, h.real);
    let high = |v: &[f64], lo0: f64, lo1: f64| {
        h.grid
            .cells()
            .filter(|&c| {
                let (la, lo) = lat_lon(h.grid, c);
                (25.0..45.0).contains(&la) && (lo0..lo1).contains(&lo) && v[c as usize] > 4000.0
            })
            .collect::<Vec<_>>()
    };
    s.range("Tibet", format!("northern edge at 80–98°E, °N (ETOPO1 {:.1})", h.tibet_north_edge(r)), h.tibet_north_edge(z), 36.4..=38.4, "").gap(
        "rivers wear the rim back a cell where it drops to the Tarim, which sits near sea level on its craton (Earth's at 1.2 km); the Qaidam and the Qilian Shan, past 37°N, lie beyond the squeeze",
    );
    s.range("Tibet", format!("area above 4 km, 70–105°E, million km² (ETOPO1 {:.2})", h.area_mkm2(&high(r, 70.0, 105.0))), h.area_mkm2(&high(z, 70.0, 105.0)), 1.6..=2.7, "")
        .gap("the plates' squeeze thickens Tibet's crust to 60–65 km over a rounder, smaller area than CRUST1.0's 70 km (proposal 0005, stage 2)");
    let top = |v: &[f64]| {
        let cells = high(v, 70.0, 105.0);
        mean(h.grid, &cells, |c| v[c as usize])
    };
    s.range("Tibet", format!("mean height above 4 km, m (ETOPO1 {:.0})", top(r)), top(z), 4500.0..=5000.0, "m");
    s.range("Tibet", format!("area above 4 km west of the Pamir, 55–72°E, million km² (ETOPO1 {:.2})", h.area_mkm2(&high(r, 55.0, 72.0))), h.area_mkm2(&high(z, 55.0, 72.0)), 0.0..=0.1, "")
        .gap("PB2002's Arabia converges at 3.4–3.7 cm/yr (~2.2 by GPS): its squeeze lifts Iran's weak terranes into a plateau whose highest patches reach 4 km");
}
