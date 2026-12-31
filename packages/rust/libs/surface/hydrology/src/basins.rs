//! Which hollows keep their water: a hollow whose lake would spill cuts its rim down and
//! drains, one whose lake dries first is a basin of its own, and the ground is drained to the
//! sea and to those basins' floors.
//!
//! Flooded from the sea, every hollow drains over its lowest rim, as if full. What its water
//! does there decides: spread to the rim, a lake loses to the air by its area, and if what
//! flows in keeps it full it spills, cuts its rim and leaves a valley; if not, it ends where
//! the air takes as much as flows in. A river big enough for a thin rim notches it before the
//! lake behind it stands that wide ([`NOTCH_M_KM_PER_M3_S`]). The land is then drained again
//! with those basins' floors as outlets, which may show smaller hollows inside them.
//!
//! Ground below sea level that land parts from the ocean is a hollow like any other: only a sea
//! whose water the air takes ends a river, and one that spills passes it on to the ocean.

use crate::{Budget, Drainage, NONE, drain_to};
use geoforge_core::grid::{Cell, Grid};

/// Sea parted from the ocean by land wider than this, km, is a lake below sea level (the
/// Caspian, 500 km from the Black Sea); one behind a narrower neck joins it by a strait too
/// thin for the grid (the Bosporus, Gibraltar, Bab-el-Mandeb).
pub const STRAIT_KM: f64 = 60.0;
/// Sea this wide is ocean however it is shut in, km² (the Mediterranean is 2.5 million).
pub const OCEAN_KM2: f64 = 1.5e6;
/// A river cuts a rim this much in section, m of height by km through it, for each m³/s it
/// brings: the White Nile, the Zambezi and the Murray pass rims of 0.3–2.4 on a 40 km grid of
/// Earth's heights, while the Aral Sea (3.5), Lake Chad (13), Balkhash (20) and the Tarim (400)
/// stay shut.
pub const NOTCH_M_KM_PER_M3_S: f64 = 3.0;
/// Basins inside basins are looked for this many times.
const ROUNDS: usize = 8;
/// A hollow shallower than this, m, is no hollow.
const DEEP_M: f64 = 0.5;

/// The water's side of it.
pub struct Balance<'a> {
    pub water: &'a Budget,
    /// Whether a hollow of these cells, this deep, m, can hold a lake at all.
    pub holds: &'a dyn Fn(&[Cell], f64) -> bool,
}

/// A world's drainage, settled: to the sea and to its closed basins' floors.
pub struct Settled {
    pub drainage: Drainage,
    /// Closed basins' floors, each the outlet of its basin.
    pub floors: Vec<Cell>,
    /// Sea cells of the ocean and of the seas a strait joins to it.
    pub open: Vec<bool>,
    /// Sea cells of the closed seas.
    pub shut: Vec<bool>,
}

/// A hollow of a drained surface.
pub struct Hollow {
    pub cells: Vec<Cell>,
    pub depth: f64,
}

/// The hollows of `d` over `elev` for which `land` holds, and each cell's hollow.
pub fn hollows(grid: &dyn Grid, elev: &[f32], d: &Drainage) -> (Vec<Hollow>, Vec<u32>) {
    let below = |c: usize| d.filled[c] - f64::from(elev[c]);
    let mut of = vec![NONE; elev.len()];
    let mut found: Vec<Hollow> = Vec::new();
    for s in 0..elev.len() {
        if of[s] != NONE || below(s) <= DEEP_M {
            continue;
        }
        let id = found.len() as u32;
        let mut hollow = Hollow { cells: vec![s as Cell], depth: 0.0 };
        of[s] = id;
        let mut next = 0;
        while let Some(&c) = hollow.cells.get(next) {
            next += 1;
            hollow.depth = hollow.depth.max(below(c as usize));
            for nb in grid.neighbors(c).iter().filter(|&nb| below(nb as usize) > DEEP_M) {
                if of[nb as usize] == NONE {
                    of[nb as usize] = id;
                    hollow.cells.push(nb);
                }
            }
        }
        found.push(hollow);
    }
    (found, of)
}

/// Settle where the water of `elev` ends (cells below 0 are sea), by its `balance`.
pub fn settle(grid: &dyn Grid, elev: &[f32], jitter: Option<&[f32]>, balance: &Balance<'_>) -> Settled {
    let sea = |c: Cell| elev[c as usize] < 0.0;
    let open = open_sea(grid, elev, balance);
    let mut floors: Vec<Cell> = Vec::new();
    let mut shut = vec![false; elev.len()];
    let has_sea = grid.cells().any(sea);
    let mut drainage = if has_sea {
        drain_to(grid, elev, jitter, &|c| open[c as usize], &[])
    } else if let Some(lowest) = grid.cells().min_by(|&a, &b| elev[a as usize].total_cmp(&elev[b as usize]).then(a.cmp(&b))) {
        floors.push(lowest);
        drain_to(grid, elev, jitter, &|_| false, &floors)
    } else {
        return Settled { drainage: Drainage { parent: Vec::new(), order: Vec::new(), filled: Vec::new() }, floors, open, shut };
    };
    for _ in 0..ROUNDS {
        let new = closed(grid, elev, &drainage, balance);
        let mut settled = true;
        // A closed sea is its own basin's floor.
        for &c in new.iter().filter(|h| sea(h[0])).flatten().filter(|&&c| sea(c)) {
            settled &= std::mem::replace(&mut shut[c as usize], true);
        }
        let dry: Vec<Cell> = new.iter().map(|h| h[0]).filter(|&c| !sea(c) && !floors.contains(&c)).collect();
        if settled && dry.is_empty() {
            break;
        }
        floors.extend(dry);
        drainage = drain_to(grid, elev, jitter, &|c| open[c as usize] || shut[c as usize], &floors);
    }
    Settled { drainage, floors, open, shut }
}

/// The hollows of `d` whose water ends in them, each its cells, lowest first.
fn closed(grid: &dyn Grid, elev: &[f32], d: &Drainage, b: &Balance<'_>) -> Vec<Vec<Cell>> {
    let (hollows, of) = hollows(grid, elev, d);
    let held: Vec<bool> = hollows.iter().map(|h| (b.holds)(&h.cells, h.depth)).collect();
    let hollow = |c: Cell| Some(of[c as usize]).filter(|&k| k != NONE && held[k as usize]).map(|k| k as usize);
    let mut left: Vec<usize> = hollows.iter().map(|h| h.cells.len()).collect();
    let mut into = vec![0.0; hollows.len()];
    let mut rim = vec![NONE; hollows.len()];
    let mut flow = vec![0.0; elev.len()];
    let mut out = Vec::new();
    // Upstream first; a hollow passes on what it does once its last cell is done.
    for &c in d.order.iter().rev() {
        let (i, to) = (c as usize, d.parent[c as usize]);
        let (from, passed) = match hollow(c) {
            None => (c, (flow[i] + b.water.runoff[i] * b.water.area_km2[i]) * b.water.keep[i]),
            Some(k) => {
                if to != NONE && hollow(to) != Some(k) {
                    rim[k] = c;
                }
                left[k] -= 1;
                if left[k] > 0 {
                    continue;
                }
                let cells = &hollows[k].cells;
                let sum = |per: &[f64]| cells.iter().map(|&x| per[x as usize] * b.water.area_km2[x as usize]).sum::<f64>();
                let river = into[k] + sum(&b.water.runoff);
                if into[k] + sum(&b.water.lake) < 0.0 && !notched(grid, elev, d, (cells, rim[k]), river, b.water.radius_km) {
                    let mut cells = cells.clone();
                    cells.sort_by(|&x, &y| elev[x as usize].total_cmp(&elev[y as usize]).then(x.cmp(&y)));
                    out.push(cells);
                    continue;
                }
                (rim[k], river)
            }
        };
        let to = if from == NONE { NONE } else { d.parent[from as usize] };
        if to != NONE {
            match hollow(to) {
                Some(k) => into[k] += passed.max(0.0),
                None => flow[to as usize] += passed.max(0.0),
            }
        }
    }
    out
}

/// Whether the river ending in the hollow `cells`, `flow` strong (mm/yr · km²), cuts through
/// the ground from its `rim` down to where the land beyond lies below its floor.
fn notched(grid: &dyn Grid, elev: &[f32], d: &Drainage, (cells, rim): (&[Cell], Cell), flow: f64, radius_km: f64) -> bool {
    let floor = cells.iter().map(|&c| elev[c as usize]).fold(f32::INFINITY, f32::min);
    let most = NOTCH_M_KM_PER_M3_S * crate::discharge(flow);
    let (mut c, mut cut) = (rim, 0.0);
    while c != NONE && elev[c as usize] >= floor && cut <= most {
        cut += f64::from(elev[c as usize] - floor) * grid.area_sr(c).sqrt() * radius_km;
        c = d.parent[c as usize];
    }
    cut <= most
}

/// Which sea cells are the ocean's: seas of [`OCEAN_KM2`] and more, and those a strait
/// ([`STRAIT_KM`]) joins to them, on and on. The largest sea is ocean whatever its size.
fn open_sea(grid: &dyn Grid, elev: &[f32], b: &Balance<'_>) -> Vec<bool> {
    let sea = |c: Cell| elev[c as usize] < 0.0;
    let mut of = vec![NONE; elev.len()];
    let mut seas: Vec<(f64, Vec<Cell>)> = Vec::new();
    for s in grid.cells().filter(|&c| sea(c)) {
        if of[s as usize] != NONE {
            continue;
        }
        let id = seas.len() as u32;
        of[s as usize] = id;
        let mut cells = vec![s];
        let mut next = 0;
        while let Some(&c) = cells.get(next) {
            next += 1;
            for nb in grid.neighbors(c).iter().filter(|&nb| sea(nb)) {
                if of[nb as usize] == NONE {
                    of[nb as usize] = id;
                    cells.push(nb);
                }
            }
        }
        seas.push((cells.iter().map(|&c| b.water.area_km2[c as usize]).sum(), cells));
    }
    let widest = seas.iter().map(|s| s.0).fold(0.0, f64::max);
    let mut open: Vec<bool> = seas.iter().map(|s| s.0 >= OCEAN_KM2.min(widest)).collect();
    if open.contains(&false) {
        // From the ocean's shores, across necks and through every sea they reach.
        let reach = STRAIT_KM / b.water.radius_km;
        let mut shores: Vec<usize> = (0..seas.len()).filter(|&k| open[k]).collect();
        while !shores.is_empty() {
            let from: Vec<Cell> = shores.iter().flat_map(|&k| seas[k].1.iter().copied()).collect();
            let near = geoforge_core::grid::distance_field(grid, from, reach + grid.spacing_rad(), |_| true);
            shores = (0..seas.len()).filter(|&k| !open[k] && seas[k].1.iter().any(|&c| near[c as usize].is_finite())).collect();
            shores.iter().for_each(|&k| open[k] = true);
        }
    }
    of.iter().map(|&k| k != NONE && open[k as usize]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::HydrologyParams;
    use geoforge_core::geom::UnitVec3;
    use geoforge_core::grid::{AnyGrid, GridSpec};

    const R: f64 = 6371.0;

    /// A 1° world: a flat land, 300 m high, from 40°W to 40°E and 30°S to 30°N, but where
    /// `height` says otherwise.
    struct Land {
        grid: AnyGrid,
        elev: Vec<f32>,
    }

    impl Land {
        fn new(height: impl Fn(f64, f64) -> Option<f32>) -> Self {
            let grid = GridSpec::Equirect { width: 360, height: 180 }.build().unwrap();
            let elev = grid
                .cells()
                .map(|c| {
                    let l = grid.center(c).to_lat_lon();
                    // It falls gently to its shores, so nothing but what is asked for is a hollow.
                    let inland = (40.0 - l.lon_deg.abs()).min(30.0 - l.lat_deg.abs());
                    if inland <= 0.0 { -3000.0 } else { height(l.lat_deg, l.lon_deg).unwrap_or(300.0 + inland as f32) }
                })
                .collect();
            Self { grid, elev }
        }

        /// Settled under `rain` (mm/yr by latitude and longitude), the air asking 1500 mm/yr.
        fn settled(&self, rain: impl Fn(f64, f64) -> f64) -> Settled {
            let rain: Vec<f64> = self
                .grid
                .cells()
                .map(|c| {
                    let l = self.grid.center(c).to_lat_lon();
                    rain(l.lat_deg, l.lon_deg)
                })
                .collect();
            let p = HydrologyParams::default();
            Budget::new(&self.grid, R, rain.iter().map(|&r| crate::methane::runoff_mm(r, 1500.0)).collect(), (&rain, &vec![1500.0; rain.len()]), &p).settle(
                &self.grid,
                &self.elev,
                &vec![0.5; rain.len()],
                None,
                &p,
            )
        }

        fn at(&self, lat: f64, lon: f64) -> Cell {
            self.grid.locate(UnitVec3::from_lat_lon(lat, lon))
        }

        /// Where water from a place ends.
        fn end(&self, s: &Settled, lat: f64, lon: f64) -> Cell {
            let mut c = self.at(lat, lon);
            while s.drainage.parent[c as usize] != NONE {
                c = s.drainage.parent[c as usize];
            }
            c
        }

        fn sea(&self, c: Cell) -> bool {
            self.elev[c as usize] < 0.0
        }
    }

    /// A bowl 14° across and 200 m deep in the land's middle, a smaller, deeper one in its floor.
    fn bowl(lat: f64, lon: f64) -> Option<f32> {
        let d = lat.hypot(lon);
        let inner = (lat - 3.0).hypot(lon - 3.0);
        if inner < 2.0 { Some(60.0 + 20.0 * inner as f32) } else { (d < 7.0).then_some(120.0 + 28.0 * d as f32) }
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-010"))]
    fn water_decides_which_hollows_drain() {
        let land = Land::new(bowl);
        let dry = land.settled(|_, _| 250.0);
        let end = land.end(&dry, 0.0, -6.0);
        assert!(!land.sea(end) && dry.floors.contains(&end), "a dry bowl keeps its water");
        assert!(land.elev[land.end(&dry, 3.0, 5.0) as usize] < 90.0, "at its lowest ground");
        assert!(land.sea(land.end(&dry, 0.0, 30.0)), "ground outside it drains to the sea");
        let wet = land.settled(|_, _| 2600.0);
        assert!(wet.floors.is_empty() && land.sea(land.end(&wet, 0.0, 0.0)), "a wet one spills");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-011"))]
    fn big_rivers_notch_thin_rims() {
        // A dry flat shut in by a low dam at the eastern shore, with rain near it alone.
        let dammed = |height: f32| {
            Land::new(move |lat, lon| {
                let valley = 60.0 + 4.0 * lat.abs() as f32;
                Some(if lat.abs() > 28.0 || lon < -38.0 {
                    1500.0
                } else if lon > 38.0 {
                    height
                } else {
                    valley + (38.0 - lon) as f32
                })
            })
        };
        let rain = |lat: f64, lon: f64| if lon > 30.0 && lat.abs() < 3.0 { 2600.0 } else { 0.0 };
        let (low, high) = (dammed(90.0), dammed(900.0));
        let ends = |l: &Land| l.sea(l.end(&l.settled(rain), 0.0, 30.0));
        assert!(ends(&low), "a river of 20,000 m³/s cuts a 30 m dam");
        assert!(!ends(&high), "not one of 840 m");
        assert!(!low.sea(low.end(&low.settled(|_, _| 60.0), 0.0, 30.0)), "nor a desert's trickle a low one");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-012"))]
    fn shut_seas_are_lakes() {
        // A sea 8° across in the land's middle, and the same with a channel to the ocean but
        // for its last cell.
        let caspian = Land::new(|lat, lon| (lat.hypot(lon) < 4.0).then_some(-500.0));
        let black = Land::new(|lat, lon| (lat.hypot(lon) < 4.0 || (lat.abs() < 1.0 && lon > 0.0 && lon < 38.9)).then_some(-500.0));
        let middle = |l: &Land| l.at(0.0, 0.0) as usize;
        let dry = |_: f64, _: f64| 300.0;
        assert!(caspian.settled(dry).shut[middle(&caspian)]);
        assert!(!caspian.settled(|_, _| 2600.0).shut[middle(&caspian)], "one that spills drains to the ocean");
        assert!(!black.settled(dry).shut[middle(&black)], "a strait joins it");
        assert!(!caspian.settled(dry).shut[caspian.at(0.0, 100.0) as usize], "the ocean is never shut");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-016"))]
    fn ponds_below_the_sea_pass_rivers_on() {
        // A wide low with a pond below sea level in it, and a dry bowl elsewhere to settle first.
        let land = Land::new(|lat, lon| {
            let low = lat.hypot(lon);
            if low < 1.5 {
                Some(-20.0)
            } else if low < 9.0 {
                Some(20.0 + 10.0 * low as f32)
            } else {
                bowl(lat, lon + 25.0)
            }
        });
        let s = land.settled(|_, lon| if lon > -14.0 { 2600.0 } else { 250.0 });
        assert!(!s.floors.is_empty(), "the bowl stays closed");
        let (pond, end) = (land.at(0.0, 0.0) as usize, land.end(&s, 0.0, 5.0) as usize);
        assert!(!s.open[pond] && !s.shut[pond], "the pond is neither ocean nor closed");
        assert!(s.open[end], "and its river ends in the ocean");
    }

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-HYDROLOGY-WATER-017"))]
    fn rivers_follow_a_hollow_s_deepest_ground() {
        // A square hollow, its mouth in the middle of its eastern side and a trench bending
        // round by the south from its western one.
        let land = Land::new(|lat, lon| {
            let trench = (lat + 6.0).abs() < 1.0 && lon.abs() < 9.0 || lon.abs() > 7.0 && lon.abs() < 9.0 && lat > -7.0 && lat < 1.0;
            if lat.abs() < 1.0 && lon > 9.0 {
                return Some(290.0 - lon as f32);
            }
            (lat.abs() < 9.0 && lon.abs() < 9.0).then_some(if trench { 20.0 } else { 200.0 })
        });
        let s = land.settled(|_, _| 2600.0);
        let (mut c, mut south) = (land.at(-0.5, -8.5), 0.0f64);
        while s.drainage.parent[c as usize] != NONE {
            c = s.drainage.parent[c as usize];
            let l = land.grid.center(c).to_lat_lon();
            if l.lon_deg.abs() < 6.0 {
                south = south.min(l.lat_deg);
            }
        }
        assert!(south < -5.0, "the way out goes by the trench: {south}");
    }
}
