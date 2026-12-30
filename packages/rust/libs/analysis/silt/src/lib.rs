//! The plains rivers lay down: as wide as the rock they carry can build. Steep ground yields the
//! most rock and a river gathers it on its way; a lake keeps it.

use geoforge_core::grid::{Cell, Grid, distance_field};
use geoforge_core::shapes::Network;
use geoforge_products::surface::{RiverNode, RiverReach};

/// The least flow that lays down a plain of its own, m³/s.
const GREAT_RIVER_M3_S: f64 = 300.0;
/// Relief within 20 km below which ground is a plain, m: the Ganges' is 20 to 40, the hills
/// beside it over 100.
const PLAIN_M: f64 = 50.0;
/// The rock a square kilometre along a river yields in a year where its relief is 500 m, Mt, and
/// the power of its relief it goes by.
const YIELD_MT_KM2: f64 = 9e-4;
const YIELD_POWER: f64 = 1.5;
/// The strip of ground along a river that yields its rock, km wide, whatever the size of the cells.
const BANKS_KM: f64 = 56.0;
/// How far a river's silt lies to each side for the root of each Mt it brings a year, km, set so
/// that it covers about as much of Earth as it does (2.6% of land outside Antarctica, by the FAO).
const SPREAD_KM: f64 = 5.0;
/// The farthest it lies, km.
const FARTHEST_KM: f64 = 200.0;
/// Silt lies no higher over its river than this, m.
const RISE_M: f64 = 8.0;
/// On ground lower than this rivers part and fan out, m, and their silt lies twice as far.
const DELTA_M: f64 = 12.0;

/// What rivers laid down, cell by cell.
#[derive(Debug, Clone, Default)]
pub struct Silt {
    /// The share of the cell that is a great river's silt.
    pub share: Vec<f64>,
    /// That river's flow, m³/s; 0 where there is none.
    pub river_m3_s: Vec<f64>,
}

impl Silt {
    #[must_use]
    pub fn none(cells: usize) -> Self {
        Self { share: vec![0.0; cells], river_m3_s: vec![0.0; cells] }
    }

    /// The silt of `rivers` on ground of these heights, m (below 0: sea), and relief within
    /// 20 km, m.
    #[must_use]
    pub fn laid(grid: &dyn Grid, radius_km: f64, (elev, relief): (&[f64], &[f32]), rivers: &Network<RiverNode, RiverReach>) -> Self {
        let mut out = Self::none(grid.len());
        let load = loads(grid, radius_km, relief, rivers);
        let flow = great_rivers(elev, rivers);
        let across = grid.spacing_rad() * radius_km;
        let plain = |c: usize| elev[c] >= 0.0 && f64::from(relief[c]) < PLAIN_M;
        for (c, river, away) in nearest(grid, (2.0 * FARTHEST_KM + across) / radius_km, &flow, plain) {
            if elev[c] - elev[river] <= RISE_M {
                out.share[c] = covered(width_km(load[river], elev[c], relief[c]), away * radius_km, across);
            }
            if out.share[c] > 0.0 {
                out.river_m3_s[c] = flow[river];
            }
        }
        out
    }
}

/// The flow of each cell on land that a great river crosses, m³/s; 0 elsewhere.
fn great_rivers(elev: &[f64], rivers: &Network<RiverNode, RiverReach>) -> Vec<f64> {
    let mut flow = vec![0.0; elev.len()];
    for node in rivers.nodes.rows.values() {
        let c = node.cell as usize;
        if node.discharge_m3_s >= GREAT_RIVER_M3_S && elev[c] >= 0.0 {
            flow[c] = node.discharge_m3_s;
        }
    }
    flow
}

/// How far to each side the silt of a river with this load, Mt a year, lies on ground of this
/// height and relief, km.
fn width_km(load: f64, elev: f64, relief: f32) -> f64 {
    let fan = if elev < DELTA_M { 2.0 } else { 1.0 };
    // Between hills a valley is narrower than its river could make it (Egypt's is a tenth).
    let shut_in = (PLAIN_M / f64::from(relief).max(PLAIN_M)).powi(2);
    (SPREAD_KM * load.sqrt()).min(FARTHEST_KM) * fan * shut_in
}

/// The share of a cell `across` km wide, `away` km from a river, that lies within `wide` km of it.
fn covered(wide: f64, away: f64, across: f64) -> f64 {
    let (near, far) = ((away - 0.5 * across).max(-wide), (away + 0.5 * across).min(wide));
    ((far - near) / across).clamp(0.0, 1.0)
}

/// The rock each river cell passes in a year, Mt: its own ground's and all that comes down to it.
fn loads(grid: &dyn Grid, radius_km: f64, relief: &[f32], rivers: &Network<RiverNode, RiverReach>) -> Vec<f64> {
    let mut load = vec![0.0; grid.len()];
    for node in rivers.nodes.rows.values() {
        let steep = f64::from(relief[node.cell as usize]) / 500.0;
        load[node.cell as usize] = YIELD_MT_KM2 * BANKS_KM * grid.area_sr(node.cell).sqrt() * radius_km * steep.powf(YIELD_POWER);
    }
    for (from, to) in downstream(grid.len(), rivers) {
        load[to] += load[from];
    }
    load
}

/// Each reach's cells, from and to, after every reach that comes down to it.
fn downstream(cells: usize, rivers: &Network<RiverNode, RiverReach>) -> Vec<(usize, usize)> {
    let cell = |key| rivers.nodes.get(key).map(|n| n.cell as usize);
    let (mut to, mut waits) = (vec![None; cells], vec![0u32; cells]);
    for (from, next) in rivers.edges.iter().filter_map(|e| cell(e.from).zip(cell(e.to))) {
        to[from] = Some(next);
        waits[next] += 1;
    }
    let mut ready: Vec<usize> = (0..cells).filter(|&c| waits[c] == 0).collect();
    let mut out = Vec::with_capacity(rivers.edges.len());
    while let Some(c) = ready.pop() {
        let Some(next) = to[c] else { continue };
        out.push((c, next));
        waits[next] -= 1;
        if waits[next] == 0 {
            ready.push(next);
        }
    }
    out
}

/// The cells of rivers with a `flow` and the `open` ground within `reach` (radians) over it: each
/// with its nearest river's cell and how far that is.
fn nearest(grid: &dyn Grid, reach: f64, flow: &[f64], open: impl Fn(usize) -> bool) -> Vec<(usize, usize, f64)> {
    let great = grid.cells().filter(|&c| flow[c as usize] > 0.0);
    let away = distance_field(grid, great, reach, |c| open(c as usize));
    let by_distance = |a: &Cell, b: &Cell| away[*a as usize].total_cmp(&away[*b as usize]).then(a.cmp(b));
    let mut cells: Vec<Cell> = grid.cells().filter(|&c| away[c as usize].is_finite()).collect();
    cells.sort_by(by_distance);
    let mut river: Vec<Option<usize>> = (0..grid.len()).map(|c| (flow[c] > 0.0).then_some(c)).collect();
    for &c in &cells {
        if river[c as usize].is_none() {
            river[c as usize] = grid.neighbors(c).iter().filter(|&n| river[n as usize].is_some()).min_by(by_distance).and_then(|n| river[n as usize]);
        }
    }
    cells.into_iter().filter_map(|c| river[c as usize].map(|r| (c as usize, r, away[c as usize]))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_core::grid::GridSpec;
    use geoforge_core::key::Key;
    use geoforge_core::shapes::Edge;

    /// Silt of a river along the equator over a plain 100 m high, on a world `width` cells round:
    /// its first 10° in hills of this relief, m, and its last 10° in a valley between hills of
    /// `banks`; where it is at 30° and at 45°.
    fn river(width: u32, hills: f32, banks: f32) -> (Silt, usize, usize) {
        let grid = GridSpec::Equirect { width, height: width / 2 }.build().unwrap();
        let (degree, row) = (width / 360, width / 4 * width);
        let relief: Vec<f32> = (0..grid.len() as u32)
            .map(|c| match c % width / degree {
                0..10 => hills,
                40.. => banks,
                _ => 10.0,
            })
            .collect();
        let mut rivers = Network::default();
        for cell in row..row + 50 * degree {
            rivers.nodes.insert(Key(u64::from(cell) + 1), RiverNode { cell, discharge_m3_s: 5000.0 });
            if cell > row {
                let attrs = RiverReach { strahler_order: 5, discharge_m3_s: 5000.0 };
                rivers.edges.push(Edge { from: Key(u64::from(cell)), to: Key(u64::from(cell) + 1), attrs });
            }
        }
        let at = |x: u32| (row + x * degree) as usize;
        (Silt::laid(&grid, 6371.0, (&vec![100.0; grid.len()], &relief), &rivers), at(30), at(45))
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-SILT-PLAINS-001"))]
    fn plains_are_as_wide_as_the_load_builds() {
        let ((low, at, _), (high, ..)) = (river(720, 20.0, 10.0), river(720, 1500.0, 10.0));
        let beside = at + 720;
        assert!(high.share[at] == 1.0 && high.share[beside] > 0.5, "mountains fill the cell and the next: {} {}", high.share[at], high.share[beside]);
        assert!(low.share[at] < 0.5 && low.share[beside] == 0.0, "low hills not even the river's own: {}", low.share[at]);
        assert_eq!(high.river_m3_s[beside], 5000.0, "the river that laid it is known");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-SILT-PLAINS-003"))]
    fn plains_are_as_wide_on_any_grid() {
        let covers = |width: u32| river(width, 1500.0, 10.0).0.share.iter().sum::<f64>() / f64::from(width * width);
        let (coarse, fine) = (covers(360), covers(1440));
        assert!((coarse / fine - 1.0).abs() < 0.15, "{coarse} of the world on a coarse grid, {fine} on a fine one");
    }

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-SILT-PLAINS-002"))]
    fn narrow_valleys_keep_their_share() {
        let (silt, open, shut) = river(720, 1500.0, 200.0);
        assert!(silt.share[shut] > 0.0 && silt.share[shut] < 0.5 * silt.share[open], "{} of {}", silt.share[shut], silt.share[open]);
        assert_eq!(silt.share[shut + 720], 0.0, "nothing on the hills beside it");
        assert_eq!((covered(5.0, 0.0, 20.0), covered(40.0, 40.0, 20.0), covered(40.0, 80.0, 20.0)), (0.5, 0.5, 0.0));
    }
}
