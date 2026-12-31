//! The marks of one map: what lies on its window, cell by cell.

use crate::{At, Ground, Lay, Mark, Marks};
use geoforge_core::geom::UnitVec3;
use geoforge_local_terrain::window::Window;

/// A way set down by hand, cell by cell.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Laid {
    pub road: bool,
    pub cells: Vec<usize>,
}

/// What a hand has set down on a window; empty where it has not.
#[derive(Debug, Clone, Default)]
pub struct Hand {
    pub places: Vec<Mark>,
    pub sites: Vec<Mark>,
    pub ways: Vec<Laid>,
    ground: Vec<Option<Ground>>,
    kept: Vec<bool>,
}

impl Hand {
    /// What of `marks` lies on `w`.
    #[must_use]
    pub fn on(marks: &Marks, w: &Window) -> Self {
        let mut h = Self { places: marks.places.clone(), sites: marks.sites.clone(), ..Self::default() };
        for s in &marks.ground {
            let to = Some(s.ground).filter(|&g| g != Ground::Made);
            along(w, &s.line, s.km, |i| {
                h.ground.resize(w.len(), None);
                h.ground[i] = to;
            });
        }
        for way in &marks.ways {
            if way.lay == Lay::Keep {
                along(w, &way.line, way.km, |i| {
                    h.kept.resize(w.len(), false);
                    h.kept[i] = true;
                });
            } else {
                h.ways.extend(course(w, &way.line).into_iter().map(|cells| Laid { road: way.lay == Lay::Road, cells }));
            }
        }
        h
    }

    /// What cell `i` is put to by hand.
    #[must_use]
    pub fn ground(&self, i: usize) -> Option<Ground> {
        self.ground.get(i).copied().flatten()
    }

    /// Whether ways keep off cell `i`.
    #[must_use]
    pub fn kept(&self, i: usize) -> bool {
        self.kept.get(i).copied().unwrap_or(false)
    }
}

fn spots(w: &Window, line: &[At]) -> Vec<(f64, f64)> {
    line.iter().map(|p| w.position(UnitVec3::from_lat_lon(p[0], p[1]))).collect()
}

/// Do something with each cell of `w` within `km` of `line`.
fn along(w: &Window, line: &[At], km: f64, mut f: impl FnMut(usize)) {
    let far = (km / w.cell_km).max(0.71);
    let spots = spots(w, line);
    let last = spots.len() - 1;
    for k in 0..last.max(1) {
        let (a, b) = (spots[k], spots[(k + 1).min(last)]);
        let (run, rise) = (b.0 - a.0, b.1 - a.1);
        let long = run * run + rise * rise;
        // The line goes round the back of the world, not over the map.
        if long > (w.len() as f64) {
            continue;
        }
        let cells = |p: f64, q: f64, most: usize| ((p.min(q) - far).max(0.0) as usize)..((p.max(q) + far + 1.0).clamp(0.0, most as f64) as usize);
        for y in cells(a.1, b.1, w.height) {
            for x in cells(a.0, b.0, w.width) {
                let (dx, dy) = (x as f64 + 0.5 - a.0, y as f64 + 0.5 - a.1);
                let t = if long > 0.0 { ((dx * run + dy * rise) / long).clamp(0.0, 1.0) } else { 0.0 };
                if (dx - t * run).hypot(dy - t * rise) <= far {
                    f(y * w.width + x);
                }
            }
        }
    }
}

/// The cells `line` runs through, each beside the last: a run for each time it is on `w`.
fn course(w: &Window, line: &[At]) -> Vec<Vec<usize>> {
    let mut runs: Vec<Vec<usize>> = vec![Vec::new()];
    for pair in spots(w, line).windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let steps = (b.0 - a.0).abs().max((b.1 - a.1).abs()).ceil().max(1.0);
        if steps > (w.width + w.height) as f64 {
            runs.push(Vec::new());
            continue;
        }
        for s in 0..=steps as usize {
            let t = s as f64 / steps;
            let (x, y) = (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t);
            let on = x >= 0.0 && y >= 0.0 && x < w.width as f64 && y < w.height as f64;
            let Some(run) = runs.last_mut() else { continue };
            let i = y.max(0.0) as usize * w.width + x.max(0.0) as usize;
            if on && run.last() != Some(&i) {
                run.push(i);
            } else if !on && !run.is_empty() {
                runs.push(Vec::new());
            }
        }
    }
    runs.retain(|r| r.len() > 1);
    runs
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Stroke, Way};

    /// The point `x`, `y` km east and south of the window's middle.
    fn off(x: f64, y: f64) -> At {
        let deg = 1.0 / 6371.0_f64.to_radians();
        [-y * deg, x * deg]
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-MARKS-LAID-001"))]
    fn strokes_cover_what_lies_by_their_line_the_last_over_the_rest() {
        let w = Window::new((0.0, 0.0), 20.0, 0.2, 6371.0).unwrap();
        let stroke = |ground, km, line| Stroke { ground, km, line };
        let ground = vec![stroke(Ground::Woods, 1.0, vec![off(-5.0, 0.0), off(5.0, 0.0)]), stroke(Ground::Fields, 1.0, vec![off(5.0, 0.0)]), stroke(Ground::Made, 0.5, vec![off(-5.0, 0.0)])];
        let h = Hand::on(&Marks { ground, ..Marks::default() }, &w);
        let at = |x: f64, y: f64| h.ground(w.cell(UnitVec3::from_lat_lon(off(x, y)[0], off(x, y)[1])).unwrap());
        assert_eq!([at(0.0, 0.7), at(0.0, 1.3), at(5.0, 0.1), at(-5.0, 0.1)], [Some(Ground::Woods), None, Some(Ground::Fields), None]);
        let km2 = (0..w.len()).filter(|&i| h.ground(i) == Some(Ground::Fields)).count() as f64 * 0.04;
        assert!((km2 - std::f64::consts::PI).abs() < 0.15, "{km2}");
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-MARKS-LAID-002"))]
    fn a_way_runs_cell_by_cell_and_only_on_the_map() {
        let w = Window::new((0.0, 0.0), 20.0, 0.2, 6371.0).unwrap();
        let way = |lay, line| Way { lay, km: 0.5, line };
        let ways = vec![way(Lay::Road, vec![off(-3.0, -1.0), off(4.0, 2.0), off(200.0, 2.0)]), way(Lay::Lane, vec![off(500.0, 0.0), off(510.0, 0.0)]), way(Lay::Keep, vec![off(0.0, 5.0)])];
        let h = Hand::on(&Marks { ways, ..Marks::default() }, &w);
        assert_eq!(h.ways.len(), 1);
        assert!(h.ways[0].road && h.ways[0].cells.windows(2).all(|p| w.round(p[0]).any(|(j, _)| j == p[1])), "each beside the last");
        let kept = |p: At| h.kept(w.cell(UnitVec3::from_lat_lon(p[0], p[1])).unwrap());
        assert!(kept(off(0.2, 5.2)) && !kept(off(0.0, 4.0)));
    }
}
