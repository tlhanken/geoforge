//! Getting about a map cell by cell: what is nearest by the cost of going there, and the way.

use geoforge_local_terrain::window::Window;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// What each cell is nearest to, how far that is, and the next cell on the way there.
pub struct Reach {
    pub cost: Vec<f32>,
    /// Which of the sources, `u32::MAX` for none.
    pub nearest: Vec<u32>,
    pub next: Vec<u32>,
    /// The cell a leap to `next` passes through, `u32::MAX` for a plain step.
    through: Vec<u32>,
}

/// A leap over two cells by the corner between them goes this share of the way through either.
const LEAPS: f32 = 0.926;

struct Open(f32, u32);
impl PartialEq for Open {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Open {}
impl PartialOrd for Open {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Open {
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.total_cmp(&self.0).then_with(|| o.1.cmp(&self.1))
    }
}

impl Reach {
    /// Spread from the cells of `sources`, no further than `most`, where a step from one cell
    /// to the next costs `step(from, to, km)`, or cannot be made.
    #[must_use]
    pub fn from(w: &Window, sources: &[usize], most: f32, step: impl Fn(usize, usize, f64) -> Option<f32>) -> Self {
        Self::spread(w, sources, most, step, |_| false, false)
    }

    /// As [`Reach::from`], turning by sixteenths and not eighths, and ending when it comes to a cell
    /// where `there` holds.
    #[must_use]
    pub fn finely(w: &Window, sources: &[usize], most: f32, step: impl Fn(usize, usize, f64) -> Option<f32>, there: impl Fn(usize) -> bool) -> Self {
        Self::spread(w, sources, most, step, there, true)
    }

    fn spread(w: &Window, sources: &[usize], most: f32, step: impl Fn(usize, usize, f64) -> Option<f32>, there: impl Fn(usize) -> bool, finely: bool) -> Self {
        let n = w.len();
        let mut r = Self { cost: vec![f32::INFINITY; n], nearest: vec![u32::MAX; n], next: (0..n as u32).collect(), through: vec![u32::MAX; n] };
        let mut open = BinaryHeap::new();
        for (k, &i) in sources.iter().enumerate() {
            if r.nearest[i] == u32::MAX {
                (r.cost[i], r.nearest[i]) = (0.0, k as u32);
                open.push(Open(0.0, i as u32));
            }
        }
        while let Some(Open(cost, i)) = open.pop() {
            let i = i as usize;
            if there(i) {
                break;
            }
            if cost > r.cost[i] {
                continue;
            }
            let mut come = |j: usize, on: f32, through: u32| {
                if on < r.cost[j] && on <= most {
                    (r.cost[j], r.nearest[j], r.next[j], r.through[j]) = (on, r.nearest[i], i as u32, through);
                    open.push(Open(on, j as u32));
                }
            };
            for (j, km) in w.round(i) {
                let Some(more) = step(i, j, km) else { continue };
                come(j, cost + more, u32::MAX);
                if finely {
                    for (k, km) in w.beyond(i, j) {
                        if let Some(then) = step(j, k, km) {
                            come(k, cost + LEAPS * (more + then), j as u32);
                        }
                    }
                }
            }
        }
        r
    }

    /// The cells from `i` to its source, both among them; none if it was not reached.
    #[must_use]
    pub fn way(&self, i: usize) -> Vec<usize> {
        if self.nearest[i] == u32::MAX {
            return Vec::new();
        }
        let mut way = vec![i];
        let mut at = i;
        while self.next[at] as usize != at {
            way.extend((self.through[at] != u32::MAX).then_some(self.through[at] as usize));
            at = self.next[at] as usize;
            way.push(at);
        }
        way
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WAYS-001"))]
    fn the_way_goes_round_what_cannot_be_crossed() {
        let w = Window::new((0.0, 0.0), 10.0, 1.0, 6371.0).unwrap();
        let at = |x: usize, y: usize| y * w.width + x;
        // A wall across the middle with a gap at its east end.
        let wall = |i: usize| i / w.width == 20 && i % w.width != w.width - 1;
        let r = Reach::from(&w, &[at(5, 10)], f32::INFINITY, |_, to, km| (!wall(to)).then_some(km as f32));
        let way = r.way(at(5, 30));
        assert_eq!((way[0], way[way.len() - 1]), (at(5, 30), at(5, 10)));
        assert!(way.contains(&at(w.width - 1, 20)) && way.iter().all(|&i| !wall(i)));
        assert!(r.way(at(5, 20)).is_empty(), "nothing comes to the wall itself");
    }

    #[test]
    #[cfg_attr(any(), bloomery("LOCAL-COUNTRY-WAYS-006"))]
    fn ways_turn_by_sixteenths() {
        let w = Window::new((0.0, 0.0), 10.0, 1.0, 6371.0).unwrap();
        let at = |x: usize, y: usize| y * w.width + x;
        let (from, to) = (at(5, 10), at(25, 20));
        let r = Reach::finely(&w, &[from], f32::INFINITY, |_, _, km| Some(km as f32), |_| false);
        assert!((r.cost[to] - 500f32.sqrt()).abs() < 0.02, "straight there: {}", r.cost[to]);
        let way = r.way(to);
        assert!(way.windows(2).all(|p| w.round(p[0]).any(|(j, _)| j == p[1])), "cell by cell");
        // Never far from the straight line.
        assert!(way.iter().all(|&i| ((i / w.width) as f64 - 10.0 - ((i % w.width) as f64 - 5.0) / 2.0).abs() < 1.0));
        let walled = Reach::finely(&w, &[from], f32::INFINITY, |_, to, km| (to / w.width != 15).then_some(km as f32), |_| false);
        assert_eq!(walled.nearest[to], u32::MAX, "none leaps a wall");
    }
}
