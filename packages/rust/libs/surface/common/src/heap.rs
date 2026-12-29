//! Min-heap ordering wrapper for priority-queue traversals keyed by an `f64` cost.

use std::cmp::Ordering;

/// Entry ordered as a min-heap by its `f64` priority (via [`f64::total_cmp`]), breaking ties by
/// `T` in reverse order (FIFO for monotonically increasing sequence numbers or cell IDs).
#[derive(Clone, Copy, Debug)]
pub struct MinItem<T>(pub f64, pub T);

impl<T: Ord> PartialEq for MinItem<T> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl<T: Ord> Eq for MinItem<T> {}

impl<T: Ord> Ord for MinItem<T> {
    fn cmp(&self, other: &Self) -> Ordering {
        other.0.total_cmp(&self.0).then_with(|| other.1.cmp(&self.1))
    }
}

impl<T: Ord> PartialOrd for MinItem<T> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
