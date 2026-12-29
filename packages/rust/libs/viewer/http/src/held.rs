//! Locks that a panic elsewhere does not close: what they guard is caches, a job list and
//! the open universe, each whole between one change and the next, so the request after one
//! that failed is answered as usual.

use std::sync::{Mutex, MutexGuard, PoisonError, RwLock, RwLockReadGuard, RwLockWriteGuard};

/// A lock, held.
pub fn held<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// A lock held to read.
pub fn read<T>(l: &RwLock<T>) -> RwLockReadGuard<'_, T> {
    l.read().unwrap_or_else(PoisonError::into_inner)
}

/// A lock held to change what it guards.
pub fn changing<T>(l: &RwLock<T>) -> RwLockWriteGuard<'_, T> {
    l.write().unwrap_or_else(PoisonError::into_inner)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-SCENES-SERVER-022"))]
    fn a_panic_leaves_the_locks_open() {
        let (m, l) = (Arc::new(Mutex::new(1)), Arc::new(RwLock::new(1)));
        let (m2, l2) = (Arc::clone(&m), Arc::clone(&l));
        let failed = std::thread::spawn(move || {
            let _held = (held(&m2), changing(&l2));
            panic!("a request fails");
        })
        .join();
        assert!(failed.is_err());
        *held(&m) += 1;
        *changing(&l) += 1;
        assert_eq!((*held(&m), *read(&l)), (2, 2));
    }
}
