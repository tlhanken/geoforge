//! What was worked out for one request kept for the next, the oldest let go when too much is.

use std::collections::VecDeque;
use std::sync::Arc;

/// Answers kept by what was asked, newest last, up to so many bytes.
pub struct Shelf<K, V> {
    kept: VecDeque<(K, usize, Arc<V>)>,
    bytes: usize,
    most: usize,
}

impl<K: PartialEq, V> Shelf<K, V> {
    /// An empty shelf that keeps at most `most` bytes.
    #[must_use]
    pub const fn new(most: usize) -> Self {
        Self { kept: VecDeque::new(), bytes: 0, most }
    }

    /// What is kept under `key`.
    pub fn find(&self, key: &K) -> Option<Arc<V>> {
        self.kept.iter().find(|(k, _, _)| k == key).map(|(_, _, v)| Arc::clone(v))
    }

    /// Keep `value`, `bytes` long, under `key`, and hand it back.
    pub fn keep(&mut self, key: K, value: V, bytes: usize) -> Arc<V> {
        let value = Arc::new(value);
        self.bytes += bytes;
        self.kept.push_back((key, bytes, Arc::clone(&value)));
        while self.bytes > self.most {
            let Some((_, bytes, _)) = self.kept.pop_front() else { break };
            self.bytes -= bytes;
        }
        value
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("VIEWER-HTTP-REQUESTS-006"))]
    fn the_oldest_are_let_go() {
        let mut s = Shelf::new(100);
        let first = s.keep("a", 1, 60);
        assert!(Arc::ptr_eq(&first, &s.find(&"a").unwrap()));
        s.keep("b", 2, 40);
        assert!(s.find(&"a").is_some() && s.find(&"c").is_none());
        s.keep("c", 3, 30);
        assert!(s.find(&"a").is_none(), "the oldest goes");
        assert_eq!((s.find(&"b").as_deref(), s.find(&"c").as_deref()), (Some(&2), Some(&3)));
        // One too big for the shelf is still handed back.
        assert_eq!(*s.keep("d", 4, 500), 4);
        assert!(s.find(&"d").is_none());
    }
}
