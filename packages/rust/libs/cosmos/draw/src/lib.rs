//! Deterministic draws from a seed.

use geoforge_core::seed::{Seed, range, unit};

/// Deterministic draws from a seed: each call uses a fresh labelled child.
pub struct Draw {
    seed: Seed,
    n: u64,
}

impl Draw {
    pub fn new(seed: Seed) -> Self {
        Self { seed, n: 0 }
    }
    pub fn u(&mut self) -> f64 {
        self.n += 1;
        unit(self.seed.child_u64(b"draw", self.n))
    }
    pub fn range(&mut self, lo: f64, hi: f64) -> f64 {
        self.n += 1;
        range(self.seed.child_u64(b"draw", self.n), lo, hi)
    }
    /// A whole number from `lo` to `hi`, both included, equally likely.
    pub fn int(&mut self, lo: u32, hi: u32) -> u32 {
        lo + ((self.u() * f64::from(hi - lo + 1)) as u32).min(hi - lo)
    }
    pub fn normal(&mut self, mean: f64, sd: f64) -> f64 {
        let u1 = self.u().max(1e-12);
        let u2 = self.u();
        mean + sd * (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }

    /// A Rayleigh deviate with scale `sigma` (its mode).
    pub fn rayleigh(&mut self, sigma: f64) -> f64 {
        sigma * (-2.0 * self.u().max(1e-12).ln()).sqrt()
    }

    /// A Poisson count with mean `mean`.
    pub fn poisson(&mut self, mean: f64) -> usize {
        if mean <= 0.0 {
            return 0;
        }
        if mean > 50.0 {
            return self.normal(mean, mean.sqrt()).round().max(0.0) as usize;
        }
        let (limit, mut p, mut k) = ((-mean).exp(), 1.0, 0);
        loop {
            p *= self.u();
            if p <= limit {
                return k;
            }
            k += 1;
        }
    }

    /// A direction drawn evenly over the sphere.
    pub fn direction(&mut self) -> [f64; 3] {
        let z = 2.0 * self.u() - 1.0;
        let phi = std::f64::consts::TAU * self.u();
        let s = (1.0 - z * z).sqrt();
        [s * phi.cos(), s * phi.sin(), z]
    }

    /// A rotation drawn evenly over all orientations (Shoemake 1992), as a matrix.
    pub fn rotation(&mut self) -> [[f64; 3]; 3] {
        let (u1, u2, u3) = (self.u(), self.u(), self.u());
        let tau = std::f64::consts::TAU;
        let (a, b) = ((1.0 - u1).sqrt(), u1.sqrt());
        let (x, y, z, w) = (a * (tau * u2).sin(), a * (tau * u2).cos(), b * (tau * u3).sin(), b * (tau * u3).cos());
        [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
            [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
            [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
        ]
    }

    /// A standard normal deviate.
    pub fn gauss(&mut self) -> f64 {
        self.normal(0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("COSMOS-DRAW-DRAWS-001"))]
    fn the_same_seed_draws_the_same_numbers() {
        let take = |seed| {
            let mut d = Draw::new(Seed(seed));
            (0..50).map(|_| d.u()).collect::<Vec<f64>>()
        };
        assert_eq!(take(7), take(7));
        assert_ne!(take(7), take(8));
    }

    #[test]
    #[cfg_attr(any(), bloomery("COSMOS-DRAW-DRAWS-002"))]
    fn draws_keep_their_ranges_and_means() {
        let mut d = Draw::new(Seed(3));
        let n = 20_000;
        assert!((0..n).all(|_| (2.0..5.0).contains(&d.range(2.0, 5.0))));
        let ints: Vec<u32> = (0..n).map(|_| d.int(1, 6)).collect();
        assert!(ints.iter().all(|i| (1..=6).contains(i)) && ints.contains(&1) && ints.contains(&6));
        let mean = (0..n).map(|_| d.poisson(4.0) as f64).sum::<f64>() / f64::from(n);
        assert!((mean - 4.0).abs() < 0.1, "{mean}");
        let v = d.direction();
        assert!((v[0] * v[0] + v[1] * v[1] + v[2] * v[2] - 1.0).abs() < 1e-12);
    }
}
