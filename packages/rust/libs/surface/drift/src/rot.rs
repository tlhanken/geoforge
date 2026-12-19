//! Rotations of the sphere: a plate's turning since its frame was set.

use geoforge_core::geom::{UnitVec3, Vec3};

/// A rotation, as the rows of a 3×3 orthonormal matrix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rot([Vec3; 3]);

impl Rot {
    pub(crate) const IDENTITY: Self = Self([Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)]);

    /// About the unit `axis` by `angle` radians, right-handed (Rodrigues).
    pub(crate) fn about(axis: Vec3, angle: f64) -> Self {
        let (s, c) = angle.sin_cos();
        let t = 1.0 - c;
        let Vec3 { x, y, z } = axis;
        Self([
            Vec3::new(c + x * x * t, x * y * t - z * s, x * z * t + y * s),
            Vec3::new(y * x * t + z * s, c + y * y * t, y * z * t - x * s),
            Vec3::new(z * x * t - y * s, z * y * t + x * s, c + z * z * t),
        ])
    }

    /// The turning of angular velocity `omega` (rad/Myr) over `dt` Myr.
    pub(crate) fn spin(omega: Vec3, dt: f64) -> Self {
        omega.normalized().map_or(Self::IDENTITY, |axis| Self::about(axis.v(), omega.norm() * dt))
    }

    /// This rotation, then `next`.
    pub(crate) fn then(self, next: Self) -> Self {
        let col = |j: usize| Vec3::new(self.0[0].get(j), self.0[1].get(j), self.0[2].get(j));
        let (c0, c1, c2) = (col(0), col(1), col(2));
        let rows = next.0.map(|r| Vec3::new(r.dot(c0), r.dot(c1), r.dot(c2)));
        Self(rows).orthonormal()
    }

    pub(crate) fn apply(self, v: Vec3) -> Vec3 {
        Vec3::new(self.0[0].dot(v), self.0[1].dot(v), self.0[2].dot(v))
    }

    /// The inverse rotation of `v`.
    pub(crate) fn unapply(self, v: Vec3) -> Vec3 {
        self.0[0] * v.x + self.0[1] * v.y + self.0[2] * v.z
    }

    pub(crate) fn turn(self, p: UnitVec3) -> UnitVec3 {
        self.apply(p.v()).normalized().unwrap_or(p)
    }

    pub(crate) fn unturn(self, p: UnitVec3) -> UnitVec3 {
        self.unapply(p.v()).normalized().unwrap_or(p)
    }

    /// Rows made orthonormal again (Gram–Schmidt), so turns compounded over a run stay
    /// rotations.
    fn orthonormal(self) -> Self {
        let [a, b, _] = self.0;
        let a = a.normalized().map_or(Vec3::new(1.0, 0.0, 0.0), UnitVec3::v);
        let b = (b - a * a.dot(b)).normalized().map_or(Vec3::new(0.0, 1.0, 0.0), UnitVec3::v);
        Self([a, b, a.cross(b)])
    }
}

trait Get {
    fn get(self, j: usize) -> f64;
}

impl Get for Vec3 {
    fn get(self, j: usize) -> f64 {
        match j {
            0 => self.x,
            1 => self.y,
            _ => self.z,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A rotation turns points as the sphere turns, compounds, and undoes.
    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-DRIFT-RUN-009"))]
    fn turns_as_the_sphere_turns() {
        let axis = UnitVec3::from_lat_lon(30.0, 40.0);
        let p = UnitVec3::from_lat_lon(-10.0, 100.0);
        let r = Rot::about(axis.v(), 0.7);
        let q = r.turn(p);
        let want = p.rotate_about(axis, 0.7);
        assert!(q.angle_to(want) < 1e-12);
        assert!(r.unturn(q).angle_to(p) < 1e-12);
        let twice = r.then(r);
        assert!(twice.turn(p).angle_to(p.rotate_about(axis, 1.4)) < 1e-12);
    }
}
