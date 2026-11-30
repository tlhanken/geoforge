//! Geoforge's bodies: what a world is made of, how it spins, belts' small bodies, the real
//! Solar System, and the [`BodyContext`](geoforge_core::BodyContext) handoff to the surface.

pub mod asteroids;
pub mod context;
pub mod sol;
pub mod spin;
pub mod worlds;

pub use context::{any_body, belt_member, body_context, find_body};
pub use worlds::{Setting, describe, interior_for, regulate_co2};
