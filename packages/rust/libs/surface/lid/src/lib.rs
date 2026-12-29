//! Generators for rigid-lid worlds: stagnant (Mars, Mercury, the Moon), episodic (Venus)
//! and geologically dead bodies. They fill the tectonics, geology and elevation layers with
//! the same products as the plate-tectonic generators, so later layers work unchanged.
//!
//! | Module | Layer |
//! |---|---|
//! | [`tectonics`] | one plate, highland–lowland crust, surface age |
//! | [`geology`] | basins, volcanic rises and shields, rifts, coronae, tesserae; lithology |
//! | [`elevation`] | the step, the landforms, craters, roughness |
//! | [`landforms`] | shapes and the crater population shared by the above |

pub mod shell;

pub use shell::{IceShellElevation, IceShellGeology, IceShellTectonics};

pub mod elevation;
pub mod geology;
pub mod landforms;
pub mod tectonics;

pub use elevation::{LidElevation, LidElevationParams};
pub use geology::{LidGeology, LidGeologyParams};
pub use tectonics::{LidTectonics, LidTectonicsParams};

/// The value below which a share `q` of the total area lies.
pub(crate) fn area_quantile(values: &[f64], area: &[f64], q: f64) -> f64 {
    let mut idx: Vec<usize> = (0..values.len()).collect();
    idx.sort_by(|a, b| values[*a].total_cmp(&values[*b]));
    let target = q.clamp(0.0, 1.0) * area.iter().sum::<f64>();
    let mut acc = 0.0;
    for i in idx {
        acc += area[i];
        if acc >= target {
            return values[i];
        }
    }
    f64::INFINITY
}
