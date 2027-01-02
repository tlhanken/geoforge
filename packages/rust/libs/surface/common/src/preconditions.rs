//! What a body must have for a generator to apply. Each generator's `applies` combines these,
//! so the rules that pick between implementations of a layer live in one place.

use geoforge_body::BodyContext;
use geoforge_body::TectonicRegime;
use geoforge_core::product::Precondition;

type Check = Result<(), Precondition>;

fn require(ok: bool, why: &str) -> Check {
    if ok { Ok(()) } else { Err(Precondition(why.into())) }
}

/// Rock crust broken into moving plates.
pub fn plate_tectonics(body: &BodyContext) -> Check {
    require(body.interior.has_lithosphere(), "needs a rocky crust")?;
    require(body.interior.regime == TectonicRegime::Plates, "needs plate tectonics")
}

/// A rocky crust, whatever moves it.
pub fn rocky_surface(body: &BodyContext) -> Check {
    require(body.interior.has_lithosphere(), "needs a rocky crust")
}

/// Rock crust under one rigid lid: stagnant, episodic, or geologically dead.
pub fn rigid_lid(body: &BodyContext) -> Check {
    require(body.interior.has_lithosphere(), "needs a rocky crust")?;
    require(matches!(body.interior.regime, TectonicRegime::StagnantLid | TectonicRegime::Episodic | TectonicRegime::Inactive), "needs a rigid lid (stagnant, episodic or inactive)")
}

/// A floating shell of ice over an ocean (Europa, Ganymede, Titan).
pub fn ice_shell(body: &BodyContext) -> Check {
    require(body.interior.has_solid_surface() && body.interior.surface_shell().is_some_and(|s| s.kind == geoforge_body::ShellKind::IceShell), "needs an ice shell")?;
    require(body.interior.regime == TectonicRegime::IceShell, "needs an ice shell over an ocean")
}

/// Any solid ground, rock or ice.
pub fn solid_surface(body: &BodyContext) -> Check {
    require(body.interior.has_solid_surface(), "needs a solid surface")
}

/// Ground under air.
pub fn surface_air(body: &BodyContext) -> Check {
    require(body.interior.has_solid_surface(), "needs a solid surface")?;
    require(body.interior.has_atmosphere(), "needs an atmosphere")
}

/// No solid surface, only a deep atmosphere: a gas or ice giant.
pub fn deep_atmosphere(body: &BodyContext) -> Check {
    require(!body.interior.has_solid_surface(), "has a solid surface")?;
    require(body.interior.has_atmosphere(), "needs an atmosphere")
}

/// Liquid water on the surface, so it rains, flows and pools.
pub fn surface_water(body: &BodyContext) -> Check {
    surface_air(body)?;
    require(body.interior.has_surface_liquid_water(), "needs liquid water on the surface")
}

/// The least oxygen people and animals breathe: the highest towns' (5100 m), bar.
const LEAST_OXYGEN_BAR: f64 = 0.11;

/// Water on the surface, and air to breathe over it.
pub fn breathable(body: &BodyContext) -> Check {
    surface_water(body)?;
    require(body.interior.partial_pressure_bar(geoforge_body::Species::Oxygen) >= LEAST_OXYGEN_BAR, "needs air to breathe")
}

/// Liquid methane on the surface instead of water (Titan): methane in the air, and the
/// equilibrium temperature (Bond albedo 0.3) between 65 and 115 K, so that with a modest
/// greenhouse the ground lies between methane's triple point (90.7 K) and its boiling point.
pub fn surface_methane(body: &BodyContext) -> Check {
    surface_air(body)?;
    require(!body.interior.has_surface_liquid_water(), "has liquid water")?;
    require(body.interior.partial_pressure_bar(geoforge_body::Species::Methane) >= 1e-3, "needs methane in the air")?;
    let t = geoforge_body::derived::equilibrium_temperature_k(body.irradiance.flux_w_m2, 0.3);
    require((65.0..115.0).contains(&t), "needs ground cold enough for liquid methane")
}

#[cfg(test)]
mod tests {
    use super::*;
    use geoforge_body::Archetype;
    use geoforge_core::key::Key;

    #[test]
    #[cfg_attr(any(), bloomery("SURFACE-COMMON-PRECONDITIONS-001"))]
    fn regimes_pick_one_tectonic_model() {
        for a in Archetype::ALL {
            let b = a.context(Key(1), a.slug());
            let both = plate_tectonics(&b).is_ok() && rigid_lid(&b).is_ok();
            assert!(!both, "{a}: plate and lid models must exclude each other");
        }
        let ok = |a: Archetype, f: fn(&BodyContext) -> Check| f(&a.context(Key(1), "x")).is_ok();
        assert!(ok(Archetype::Earth, plate_tectonics));
        assert!(ok(Archetype::Mars, rigid_lid) && ok(Archetype::Venus, rigid_lid) && ok(Archetype::Moon, rigid_lid));
        assert!(!ok(Archetype::Europa, rigid_lid) && !ok(Archetype::GasGiant, rigid_lid));
        assert!(ok(Archetype::Europa, ice_shell) && ok(Archetype::Titan, ice_shell) && !ok(Archetype::Mars, ice_shell) && !ok(Archetype::Earth, ice_shell));
        for a in Archetype::ALL {
            let b = a.context(Key(1), a.slug());
            assert!(u8::from(plate_tectonics(&b).is_ok()) + u8::from(rigid_lid(&b).is_ok()) + u8::from(ice_shell(&b).is_ok()) <= 1, "{a}: one tectonic model at most");
        }
        assert!(ok(Archetype::Earth, surface_water) && !ok(Archetype::Mars, surface_water));
        assert!(ok(Archetype::Titan, surface_air) && !ok(Archetype::Moon, surface_air));
        assert!(ok(Archetype::Titan, surface_methane) && !ok(Archetype::Earth, surface_methane) && !ok(Archetype::Mars, surface_methane) && !ok(Archetype::Venus, surface_methane));
    }
}
