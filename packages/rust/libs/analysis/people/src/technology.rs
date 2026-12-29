//! What people can do: a dial from tribal to beyond, and what each step of it means.

use serde::{Deserialize, Serialize};

/// The least and most of the dial.
pub const LEAST: f64 = 1.0;
pub const MOST: f64 = 6.0;

/// The names of its whole steps, from [`LEAST`].
pub const STEPS: [&str; 6] = ["tribal", "ancient", "medieval", "industrial", "modern", "beyond"];

/// The name of the step nearest `level`.
#[must_use]
pub fn name(level: f64) -> &'static str {
    STEPS[(level.clamp(LEAST, MOST) - LEAST).round() as usize]
}

/// What people know how to do. Numbers of people are for a square kilometre of land, fields,
/// woods and all.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Means {
    /// The people the best land feeds from its fields, with a full growing season.
    pub fields: f64,
    /// The people the best grass feeds from herds.
    pub herds: f64,
    /// The people the richest wild land feeds.
    pub wild: f64,
    /// How far poor soil holds fields back: the power fertility counts by, 0 for not at all.
    pub soil: f64,
    /// The share of black grassland soil that can be broken; its sod stops a wooden plough.
    pub sod: f64,
    /// The share of a great river's water that can be led onto dry plains.
    pub irrigation: f64,
    /// The share of people that fevers and rot keep away from hot land that is never dry.
    pub fever: f64,
    /// The people any ground at all can keep, fed from elsewhere or from no land.
    pub anywhere: f64,
}

/// Each step's means. The third is fitted to the settled lands of 1500; the others' fields to
/// the Old World's numbers in 1 CE, 1900 and 2000 against 1300's (0.53, 3.7 and 13 times);
/// the first and last are guesses.
pub const MEANS: [Means; 6] = [
    Means { fields: 3.0, herds: 0.15, wild: 0.15, soil: 0.5, sod: 0.1, irrigation: 0.0, fever: 0.9, anywhere: 0.0 },
    Means { fields: 16.0, herds: 1.5, wild: 0.15, soil: 0.5, sod: 0.2, irrigation: 1.0, fever: 0.9, anywhere: 0.0 },
    Means { fields: 30.0, herds: 2.0, wild: 0.15, soil: 0.5, sod: 0.35, irrigation: 1.0, fever: 0.9, anywhere: 0.0 },
    Means { fields: 94.0, herds: 4.0, wild: 0.15, soil: 0.35, sod: 1.0, irrigation: 1.0, fever: 0.8, anywhere: 0.0 },
    Means { fields: 270.0, herds: 8.0, wild: 0.15, soil: 0.2, sod: 1.0, irrigation: 1.0, fever: 0.3, anywhere: 0.0 },
    Means { fields: 1000.0, herds: 8.0, wild: 0.15, soil: 0.0, sod: 1.0, irrigation: 1.0, fever: 0.0, anywhere: 20.0 },
];

/// What people at `level` can do, between the steps on either side: numbers of people by
/// equal factors, shares by equal parts.
#[must_use]
pub fn means(steps: &[Means; 6], level: f64) -> Means {
    let x = level.clamp(LEAST, MOST) - LEAST;
    let i = (x.floor() as usize).min(steps.len() - 2);
    let (a, b, f) = (&steps[i], &steps[i + 1], x - i as f64);
    let part = |of: fn(&Means) -> f64| of(a) + f * (of(b) - of(a));
    let factor = |of: fn(&Means) -> f64| if of(a) > 0.0 && of(b) > 0.0 { of(a) * (of(b) / of(a)).powf(f) } else { part(of) };
    Means {
        fields: factor(|m| m.fields),
        herds: factor(|m| m.herds),
        wild: factor(|m| m.wild),
        soil: part(|m| m.soil),
        sod: part(|m| m.sod),
        irrigation: part(|m| m.irrigation),
        fever: part(|m| m.fever),
        anywhere: part(|m| m.anywhere),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg_attr(any(), bloomery("ANALYSIS-PEOPLE-TECHNOLOGY-001"))]
    fn the_dial_runs_smoothly_through_its_steps() {
        for (i, step) in MEANS.iter().enumerate() {
            assert_eq!(means(&MEANS, 1.0 + i as f64), *step);
        }
        let at = |level: f64| means(&MEANS, level).fields;
        assert!((10..=60).all(|k| at(f64::from(k + 1) / 10.0) >= at(f64::from(k) / 10.0)), "never fewer with more");
        assert!((at(3.5) - (30.0f64 * 94.0).sqrt()).abs() < 1e-9);
        assert_eq!((at(-4.0), at(99.0)), (at(1.0), at(6.0)));
        assert_eq!((name(1.0), name(3.2), name(5.8)), ("tribal", "medieval", "beyond"));
    }
}
