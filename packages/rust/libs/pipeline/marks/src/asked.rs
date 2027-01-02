//! What may be said of a region or a place, and within what ends.

use geoforge_core::product::ProductId;
use geoforge_deposits::Deposit;
use serde::Serialize;
use serde_json::Value;

/// What is said of a region or a place: its fields by name.
pub type Said = serde_json::Map<String, Value>;

/// How a field is asked for.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "ask", rename_all = "snake_case")]
pub enum Ask {
    Text,
    Number {
        low: f64,
        high: f64,
        unit: &'static str,
    },
    Flag,
    /// One of these: each as it is kept, and as it is shown.
    Choice {
        of: Vec<(&'static str, &'static str)>,
    },
}

/// A field, by its name and as it is shown.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Asked {
    pub name: &'static str,
    pub label: &'static str,
    #[serde(flatten)]
    pub ask: Ask,
}

/// The longest text taken, letters.
const LONGEST: usize = 60;
const RULES: [(&str, &str); 8] = [
    ("kingdom", "Kingdom"),
    ("empire", "Empire"),
    ("republic", "Republic"),
    ("duchy", "Duchy"),
    ("lordship", "Lordship"),
    ("city-state", "City-state"),
    ("khanate", "Khanate"),
    ("chiefdom", "Chiefdom"),
];

const NAMED: [(&str, &str); 11] = [
    ("ocean", "Ocean"),
    ("sea", "Sea"),
    ("continent", "Continent"),
    ("island", "Island"),
    ("mountains", "Mountains"),
    ("lake", "Lake"),
    ("river", "River"),
    ("gulf", "Gulf"),
    ("desert", "Desert"),
    ("plains", "Plains"),
    ("forest", "Forest"),
];

/// What may be said of the regions or places of `map`; nothing, if they have no tool here.
#[must_use]
pub fn asked(map: ProductId) -> Vec<Asked> {
    let field = |name, label, ask| Asked { name, label, ask };
    let number = |name, label, (low, high), unit| field(name, label, Ask::Number { low, high, unit });
    let choice = |name, label, of: &[(&'static str, &'static str)]| field(name, label, Ask::Choice { of: of.to_vec() });
    let name = field("name", "Name", Ask::Text);
    match map {
        ProductId::States => vec![name, choice("rule", "Rule", &RULES)],
        ProductId::Faiths => vec![name, number("years", "Years old", (1.0, 1e6), ""), field("spreads", "Spreads to other peoples", Ask::Flag)],
        ProductId::Lakes => vec![number("surface_elevation_m", "Surface", (-12_000.0, 12_000.0), "m"), field("endorheic", "Has no way to the sea", Ask::Flag)],
        ProductId::Watersheds => vec![field("reaches_sea", "Reaches the sea", Ask::Flag)],
        ProductId::Blocks => vec![
            choice("kind", "Kind", &[("craton", "Craton"), ("terrane", "Terrane"), ("belt", "Belt")]),
            number("age_ma", "Age", (0.0, 4500.0), "Myr"),
            number("strength", "Strength", (0.0, 1.0), ""),
        ],
        ProductId::Landmarks => vec![name, choice("kind", "Kind", &[("fort", "Fort"), ("holy place", "Holy place")]), field("stands", "Stands by", Ask::Text)],
        ProductId::Passes => vec![
            name,
            choice("hauled", "Who can cross", &[("carts", "Carts"), ("pack_beasts", "Pack beasts, and no carts"), ("on_foot", "Only people on foot")]),
            number("height_m", "Height", (0.0, 12_000.0), "m"),
            number("snowed_up", "Closed by snow", (0.0, 12.0), "months"),
        ],
        ProductId::Features => vec![name, choice("kind", "Kind", &NAMED)],
        ProductId::Deposits => vec![
            choice("kind", "Yields", &Deposit::ALL.map(|d| (d.slug(), d.name()))),
            number("ore_mt", "Ore", (1.0, 1e6), "Mt"),
            number("depth_m", "Depth", (0.0, 10_000.0), "m"),
            number("age_ma", "Age", (0.0, 4500.0), "Myr"),
        ],
        _ => Vec::new(),
    }
}

/// Whether all that is `said` may be said of the regions or places of `map`.
///
/// # Errors
/// What may not, in words.
pub fn check(map: ProductId, said: &Said) -> Result<(), String> {
    let asked = asked(map);
    for (name, value) in said {
        let Some(field) = asked.iter().find(|a| a.name == name) else { return Err(format!("{map} has no {name} to say")) };
        let sound = match (&field.ask, value) {
            (Ask::Text, Value::String(t)) => !t.trim().is_empty() && t.chars().count() <= LONGEST && !t.chars().any(char::is_control),
            (Ask::Number { low, high, .. }, v) => v.as_f64().is_some_and(|v| (*low..=*high).contains(&v)),
            (Ask::Flag, v) => v.is_boolean(),
            (Ask::Choice { of }, Value::String(t)) => of.iter().any(|o| o.0 == t),
            _ => false,
        };
        if !sound {
            return Err(match &field.ask {
                Ask::Text => format!("{} has from 1 to {LONGEST} letters", field.label),
                Ask::Number { low, high, unit } => format!("{} lies between {low} and {high} {unit}", field.label),
                Ask::Flag => format!("{} is so or not", field.label),
                Ask::Choice { of } => format!("{} is one of {}", field.label, of.iter().map(|o| o.0).collect::<Vec<_>>().join(", ")),
            });
        }
    }
    Ok(())
}
