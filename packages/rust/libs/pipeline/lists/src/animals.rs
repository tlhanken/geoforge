//! A world's animals in words: which there are, what each is like, and who lives at a place.

use crate::num;
use geoforge_core::grid::Cell;
use geoforge_creatures::{Living, Presence, Season};
use geoforge_products::Products;
use geoforge_products::creatures::{Creature, Kind, RoamsHow};
use serde::Serialize;

/// An animal on the list.
#[derive(Debug, Serialize)]
pub struct Animal {
    pub id: String,
    pub name: String,
    pub plural: String,
    pub group: String,
}

/// An animal at a place.
#[derive(Debug, Serialize)]
pub struct Resident {
    #[serde(flatten)]
    pub animal: Animal,
    /// "common", "rare, in winter", "driven out".
    pub told: String,
}

/// What one animal is like.
#[derive(Debug, Serialize)]
pub struct About {
    #[serde(flatten)]
    pub animal: Animal,
    pub facts: Vec<[String; 2]>,
}

fn animal(k: &Kind) -> Animal {
    Animal { id: k.id.clone(), name: k.name.clone(), plural: k.plural.clone(), group: k.group.clone() }
}

fn told(p: Presence) -> String {
    match p {
        Presence::DrivenOut => "driven out".into(),
        Presence::Lives(a, Season::AllYear) => a.name().into(),
        Presence::Lives(a, Season::Summer) => format!("{}, in summer", a.name()),
        Presence::Lives(a, Season::Winter) => format!("{}, in winter", a.name()),
    }
}

/// A number with two figures that count, in thousands and millions.
fn round(x: f64) -> String {
    match x {
        x if x >= 1e6 => format!("{} million", num(x / 1e6)),
        x if x < 10.0 => format!("{}", (x * 100.0).round() / 100.0),
        x => num(x),
    }
}

fn facts(c: &Creature, km2: f64) -> Vec<[String; 2]> {
    let k = &c.kind;
    let weight = if k.weight_kg < 1.0 { format!("{} g", round(k.weight_kg * 1000.0)) } else { format!("{} kg", round(k.weight_kg)) };
    let km = round(k.roams.km);
    let travels = match (k.roams.how, k.roams.journey_km) {
        (RoamsHow::Stays, _) => format!("stays within {km} km"),
        (RoamsHow::Territory, _) => format!("holds a territory {km} km wide"),
        (RoamsHow::Wanders, _) => format!("wanders over {km} km"),
        (RoamsHow::Migrates, far) => format!("migrates {} km", round(far.unwrap_or(k.roams.km))),
    };
    let mut out = vec![["Weight".into(), weight], ["Travels".into(), travels], ["Range".into(), format!("{} km²", round(km2))]];
    out.push(["Driven out".into(), format!("where over {} people live on a km²", round(k.people_per_km2))]);
    out
}

/// The world's animals, by name.
#[must_use]
pub fn listed(products: &Products) -> Vec<Animal> {
    let mut out: Vec<Animal> = products.creatures().into_iter().flat_map(|t| t.rows.values()).map(|c| animal(&c.kind)).collect();
    out.sort_by(|a, b| a.name.cmp(&b.name));
    out
}

/// What the animal called `id` is like, if the world has it.
#[must_use]
pub fn about(products: &Products, living: &Living, id: &str) -> Option<About> {
    let c = products.creatures()?.rows.values().find(|c| c.kind.id == id)?;
    Some(About { animal: animal(&c.kind), facts: facts(c, living.km2(c)) })
}

/// Who lives at `cell`, those most common first; none on a world without animals.
#[must_use]
pub fn residents(products: &Products, living: &Living, cell: Cell) -> Vec<Resident> {
    let all = products.creatures().into_iter().flat_map(|t| t.rows.values());
    living.at(all, cell).into_iter().map(|(c, p)| Resident { animal: animal(&c.kind), told: told(p) }).collect()
}
