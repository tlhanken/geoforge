//! Entity and category types of the surface products (data only; algorithms live in
//! `geoforge-surface`).

use geoforge_core::geom::UnitVec3;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::shapes::Table;
use serde::{Deserialize, Serialize};

/// Categorical cell values stored as `u8` in fields.
pub trait Category: Copy + Sized + 'static {
    const ALL: &'static [Self];
    fn to_u8(self) -> u8;
    fn from_u8(v: u8) -> Option<Self>;
    fn name(self) -> &'static str;
    fn color(self) -> [u8; 3];
}

macro_rules! category {
    ($ty:ident { $($var:ident = $n:literal, $label:literal, [$r:literal, $g:literal, $b:literal]),+ $(,)? }) => {
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
        #[serde(rename_all = "snake_case")]
        #[repr(u8)]
        pub enum $ty { $($var = $n),+ }
        impl Category for $ty {
            const ALL: &'static [Self] = &[$($ty::$var),+];
            fn to_u8(self) -> u8 { self as u8 }
            fn from_u8(v: u8) -> Option<Self> { match v { $($n => Some($ty::$var),)+ _ => None } }
            fn name(self) -> &'static str { match self { $($ty::$var => $label),+ } }
            fn color(self) -> [u8; 3] { match self { $($ty::$var => [$r, $g, $b]),+ } }
        }
    };
}

category!(CrustType {
    Oceanic = 0, "Oceanic", [52, 101, 164],
    Continental = 1, "Continental", [196, 160, 0],
});

/// A tectonic plate. Its motion is a rigid rotation about `euler_pole`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Plate {
    pub name: String,
    pub euler_pole: UnitVec3,
    /// Rotation rate, degrees per million years (right-hand rule about the pole).
    pub rate_deg_per_myr: f64,
    /// Where the plate was seeded (its "home" point).
    pub seed_point: UnitVec3,
}

impl Plate {
    /// Surface velocity at `p`, km per million years (= mm/yr), as a tangent vector.
    #[must_use]
    pub fn velocity_km_per_myr(&self, p: UnitVec3, radius_km: f64) -> geoforge_core::geom::Vec3 {
        let omega = self.euler_pole.v() * self.rate_deg_per_myr.to_radians();
        omega.cross(p.v()) * radius_km
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryKind {
    Convergent,
    Divergent,
    Transform,
}

impl BoundaryKind {
    #[must_use]
    pub fn color(self) -> [u8; 3] {
        match self {
            BoundaryKind::Convergent => [220, 40, 40],
            BoundaryKind::Divergent => [40, 110, 230],
            BoundaryKind::Transform => [40, 200, 70],
        }
    }
}

/// A stretch of boundary between two plates with one kind of motion. Derived from the
/// plates partition and the plates' Euler poles; never stored as truth.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BoundarySegment {
    pub a: Key,
    pub b: Key,
    pub kind: BoundaryKind,
    /// Cells of both plates that touch the other plate along this stretch, ascending.
    pub cells: Vec<Cell>,
    /// Mean normal convergence (+) or divergence rate for convergent/divergent, mean
    /// relative speed for transform; cm/yr.
    pub rate_cm_yr: f64,
    pub length_km: f64,
    /// The same rate at each of `cells`, in order: normal convergence falls where the
    /// boundary turns along the motion. `rate_cm_yr` is their mean.
    #[serde(default)]
    pub cell_rates_cm_yr: Vec<f64>,
}

category!(GeologicProvince {
    CollisionOrogen = 0, "Collision Orogen", [139, 69, 19],
    PaleoOrogen = 1, "Paleo-Orogen", [188, 143, 143],
    AccretionaryWedge = 2, "Accretionary Wedge", [222, 184, 135],
    ContinentalFloodBasalt = 3, "Continental Flood Basalt", [128, 0, 128],
    OceanicPlateau = 4, "Oceanic Plateau", [148, 0, 211],
    HotspotTrack = 5, "Hotspot Track", [255, 0, 255],
    VolcanicArc = 6, "Volcanic Arc", [255, 69, 0],
    ForearcBasin = 7, "Forearc Basin", [176, 196, 222],
    BackarcBasin = 8, "Backarc Basin", [119, 136, 153],
    Craton = 9, "Shield (Craton)", [255, 140, 0],
    Platform = 10, "Platform", [255, 228, 196],
    IntracratonicBasin = 11, "Intracratonic Basin", [210, 180, 140],
    ContinentalRift = 12, "Continental Rift", [255, 215, 0],
    ExtendedCrust = 13, "Extended Crust (Passive Margin)", [240, 230, 140],
    MidOceanRidge = 14, "Mid-Ocean Ridge", [0, 255, 255],
    AbyssalPlain = 15, "Abyssal Plain", [65, 105, 225],
    OceanTrench = 16, "Ocean Trench", [0, 0, 139],
    OceanicFractureZone = 17, "Oceanic Fracture Zone", [72, 209, 204],
    OceanicHotspotTrack = 18, "Oceanic Hotspot Track", [138, 43, 226],
    ContinentalHotspotTrack = 19, "Continental Hotspot Track", [153, 50, 204],
    // Rigid-lid worlds (Mars, Mercury, the Moon, Venus).
    CrateredHighlands = 20, "Cratered Highlands", [176, 140, 110],
    VolcanicPlains = 21, "Volcanic Plains", [120, 110, 130],
    ImpactBasin = 22, "Impact Basin", [70, 70, 90],
    VolcanicRise = 23, "Volcanic Rise", [200, 100, 60],
    ShieldVolcano = 24, "Shield Volcano", [230, 60, 30],
    Corona = 25, "Corona", [240, 160, 40],
    Tessera = 26, "Tessera", [150, 130, 160],
    CrateredIce = 27, "Cratered Ice", [205, 220, 230],
    // Continental collisions (numbered after the rigid-lid kinds, which keep theirs).
    OrogenicPlateau = 28, "Orogenic Plateau", [205, 133, 63],
    ForelandBasin = 29, "Foreland Basin", [189, 183, 107],
    BasementUplift = 30, "Basement Uplift", [160, 82, 45],
    // Ice shells over an ocean (Europa, Ganymede).
    RidgedPlains = 31, "Ridged Plains", [190, 205, 215],
    ChaosTerrain = 32, "Chaos Terrain", [170, 120, 95],
    DilationalBand = 33, "Dilational Band", [150, 165, 190],
    RidgeLinea = 34, "Ridge Linea", [120, 80, 70],
    GroovedTerrain = 35, "Grooved Terrain", [225, 230, 235],
});

/// A stable, well-spread colour for partition key `k`.
#[must_use]
pub fn key_color(k: u32) -> [u8; 3] {
    let h = (f64::from(k) * 0.618_033_988_749_895).fract();
    let s = 0.55 + 0.35 * ((f64::from(k) * 0.381_966).fract());
    let v = 0.70 + 0.28 * ((f64::from(k) * 0.723_606).fract());
    hsv(h, s, v)
}

/// The colour of hue `h`, saturation `s` and value `v`, each from 0 to 1.
#[must_use]
pub fn hsv(h: f64, s: f64, v: f64) -> [u8; 3] {
    let i = (h * 6.0).floor();
    let f = h * 6.0 - i;
    let (p, q, t) = (v * (1.0 - s), v * (1.0 - f * s), v * (1.0 - (1.0 - f) * s));
    let (r, g, b) = match (i as i64).rem_euclid(6) {
        0 => (v, t, p),
        1 => (q, v, p),
        2 => (p, v, t),
        3 => (p, q, v),
        4 => (t, p, v),
        _ => (v, p, q),
    };
    [(r * 255.0).round() as u8, (g * 255.0).round() as u8, (b * 255.0).round() as u8]
}

/// A geologic province: one painted region of the provinces partition.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Province {
    pub kind: GeologicProvince,
    /// Relative contribution to elevation (positive up, negative down), 0..1 scale.
    pub elevation_intensity: f64,
    pub roughness: f64,
    pub width_km: f64,
    pub intensity: f64,
    pub convergence_rate_cm_yr: f64,
    /// Index of the boundary segment this province was built from, if any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boundary: Option<usize>,
    /// Age of the province's formation, Ma (for the timeline and elevation decay).
    #[serde(default)]
    pub age_ma: f64,
    /// A defining point: a hotspot's active end, a LIP's or shield's centre.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub anchor: Option<UnitVec3>,
}

category!(BlockKind {
    Craton = 0, "Craton", [150, 110, 90],
    Terrane = 1, "Terrane", [200, 170, 120],
    Lid = 2, "Lid", [140, 140, 150],
    Belt = 3, "Belt", [170, 110, 140],
});

/// An old block of crust: one region of the blocks partition. Continents are mosaics of
/// cratons and the terranes welded to them; a belt is the mountain belt where they were
/// welded, painted where the geology would otherwise draw its own; a rigid lid or ice shell
/// is one block. Blocks
/// ride their plates and never move on their own.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Block {
    pub kind: BlockKind,
    /// When the block formed or was welded on, Ma.
    pub age_ma: f64,
    /// Resistance to being squeezed into ranges, 0 (weak) to 1 (a craton).
    pub strength: f64,
}

/// One rock type: a row of the lithology partition's table. Earth's rocks are built in; a
/// world adds its own (fantasy or otherwise) as more rows (see the geology layer's catalog).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Rock {
    /// Stable identifier, `snake_case`.
    pub slug: String,
    pub name: String,
    #[serde(with = "hex_color")]
    pub color: [u8; 3],
    /// Resistance to erosion relative to unconsolidated sediment (1 = soft, ~0.1 = very hard).
    pub erodibility: f64,
    /// Free-form labels for later layers (resources, lore): `ore`, `magical`, …
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub tags: Vec<String>,
}

/// One biome: a row of the biome partition's table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BiomeClass {
    /// Stable identifier, `snake_case`.
    pub slug: String,
    pub name: String,
    #[serde(with = "hex_color")]
    pub color: [u8; 3],
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub tags: Vec<String>,
}

/// `[r, g, b]` as `"#rrggbb"`.
pub mod hex_color {
    use serde::{Deserialize, Deserializer, Serializer, de::Error};

    #[must_use]
    pub fn format(c: [u8; 3]) -> String {
        format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2])
    }

    /// # Errors
    /// If `s` is not `#rrggbb`.
    pub fn parse(s: &str) -> Result<[u8; 3], String> {
        let h = s.trim().trim_start_matches('#');
        let byte = |i: usize| h.get(i..i + 2).and_then(|x| u8::from_str_radix(x, 16).ok());
        match (h.len(), byte(0), byte(2), byte(4)) {
            (6, Some(r), Some(g), Some(b)) => Ok([r, g, b]),
            _ => Err(format!("'{s}' is not a #rrggbb colour")),
        }
    }

    /// # Errors
    /// Never; for serde.
    pub fn serialize<S: Serializer>(c: &[u8; 3], s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&format(*c))
    }

    /// # Errors
    /// If the string is not `#rrggbb`.
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<[u8; 3], D::Error> {
        parse(&String::deserialize(d)?).map_err(D::Error::custom)
    }
}

/// A giant ore deposit: a row of the deposits table. Smaller deposits are not stored; local
/// maps draw them from the prospectivity views.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GiantDeposit {
    /// What it yields: a deposit kind's slug (`copper`, `gold`, …).
    pub kind: String,
    /// How it formed (`porphyry`, `banded iron formation`, …).
    pub setting: String,
    pub lat_deg: f64,
    pub lon_deg: f64,
    /// Ore, million tonnes.
    pub ore_mt: f64,
    /// Depth to the top of the ore, m (0: at the surface).
    pub depth_m: f64,
    /// Age of the host rock, Ma.
    pub age_ma: f64,
}

/// A river node: a cell the network passes through.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RiverNode {
    pub cell: Cell,
    /// Mean discharge, m³/s.
    pub discharge_m3_s: f64,
}

/// A reach between two river nodes, flowing `from` → `to`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RiverReach {
    pub strahler_order: u8,
    pub discharge_m3_s: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Lake {
    pub surface_elevation_m: f64,
    /// No outflow to the sea (salt lake / closed basin).
    pub endorheic: bool,
}

/// How a people lives, most of all.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Living {
    #[default]
    Farming,
    /// Moving with their beasts.
    Herding,
    /// Hunting, fishing and gathering.
    Hunting,
}

impl Living {
    /// What its people are called.
    #[must_use]
    pub fn people(self) -> &'static str {
        match self {
            Living::Farming => "farmers",
            Living::Herding => "herders",
            Living::Hunting => "hunters",
        }
    }
}

/// When in the year something is at a place: animals, or herders with their beasts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Season {
    AllYear,
    /// The warm half of the year.
    Summer,
    /// The cold half.
    Winter,
}

impl Season {
    /// The other half of the year.
    #[must_use]
    pub fn other(self) -> Self {
        match self {
            Season::AllYear => Season::AllYear,
            Season::Summer => Season::Winter,
            Season::Winter => Season::Summer,
        }
    }

    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Season::AllYear => "all year",
            Season::Summer => "summer",
            Season::Winter => "winter",
        }
    }
}

/// A culture: people who speak alike and live much alike, on land of their own.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Culture {
    pub name: String,
    #[serde(with = "hex_color")]
    pub color: [u8; 3],
    /// The first culture of its homeland, whose language its own comes from.
    pub family: String,
    /// The culture its founders left, if any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mother: Option<geoforge_core::key::Key>,
    /// Where it began, and how many years ago.
    pub hearth: UnitVec3,
    pub years: f64,
    /// What its people can do, from 1 (tribal) to 6 (beyond).
    pub technology: f64,
    #[serde(default)]
    pub living: Living,
    /// The kind of people they are, by the id a universe's file gives it; `None` for humans.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kind: Option<String>,
    /// Its way of life, where one was given it: a name; `None` where its land tells.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub way: Option<String>,
    /// The peoples its own descend from, the most first; none where they are all of its family.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub descent: Vec<Descent>,
    /// How its names sound: a naming style of `geoforge-names`, its name or its text.
    #[serde(default)]
    pub namer: String,
}

/// Some of a culture's forebears: a people that set out from one homeland.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Descent {
    /// Its family, which may have no culture left.
    pub family: String,
    /// Where it set out from.
    pub hearth: UnitVec3,
    /// How much of the descent is from it, of 1.
    pub share: f64,
}

impl Culture {
    /// The peoples its own descend from, the most first.
    #[must_use]
    pub fn forebears(&self) -> Vec<Descent> {
        if self.descent.is_empty() { vec![Descent { family: self.family.clone(), hearth: self.hearth, share: 1.0 }] } else { self.descent.clone() }
    }
}

/// A city or a town.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Settlement {
    pub name: String,
    pub people: f64,
    pub lat_deg: f64,
    pub lon_deg: f64,
    /// Whose land it stands on.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub culture: Option<geoforge_core::key::Key>,
    /// Why there: a harbour, a mine, a crossroads.
    #[serde(default)]
    pub stands: Vec<String>,
    /// What the country about it makes more of than most, the most outstanding first.
    #[serde(default)]
    pub makes: Vec<String>,
    /// What it sells to other towns, first what serves most people.
    #[serde(default)]
    pub sells: Vec<String>,
    /// What its country lacks, and the towns it buys it from.
    #[serde(default)]
    pub buys: Vec<Purchase>,
    /// How many people's market it is, in and about it.
    #[serde(default)]
    pub serves: f64,
}

/// A good a town buys.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Purchase {
    pub good: String,
    /// The town that sells it.
    pub from: geoforge_core::key::Key,
}

/// A way between two towns that trade.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Road {
    pub from: geoforge_core::key::Key,
    pub to: geoforge_core::key::Key,
    /// How most of it goes: `road`, `river` or `sea`.
    pub by: String,
    /// How much passes, against the world's busiest way, from 0 to 1.
    pub trade: f32,
    /// What it carries most of, first what serves most people.
    #[serde(default)]
    pub carries: Vec<String>,
    /// The places it runs through: latitude and longitude, degrees.
    pub path: Vec<[f64; 2]>,
}

/// A state: land under one rule.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct State {
    pub name: String,
    #[serde(with = "hex_color")]
    pub color: [u8; 3],
    /// What kind of rule it is: `kingdom`, `empire`, `city-state`, …
    #[serde(default)]
    pub rule: String,
    /// The town it is ruled from.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub capital: Option<geoforge_core::key::Key>,
}

/// What people believe: the old ways of a family of cultures, or a faith that wins others over.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Faith {
    pub name: String,
    #[serde(with = "hex_color")]
    pub color: [u8; 3],
    /// Whether it has gone out from where it began to other peoples.
    #[serde(default)]
    pub spreads: bool,
    /// Where it began, and how many years ago.
    pub hearth: UnitVec3,
    pub years: f64,
}

/// The most that can be taken over a pass.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Hauled {
    Carts,
    PackBeasts,
    /// What people carry on their backs.
    OnFoot,
}

impl Hauled {
    pub const ALL: [Self; 3] = [Self::Carts, Self::PackBeasts, Self::OnFoot];

    /// As it is kept.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Carts => "carts",
            Self::PackBeasts => "pack_beasts",
            Self::OnFoot => "on_foot",
        }
    }

    /// In words.
    #[must_use]
    pub fn told(self) -> &'static str {
        match self {
            Self::Carts => "carts can cross",
            Self::PackBeasts => "pack beasts can cross, and no carts",
            Self::OnFoot => "only people on foot can cross",
        }
    }
}

/// A way over the mountains from one valley to another.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Pass {
    pub name: String,
    pub lat_deg: f64,
    pub lon_deg: f64,
    /// Its height, and how far it climbs from the higher of its valleys, m.
    pub height_m: f64,
    pub climb_m: f64,
    /// Where in each valley the way up begins: latitude and longitude.
    pub joins: [[f64; 2]; 2],
    pub hauled: Hauled,
    /// Months of the year in which snow closes it.
    pub snowed_up: u8,
}

impl Pass {
    /// What it is like, in words.
    #[must_use]
    pub fn told(&self) -> String {
        let snow = match self.snowed_up {
            0 => "open all year".into(),
            1 => "snow closes it for 1 month".into(),
            12 => "under snow all year".into(),
            m => format!("snow closes it for {m} months"),
        };
        format!("{}, {:.0} m high: {}; {snow}", self.name, self.height_m, self.hauled.told())
    }
}

/// A stronghold or a holy place.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Landmark {
    pub name: String,
    /// `fort` or `holy place`.
    pub kind: String,
    pub lat_deg: f64,
    pub lon_deg: f64,
    /// Why there: a pass, a crossing, a mountain, a spring, a town.
    #[serde(default)]
    pub stands: String,
    /// Whose fort it is.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub state: Option<geoforge_core::key::Key>,
    /// Whose holy place it is.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub faith: Option<geoforge_core::key::Key>,
    /// How many people look to a holy place.
    #[serde(default)]
    pub serves: f64,
}

/// What a named part of the land or the water is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FeatureKind {
    Ocean,
    Continent,
    Sea,
    Mountains,
    Island,
    River,
    Lake,
    Gulf,
    Desert,
    Plains,
    Forest,
}

impl FeatureKind {
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            FeatureKind::Ocean => "ocean",
            FeatureKind::Continent => "continent",
            FeatureKind::Sea => "sea",
            FeatureKind::Mountains => "mountains",
            FeatureKind::Island => "island",
            FeatureKind::River => "river",
            FeatureKind::Lake => "lake",
            FeatureKind::Gulf => "gulf",
            FeatureKind::Desert => "desert",
            FeatureKind::Plains => "plains",
            FeatureKind::Forest => "forest",
        }
    }
}

/// A sea, a land, mountains, a lake, a river or open country, as those who live by it call it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Feature {
    pub name: String,
    pub kind: FeatureKind,
    /// Who named it; none where nobody lives.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub culture: Option<geoforge_core::key::Key>,
    /// Its area, km²; a river's flow at its mouth, m³/s.
    pub size: f64,
    /// Where its name goes on a map.
    pub lat_deg: f64,
    pub lon_deg: f64,
    /// Its cells in runs: where each starts, and how many follow on. A river has none.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cells: Vec<[u32; 2]>,
    /// A river's cells from its mouth to its spring.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub course: Vec<Cell>,
}

impl Feature {
    /// Its name with what it is: `Pudas Sea`, `Lake Orm`. A continent goes by its name alone.
    #[must_use]
    pub fn titled(&self) -> String {
        let name = &self.name;
        match self.kind {
            FeatureKind::Ocean => format!("{name} Ocean"),
            FeatureKind::Continent => name.clone(),
            FeatureKind::Sea => format!("{name} Sea"),
            FeatureKind::Mountains => format!("{name} Mountains"),
            FeatureKind::Island => format!("{name} Island"),
            FeatureKind::River => format!("River {name}"),
            FeatureKind::Lake => format!("Lake {name}"),
            FeatureKind::Gulf => format!("Gulf of {name}"),
            FeatureKind::Desert => format!("{name} Desert"),
            FeatureKind::Plains => format!("{name} Plains"),
            FeatureKind::Forest => format!("{name} Forest"),
        }
    }

    /// As it is spoken of within a line: `the Pudas Sea`, `Lake Orm`.
    #[must_use]
    pub fn spoken(&self) -> String {
        let the = !matches!(self.kind, FeatureKind::Continent | FeatureKind::Island | FeatureKind::Lake);
        format!("{}{}", if the { "the " } else { "" }, self.titled())
    }

    /// Whether cell `c` is part of it.
    #[must_use]
    pub fn covers(&self, c: Cell) -> bool {
        let run = self.cells.partition_point(|r| r[0] <= c).checked_sub(1).map(|i| self.cells[i]);
        run.is_some_and(|[from, len]| c - from < len) || self.course.contains(&c)
    }
}

/// The waters of `named` that a place in cell `c` stands by: the river through it, the lake it is on or
/// beside, and the sea most of its shore is on, a gulf before the ocean it opens to.
#[must_use]
pub fn waters_by<'a>(named: &'a Table<Feature>, grid: &dyn Grid, c: Cell) -> Vec<&'a Feature> {
    let mut about = vec![c];
    about.extend(grid.neighbors(c).iter());
    let shore = |f: &Feature| about.iter().filter(|&&n| f.covers(n)).count();
    let most = |kinds: &[FeatureKind]| named.rows.values().filter(|f| kinds.contains(&f.kind)).map(|f| (shore(f), f)).filter(|s| s.0 > 0).max_by_key(|s| (s.0, s.1.kind)).map(|s| s.1);
    let river = named.rows.values().filter(|f| f.kind == FeatureKind::River && f.course.contains(&c)).max_by(|a, b| a.size.total_cmp(&b.size));
    [river, most(&[FeatureKind::Lake]), most(&[FeatureKind::Ocean, FeatureKind::Sea, FeatureKind::Gulf])].into_iter().flatten().collect()
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Watershed {
    /// Where the basin drains: an ocean cell, or the lowest cell of a closed basin.
    pub outlet: Cell,
    pub reaches_sea: bool,
}
