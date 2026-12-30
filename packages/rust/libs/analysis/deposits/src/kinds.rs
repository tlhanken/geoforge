//! The kinds of deposit and the settings each forms in.

use geoforge_analysis::ground::Ground;
use geoforge_analysis::resources::peaty;
use geoforge_products::surface::GeologicProvince as P;

/// A kind of deposit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Deposit {
    Iron,
    Copper,
    Tin,
    LeadZincSilver,
    Gold,
    Coal,
    Salt,
    Peat,
    Gemstones,
    Diamonds,
    Toolstone,
    Sulfur,
    Saltpeter,
    Petroleum,
    Uranium,
    Aluminium,
    NickelChromiumPlatinum,
    RareEarths,
    Lithium,
    Phosphate,
    Potash,
}

/// What there is to know of a kind.
struct Info {
    slug: &'static str,
    name: &'static str,
    /// Typical ore of a giant deposit, million tonnes.
    giant_ore_mt: f64,
    /// The step of technology that first works it.
    known_from: f64,
    settings: &'static [Setting],
}

impl Deposit {
    pub const ALL: [Self; 21] = [
        Self::Iron,
        Self::Copper,
        Self::Tin,
        Self::LeadZincSilver,
        Self::Gold,
        Self::Coal,
        Self::Salt,
        Self::Peat,
        Self::Gemstones,
        Self::Diamonds,
        Self::Toolstone,
        Self::Sulfur,
        Self::Saltpeter,
        Self::Petroleum,
        Self::Uranium,
        Self::Aluminium,
        Self::NickelChromiumPlatinum,
        Self::RareEarths,
        Self::Lithium,
        Self::Phosphate,
        Self::Potash,
    ];

    fn info(self) -> Info {
        let (slug, name, giant_ore_mt, known_from, settings) = match self {
            Self::Iron => ("iron", "Iron", 2000.0, 2.0, IRON),
            Self::Copper => ("copper", "Copper", 1500.0, 2.0, COPPER),
            Self::Tin => ("tin", "Tin", 50.0, 2.0, TIN),
            Self::LeadZincSilver => ("lead_zinc_silver", "Lead, zinc and silver", 150.0, 2.0, LEAD_ZINC_SILVER),
            Self::Gold => ("gold", "Gold", 80.0, 1.0, GOLD),
            Self::Coal => ("coal", "Coal", 10_000.0, 3.0, COAL),
            Self::Salt => ("salt", "Salt", 20_000.0, 1.0, SALT),
            Self::Peat => ("peat", "Peat", 500.0, 3.0, PEAT),
            Self::Gemstones => ("gemstones", "Gemstones", 20.0, 1.0, GEMSTONES),
            Self::Diamonds => ("diamonds", "Diamonds", 100.0, 3.0, DIAMONDS),
            Self::Toolstone => ("toolstone", "Flint, chert and obsidian", 100.0, 1.0, TOOLSTONE),
            Self::Sulfur => ("sulfur", "Sulfur", 100.0, 3.0, SULFUR),
            Self::Saltpeter => ("saltpeter", "Saltpeter", 200.0, 3.0, SALTPETER),
            Self::Petroleum => ("petroleum", "Oil and gas", 1000.0, 4.0, PETROLEUM),
            Self::Uranium => ("uranium", "Uranium", 50.0, 5.0, URANIUM),
            Self::Aluminium => ("aluminium", "Aluminium", 1000.0, 5.0, ALUMINIUM),
            Self::NickelChromiumPlatinum => ("nickel_chromium_platinum", "Nickel, chromium and platinum", 300.0, 4.0, NICKEL_CHROMIUM_PLATINUM),
            Self::RareEarths => ("rare_earths", "Rare earths", 100.0, 5.0, RARE_EARTHS),
            Self::Lithium => ("lithium", "Lithium", 200.0, 5.0, LITHIUM),
            Self::Phosphate => ("phosphate", "Phosphate", 2000.0, 4.0, PHOSPHATE),
            Self::Potash => ("potash", "Potash", 2000.0, 4.0, POTASH),
        };
        Info { slug, name, giant_ore_mt, known_from, settings }
    }

    #[must_use]
    pub fn slug(self) -> &'static str {
        self.info().slug
    }

    #[must_use]
    pub fn name(self) -> &'static str {
        self.info().name
    }

    #[must_use]
    pub fn from_slug(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|d| d.slug() == s)
    }

    /// The settings it forms in.
    #[must_use]
    pub fn settings(self) -> &'static [Setting] {
        self.info().settings
    }

    /// Typical ore of a giant deposit, million tonnes (the median; sizes spread log-normally
    /// about it, a factor e either way).
    #[must_use]
    pub fn giant_ore_mt(self) -> f64 {
        self.info().giant_ore_mt
    }

    /// The step of technology that first works it (1 tribal, 2 ancient, 3 medieval, 4
    /// industrial, 5 modern); people below it may walk over it unknowing.
    #[must_use]
    pub fn known_from(self) -> f64 {
        self.info().known_from
    }

    /// Whether it washes out of its hills into the rivers below: heavy or hard, and lasting.
    #[must_use]
    pub fn washes_out(self) -> bool {
        matches!(self, Self::Tin | Self::Gold | Self::Diamonds)
    }
}

/// One way a deposit forms: expected deposits per 10,000 km² where it applies, times how
/// much it applies at a cell (0 none, 1 fully, more where conditions enrich it).
pub struct Setting {
    pub name: &'static str,
    pub rate: f64,
    pub(crate) applies: fn(&Ground, usize) -> f64,
}

fn on(b: bool) -> f64 {
    if b { 1.0 } else { 0.0 }
}

fn age(g: &Ground, c: usize) -> f64 {
    f64::from(g.rock_age[c])
}

fn land(g: &Ground, c: usize) -> bool {
    !g.sea[c]
}

/// Volcanoes at work now: arcs over a sinking plate, and young lava on rifts and hotspots.
fn erupting(g: &Ground, c: usize) -> bool {
    let arc = g.province_is(c, &[P::VolcanicArc]) && g.rock[c] == "arc_volcanic";
    let young = g.rock[c] == "flood_basalt" && age(g, c) < 10.0 && g.province_is(c, &[P::ContinentalRift, P::HotspotTrack, P::OceanicHotspotTrack, P::ContinentalHotspotTrack]);
    land(g, c) && (arc || young)
}

/// Ground whose block has stood unworked for `ma` or more, with its old rocks at the surface.
fn old_ground(g: &Ground, c: usize, ma: f32) -> bool {
    land(g, c) && g.basement_age[c] >= ma && matches!(g.rock[c], "cratonic_basement" | "greenstone" | "granitoid" | "metamorphic")
}

/// The age of the oldest blocks, Archean but for their edges, Ma.
const ANCIENT: f32 = 2400.0;

const OROGENS: &[P] = &[P::CollisionOrogen, P::PaleoOrogen, P::OrogenicPlateau, P::BasementUplift];
const BASINS: &[P] = &[P::Platform, P::IntracratonicBasin, P::ForelandBasin];

/// Ground whose block was last worked between `from` and `to` Ma ago, whatever covers it.
fn block(g: &Ground, c: usize, from: f32, to: f32) -> bool {
    land(g, c) && (from..to).contains(&g.basement_age[c])
}

/// Sediment laid down in swamps and river plains since plants came to land.
fn since_plants(g: &Ground, c: usize) -> bool {
    land(g, c) && (2.0..360.0).contains(&age(g, c))
}

/// Supergene enrichment: weathering concentrates copper where water percolates seasonally and
/// winters stay above 6 °C (snow stops it): arid and seasonally dry climates.
fn supergene(g: &Ground, c: usize) -> f64 {
    let dry_season = matches!(g.group(c), 'B') || matches!(g.code(c), "Aw" | "Csa" | "Csb" | "Cwa" | "Cwb");
    if dry_season && g.coldest(c) > 6.0 { 2.0 } else { 1.0 }
}

const IRON: &[Setting] = &[
    Setting { name: "banded iron formation", rate: 0.4, applies: |g, c| on(old_ground(g, c, 2000.0) && matches!(g.rock[c], "greenstone" | "cratonic_basement")) },
    Setting { name: "skarn", rate: 0.3, applies: |g, c| on(land(g, c) && g.rock[c] == "granitoid" && g.touches_rock(c, "carbonate")) },
    Setting { name: "laterite", rate: 0.4, applies: |g, c| on(land(g, c) && matches!(g.rock[c], "flood_basalt" | "ophiolite") && matches!(g.code(c), "Aw" | "Am")) },
    Setting {
        name: "oolitic ironstone",
        rate: 0.1,
        applies: |g, c| on(land(g, c) && matches!(g.rock[c], "carbonate" | "clastic_sedimentary") && g.province_is(c, BASINS) && (50.0..500.0).contains(&age(g, c))),
    },
    Setting {
        name: "bog iron",
        rate: 0.3,
        applies: |g, c| on(land(g, c) && (g.biome[c] == "wetland" || (g.elevation[c] < 300.0 && g.slope[c] < 1.0 && matches!(g.code(c), "Dfb" | "Dfc" | "Cfb" | "Cfc" | "Af")))),
    },
    Setting { name: "meteoric iron", rate: 0.002, applies: |g, c| on(matches!(g.code(c), "BWh" | "BWk" | "ET")) },
];

const COPPER: &[Setting] = &[
    Setting { name: "porphyry", rate: 0.6, applies: |g, c| on(land(g, c) && (g.province_is(c, &[P::VolcanicArc]) || g.rock[c] == "arc_volcanic") && age(g, c) < 200.0) * supergene(g, c) },
    Setting { name: "volcanogenic massive sulfide", rate: 0.25, applies: |g, c| on(land(g, c) && matches!(g.rock[c], "ophiolite" | "accretionary_melange" | "greenstone")) * supergene(g, c) },
    Setting { name: "native copper in flood basalt", rate: 0.1, applies: |g, c| on(land(g, c) && g.rock[c] == "flood_basalt") },
    Setting {
        name: "sediment-hosted",
        rate: 0.15,
        applies: |g, c| on(land(g, c) && (g.rock[c] == "rift_fill" || (g.rock[c] == "clastic_sedimentary" && g.province_is(c, &[P::IntracratonicBasin, P::ContinentalRift])))),
    },
    Setting { name: "skarn", rate: 0.2, applies: |g, c| on(land(g, c) && g.rock[c] == "granitoid" && g.touches_rock(c, "carbonate")) },
    Setting { name: "iron oxide–copper–gold", rate: 0.05, applies: |g, c| on(land(g, c) && g.rock[c] == "cratonic_basement" && age(g, c) > 1000.0) },
];

const TIN: &[Setting] = &[
    Setting { name: "collisional granite", rate: 0.26, applies: |g, c| on(land(g, c) && g.rock[c] == "granitoid" && g.province_is(c, OROGENS)) },
    // The mountains are gone, their granite is not.
    Setting { name: "granite of a worn-down belt", rate: 0.19, applies: |g, c| on(block(g, c, 60.0, 650.0) && g.rock[c] == "granitoid" && !g.province_is(c, OROGENS)) },
    Setting { name: "granite at depth", rate: 0.032, applies: |g, c| on(block(g, c, 60.0, 650.0)) },
];

const LEAD_ZINC_SILVER: &[Setting] = &[
    Setting { name: "old rift, since folded", rate: 0.1, applies: |g, c| on(land(g, c) && g.rock[c] == "metamorphic" && (900.0..2000.0).contains(&g.basement_age[c])) },
    Setting { name: "Mississippi Valley-type", rate: 0.2, applies: |g, c| on(land(g, c) && g.rock[c] == "carbonate" && g.province_is(c, BASINS)) },
    Setting {
        name: "sedimentary exhalative",
        rate: 0.1,
        applies: |g, c| {
            on(land(g, c) && matches!(g.rock[c], "rift_fill" | "clastic_sedimentary") && g.province_is(c, &[P::ContinentalRift, P::BackarcBasin, P::IntracratonicBasin]) && age(g, c) > 500.0)
        },
    },
    Setting { name: "silver veins by granite", rate: 0.1, applies: |g, c| on(land(g, c) && g.rock[c] == "granitoid" && g.province_is(c, OROGENS)) },
    Setting { name: "epithermal silver", rate: 0.3, applies: |g, c| on(land(g, c) && g.rock[c] == "arc_volcanic" && age(g, c) < 50.0) },
    Setting { name: "volcanogenic massive sulfide", rate: 0.15, applies: |g, c| on(land(g, c) && matches!(g.rock[c], "ophiolite" | "accretionary_melange" | "greenstone")) },
];

const GOLD: &[Setting] = &[
    Setting { name: "orogenic gold in ancient crust", rate: 0.13, applies: |g, c| on(old_ground(g, c, ANCIENT)) },
    Setting { name: "orogenic gold in greenstone", rate: 0.63, applies: |g, c| on(land(g, c) && g.rock[c] == "greenstone") * if g.group(c) == 'A' { 1.3 } else { 1.0 } },
    Setting { name: "orogenic gold in old belts", rate: 0.13, applies: |g, c| on(land(g, c) && g.rock[c] == "metamorphic" && g.province_is(c, OROGENS)) },
    Setting {
        name: "ancient crust under thin cover",
        rate: 0.063,
        applies: |g, c| on(land(g, c) && g.basement_age[c] >= ANCIENT && g.province_is(c, &[P::Platform, P::Craton, P::PaleoOrogen, P::ExtendedCrust])),
    },
    Setting {
        name: "in sediments of an uplift",
        rate: 0.19,
        applies: |g, c| on(land(g, c) && matches!(g.rock[c], "carbonate" | "clastic_sedimentary") && g.province_is(c, &[P::BasementUplift, P::OrogenicPlateau])),
    },
    Setting { name: "epithermal and porphyry gold", rate: 0.19, applies: |g, c| on(land(g, c) && (g.province_is(c, &[P::VolcanicArc]) || g.rock[c] == "arc_volcanic") && age(g, c) < 100.0) },
];

const COAL: &[Setting] = &[
    Setting { name: "foreland basin coal (high grade)", rate: 0.48, applies: |g, c| on(since_plants(g, c) && g.rock[c] == "clastic_sedimentary" && g.province_is(c, &[P::ForelandBasin])) },
    Setting { name: "basin coal and lignite", rate: 0.12, applies: |g, c| on(since_plants(g, c) && g.rock[c] == "clastic_sedimentary" && g.province_is(c, &[P::IntracratonicBasin, P::Platform])) },
    Setting { name: "coal between uplifts", rate: 0.3, applies: |g, c| on(since_plants(g, c) && g.rock[c] == "clastic_sedimentary" && g.province_is(c, &[P::BasementUplift])) },
    Setting {
        name: "rift coal",
        rate: 0.18,
        applies: |g, c| on(since_plants(g, c) && matches!(g.rock[c], "rift_fill" | "clastic_sedimentary") && g.province_is(c, &[P::ContinentalRift, P::ExtendedCrust])),
    },
    // The swamps before and behind the mountains of their time.
    Setting {
        name: "coal by a worn-down belt",
        rate: 0.18,
        applies: |g, c| {
            on(since_plants(g, c) && block(g, c, 250.0, 600.0) && g.rock[c] == "clastic_sedimentary" && g.province_is(c, &[P::IntracratonicBasin, P::Platform, P::BasementUplift, P::PaleoOrogen]))
        },
    },
];

const SALT: &[Setting] = &[
    Setting { name: "rock salt", rate: 1.5, applies: |g, c| on(land(g, c) && g.rock[c] == "evaporite") },
    Setting { name: "salt flats", rate: 2.0, applies: |g, c| on(g.salt_lake[c] || (land(g, c) && g.closed_basin[c] && g.group(c) == 'B' && g.slope[c] < 0.5)) },
    Setting { name: "sea salt by the sun", rate: 1.0, applies: |g, c| on(g.coast(c) && (g.group(c) == 'B' || g.code(c).starts_with("Cs"))) },
];

const PEAT: &[Setting] = &[
    Setting { name: "peatland", rate: 0.8, applies: |g, c| on(peaty(g, c)) },
    Setting { name: "fen and bog in wetlands", rate: 2.0, applies: |g, c| on(land(g, c) && g.biome[c] == "wetland" && g.warmest(c) < 25.0) },
];

const GEMSTONES: &[Setting] = &[
    Setting { name: "pegmatite gems", rate: 0.05, applies: |g, c| on(land(g, c) && g.rock[c] == "granitoid" && g.province_is(c, OROGENS)) },
    Setting { name: "rubies and sapphires in marble", rate: 0.05, applies: |g, c| on(land(g, c) && g.rock[c] == "metamorphic" && g.touches_rock(c, "carbonate") && g.province_is(c, OROGENS)) },
];

const DIAMONDS: &[Setting] = &[
    // Clifford's rule: they come up through the oldest, thickest crust, whatever covers it.
    Setting { name: "kimberlite", rate: 0.03, applies: |g, c| on(land(g, c) && g.basement_age[c] >= ANCIENT) },
    Setting { name: "lamproite", rate: 0.005, applies: |g, c| on(land(g, c) && (1500.0..ANCIENT).contains(&g.basement_age[c])) },
];

const TOOLSTONE: &[Setting] =
    &[Setting { name: "flint and chert", rate: 1.0, applies: |g, c| on(land(g, c) && g.rock[c] == "carbonate") }, Setting { name: "obsidian", rate: 0.5, applies: |g, c| on(erupting(g, c)) }];

const SULFUR: &[Setting] = &[
    Setting { name: "volcanic sulfur", rate: 0.3, applies: |g, c| on(erupting(g, c)) },
    Setting { name: "salt dome cap rock", rate: 0.2, applies: |g, c| on(land(g, c) && g.rock[c] == "evaporite") },
];

const SALTPETER: &[Setting] = &[
    // The Atacama's: next to no rain, for a long time.
    Setting { name: "desert nitrate", rate: 0.5, applies: |g, c| on(land(g, c) && g.group(c) == 'B' && g.precipitation[c] < 30.0) },
    Setting { name: "caves", rate: 0.05, applies: |g, c| on(land(g, c) && g.rock[c] == "carbonate") },
    Setting { name: "soils with a hot dry season", rate: 0.1, applies: |g, c| on(land(g, c) && g.warmest(c) > 28.0 && matches!(g.code(c), "BSh" | "Aw" | "Cwa")) },
];

/// Under shallow seas as well as on land, where the ground is deep sediment old enough to have
/// cooked and young enough to have kept its oil.
fn oil_ground(g: &Ground, c: usize) -> bool {
    matches!(g.rock[c], "clastic_sedimentary" | "carbonate" | "evaporite" | "rift_fill") && (2.0..600.0).contains(&age(g, c)) && g.elevation[c] > -2500.0
}

const PETROLEUM: &[Setting] = &[
    Setting { name: "foreland basin oil and gas", rate: 1.5, applies: |g, c| on(oil_ground(g, c) && g.province_is(c, &[P::ForelandBasin])) },
    Setting { name: "passive margin oil and gas", rate: 0.4, applies: |g, c| on(oil_ground(g, c) && g.province_is(c, &[P::ExtendedCrust])) },
    Setting { name: "rift basin oil and gas", rate: 0.5, applies: |g, c| on(oil_ground(g, c) && g.province_is(c, &[P::ContinentalRift])) },
    Setting { name: "interior basin oil and gas", rate: 0.3, applies: |g, c| on(oil_ground(g, c) && g.province_is(c, &[P::IntracratonicBasin])) },
    Setting { name: "basin beside an arc", rate: 0.15, applies: |g, c| on(oil_ground(g, c) && g.province_is(c, &[P::ForearcBasin, P::BackarcBasin])) },
];

const URANIUM: &[Setting] = &[
    // Dissolved from the hills and dropped where the sandstone holds old plants.
    Setting { name: "in sandstone", rate: 0.12, applies: |g, c| on(land(g, c) && g.rock[c] == "clastic_sedimentary" && g.province_is(c, BASINS) && (2.0..400.0).contains(&age(g, c))) },
    Setting {
        name: "at an old unconformity",
        rate: 0.19,
        applies: |g, c| on(land(g, c) && matches!(g.rock[c], "cratonic_basement" | "metamorphic") && age(g, c) > 1600.0 && g.touches_rock(c, "clastic_sedimentary")),
    },
    Setting {
        name: "in sandstone beside the granite it washed from",
        rate: 0.19,
        applies: |g, c| on(land(g, c) && g.rock[c] == "clastic_sedimentary" && (g.touches_rock(c, "granitoid") || g.touches_rock(c, "cratonic_basement"))),
    },
    Setting { name: "under cover on an old block", rate: 0.031, applies: |g, c| on(land(g, c) && g.basement_age[c] >= 1600.0 && g.province_is(c, &[P::Platform, P::IntracratonicBasin])) },
    Setting { name: "veins in granite", rate: 0.062, applies: |g, c| on(land(g, c) && g.rock[c] == "granitoid" && g.province_is(c, OROGENS)) },
];

const ALUMINIUM: &[Setting] = &[
    // Hot, wet, gently sloping ground that has stood still long enough to rot.
    Setting {
        name: "lateritic bauxite",
        rate: 0.3,
        applies: |g, c| {
            on(land(g, c)
                && g.group(c) == 'A'
                && g.precipitation[c] > 1200.0
                && g.slope[c] < 5.0
                && g.province_is(c, &[P::Craton, P::Platform, P::PaleoOrogen, P::IntracratonicBasin, P::ExtendedCrust, P::ContinentalFloodBasalt]))
        },
    },
    Setting { name: "karst bauxite", rate: 0.1, applies: |g, c| on(land(g, c) && g.rock[c] == "carbonate" && g.temperature[c] > 14.0 && g.precipitation[c] > 600.0) },
];

const NICKEL_CHROMIUM_PLATINUM: &[Setting] = &[
    Setting { name: "sulfide in old lavas", rate: 0.3, applies: |g, c| on(land(g, c) && g.rock[c] == "greenstone") },
    Setting { name: "layered intrusion or sulfide in ancient crust", rate: 0.05, applies: |g, c| on(old_ground(g, c, ANCIENT)) },
    Setting { name: "sulfide under flood basalt", rate: 0.05, applies: |g, c| on(land(g, c) && g.rock[c] == "flood_basalt" && g.province_is(c, &[P::ContinentalFloodBasalt])) },
    Setting { name: "chromite in ophiolite", rate: 0.4, applies: |g, c| on(land(g, c) && g.rock[c] == "ophiolite") },
    Setting { name: "nickel laterite", rate: 1.0, applies: |g, c| on(land(g, c) && g.rock[c] == "ophiolite" && g.group(c) == 'A') },
];

const RARE_EARTHS: &[Setting] = &[
    Setting { name: "carbonatite", rate: 0.1, applies: |g, c| on(land(g, c) && g.province_is(c, &[P::ContinentalRift, P::ContinentalHotspotTrack])) },
    Setting { name: "carbonatite in old crust", rate: 0.01, applies: |g, c| on(land(g, c) && g.basement_age[c] >= 1000.0) },
    Setting { name: "clay on weathered granite", rate: 0.15, applies: |g, c| on(land(g, c) && g.rock[c] == "granitoid" && g.temperature[c] > 16.0 && g.precipitation[c] > 1000.0) },
    Setting { name: "heavy beach sand", rate: 0.05, applies: |g, c| on(g.coast(c) && g.temperature[c] > 16.0 && g.province_is(c, &[P::ExtendedCrust, P::Platform, P::Craton])) },
];

const LITHIUM: &[Setting] = &[
    Setting { name: "salt-lake brine", rate: 0.4, applies: |g, c| on(land(g, c) && g.group(c) == 'B' && g.slope[c] < 0.5 && (g.salt_lake[c] || g.closed_basin[c])) },
    Setting { name: "pegmatite", rate: 0.05, applies: |g, c| on(land(g, c) && g.rock[c] == "granitoid" && g.province_is(c, OROGENS)) },
    Setting { name: "pegmatite in ancient crust", rate: 0.05, applies: |g, c| on(old_ground(g, c, ANCIENT)) },
];

const PHOSPHATE: &[Setting] = &[
    Setting {
        name: "sea-floor phosphate",
        rate: 0.1,
        applies: |g, c| {
            on(land(g, c)
                && matches!(g.rock[c], "carbonate" | "clastic_sedimentary")
                && g.lat[c].abs() < 40.0
                && g.province_is(c, &[P::Platform, P::ExtendedCrust, P::ForelandBasin])
                && (2.0..600.0).contains(&age(g, c)))
        },
    },
    Setting { name: "carbonatite", rate: 0.05, applies: |g, c| on(land(g, c) && g.province_is(c, &[P::ContinentalRift])) },
    Setting { name: "guano", rate: 0.3, applies: |g, c| on(g.coast(c) && g.group(c) == 'B') },
];

const POTASH: &[Setting] = &[
    Setting { name: "evaporite basin", rate: 0.4, applies: |g, c| on(land(g, c) && g.rock[c] == "evaporite" && age(g, c) > 2.0) },
    Setting { name: "salt-lake brine", rate: 0.05, applies: |g, c| on(land(g, c) && g.group(c) == 'B' && (g.salt_lake[c] || (g.closed_basin[c] && g.slope[c] < 0.5))) },
];
