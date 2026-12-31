//! Known cases, circulation → climate → hydrology → biomes: Earth's real topography (ETOPO1,
//! one degree) goes in as the elevation; winds, currents, sea-surface anomalies,
//! temperature, rain, rivers and biomes come out and are checked against what Earth does.
//! The biome classifier is also fed station climates directly, so its own errors show
//! apart from the climate model's.
//!
//! `cargo test --test known_cases earth_climate:: -- --nocapture` prints the scorecard;
//! `cargo test --test known_cases earth_climate:: -- --ignored` asserts the known gaps.

use crate::known::{Scorecard, cells_in, mean, near};
use geoforge_analysis::koppen::{self, Koppen, KoppenRules};
use geoforge_biomes::{BiomesParams, CellClimate, classify};
use geoforge_body::Archetype;
use geoforge_core::grid::AnyGrid;
use geoforge_core::grid::{Cell, Grid};
use geoforge_core::key::Key;
use geoforge_core::product::LayerId;
use geoforge_core::shapes::Field;
use geoforge_products::Products;
use std::collections::BTreeMap;
use std::ops::RangeInclusive;
use std::sync::OnceLock;

/// Climate normals of a station (approximate, rounded).
struct Station {
    name: &'static str,
    lat: f64,
    lon: f64,
    elev_m: f64,
    /// Annual mean, °C.
    t: f64,
    /// Warmest minus coldest month, °C.
    range: f64,
    /// mm/yr.
    precip: f64,
    /// Share of the year's rain in the warm half-year.
    warm_share: f64,
    koppen: &'static str,
    /// Biomes the station's surroundings belong to (WWF terrestrial biomes, in this model's
    /// classes).
    biomes: &'static [&'static str],
}

/// A station: where it is (`[lat, lon, elev_m]`), its normals (`[t, range, precip,
/// warm_share]`), its Köppen class and its biomes.
const fn st(name: &'static str, place: [f64; 3], normals: [f64; 4], koppen: &'static str, biomes: &'static [&'static str]) -> Station {
    let [lat, lon, elev_m] = place;
    let [t, range, precip, warm_share] = normals;
    Station { name, lat, lon, elev_m, t, range, precip, warm_share, koppen, biomes }
}

const TF: &str = "temperate_deciduous_forest";
#[rustfmt::skip]
const STATIONS: &[Station] = &[
    st("London", [51.5, -0.1, 25.0], [11.3, 13.5, 620.0, 0.48], "Cfb", &[TF]),
    st("Moscow", [55.75, 37.6, 156.0], [5.8, 25.7, 700.0, 0.62], "Dfb", &[TF, "boreal_forest"]),
    st("Yakutsk", [62.0, 129.7, 98.0], [-8.8, 58.0, 240.0, 0.72], "Dfd", &["boreal_forest"]),
    st("Chicago", [41.9, -87.6, 180.0], [10.0, 27.9, 950.0, 0.6], "Dfa", &[TF, "temperate_grassland"]),
    st("Beijing", [39.9, 116.4, 44.0], [12.9, 30.0, 570.0, 0.85], "Dwa", &[TF, "temperate_grassland"]),
    st("Vancouver", [49.25, -123.1, 70.0], [10.5, 14.5, 1450.0, 0.28], "Cfb", &["temperate_rainforest"]),
    st("Reykjavik", [64.1, -21.9, 50.0], [4.7, 11.0, 850.0, 0.42], "Cfc", &["tundra", "boreal_forest"]),
    st("Los Angeles", [34.05, -118.25, 70.0], [18.6, 9.0, 380.0, 0.08], "Csb", &["mediterranean_woodland"]),
    st("Perth", [-31.95, 115.85, 20.0], [18.7, 11.0, 730.0, 0.12], "Csa", &["mediterranean_woodland"]),
    st("Cape Town", [-33.9, 18.45, 40.0], [17.0, 8.5, 515.0, 0.2], "Csb", &["mediterranean_woodland"]),
    st("Buenos Aires", [-34.6, -58.4, 25.0], [17.9, 13.5, 1200.0, 0.58], "Cfa", &["temperate_grassland", TF]),
    st("Cairo", [30.05, 31.25, 75.0], [22.0, 14.5, 25.0, 0.15], "BWh", &["hot_desert"]),
    st("Riyadh", [24.7, 46.7, 610.0], [26.5, 22.0, 100.0, 0.15], "BWh", &["hot_desert"]),
    st("In Salah", [27.2, 2.5, 270.0], [25.5, 25.0, 15.0, 0.3], "BWh", &["hot_desert"]),
    st("Timbuktu", [16.8, -3.0, 260.0], [29.0, 12.0, 200.0, 0.95], "BWh", &["hot_desert", "savanna"]),
    st("Phoenix", [33.45, -112.07, 340.0], [24.0, 21.0, 200.0, 0.45], "BWh", &["hot_desert"]),
    st("Alice Springs", [-23.7, 133.9, 545.0], [21.0, 16.0, 285.0, 0.68], "BWh", &["hot_desert"]),
    st("Lima", [-12.05, -77.05, 150.0], [19.4, 7.0, 15.0, 0.6], "BWh", &["hot_desert"]),
    st("Tehran", [35.7, 51.4, 1190.0], [18.5, 27.0, 230.0, 0.15], "BSk", &["temperate_grassland", "cold_desert", "hot_desert"]),
    st("Dodge City", [37.75, -100.0, 790.0], [13.0, 26.0, 560.0, 0.75], "BSk", &["temperate_grassland"]),
    st("Ulaanbaatar", [47.9, 106.9, 1350.0], [-0.4, 40.0, 270.0, 0.88], "Dwc", &["temperate_grassland", "cold_desert"]),
    st("Astana", [51.15, 71.45, 350.0], [3.5, 37.0, 330.0, 0.6], "Dfb", &["temperate_grassland"]),
    st("Manaus", [-3.1, -60.0, 70.0], [27.0, 1.8, 2300.0, 0.4], "Af", &["tropical_rainforest"]),
    st("Singapore", [1.35, 103.8, 15.0], [27.5, 1.8, 2500.0, 0.45], "Af", &["tropical_rainforest"]),
    st("Kinshasa", [-4.3, 15.3, 310.0], [25.3, 4.0, 1400.0, 0.6], "Aw", &["tropical_seasonal_forest", "savanna"]),
    st("Mumbai", [19.1, 72.9, 10.0], [27.2, 6.0, 2200.0, 0.97], "Am", &["tropical_seasonal_forest"]),
    st("Nairobi", [-1.3, 36.8, 1660.0], [17.8, 4.0, 870.0, 0.45], "Cwb", &["savanna", "tropical_seasonal_forest"]),
    // Lhasa's valley is steppe, below the treeline; the plateau above is alpine.
    st("Lhasa", [29.65, 91.1, 3650.0], [8.0, 17.0, 430.0, 0.92], "Cwb", &["temperate_grassland", "alpine"]),
    st("Utqiagvik", [71.3, -156.8, 10.0], [-11.0, 31.0, 140.0, 0.65], "ET", &["tundra"]),
    st("Summit, Greenland", [72.6, -38.5, 3200.0], [-30.0, 30.0, 250.0, 0.5], "EF", &["ice_sheet"]),
    st("Vostok", [-78.45, 106.8, 3490.0], [-55.0, 35.0, 20.0, 0.5], "EF", &["ice_sheet"]),
];

// Known gaps, by station or place: what the model gets wrong there.
const SOUTH_ATLANTIC: &str = "the modelled tropical South Atlantic is warm enough for storms (26.7 °C at 15°S 25°W, observed ~26), and the wind shear that stops real storms there is not modelled";
const LIMA: &str = "Lima runs 8 °C warm (27.5 °C): the Humboldt's cold offshore does not reach the air ashore, which has no stratus deck";
const ICELAND: &str = "Reykjavik runs 6 °C cold (−1.6 °C): the overturning's warm branch passes east of Iceland";
const ANTARCTICA: &str = "the Antarctic plateau is ~9 °C too warm";
const LIMA_RAIN: &str = "coastal Peru gets 224 mm (observed 15; GPCP's 1° cell, which takes in the Andes' foot, 492): no stratus-capped inversion holds the rain back";
const TIBET_RAIN: &str = "just under its range: little of the monsoon climbs to Tibet (Lhasa 189 mm, observed 430)";
const COLD_WEST: &str = "the south-western United States runs 6 °C cold (Phoenix 18.4 °C, observed 24), on observed winds too: the model's deserts have summers 3–5 °C too cool";
const TEMPERATURE_GAPS: &[(&str, &str)] = &[
    ("Beijing", "eastern China runs 4 °C warm (Beijing 17.3 °C, observed 12.9): its winters are too mild"),
    ("Phoenix", COLD_WEST),
    ("Reykjavik", ICELAND),
    ("Chicago", "Chicago runs 5 °C warm (14.7 °C, observed 10.0): the modelled January wind there is not the real one out of Canada"),
    ("Lima", LIMA),
    ("Vostok", ANTARCTICA),
    ("Tehran", "just under its range (14.45 °C, observed 18.5)"),
    ("Yakutsk", "on the edge of its range (−4.8 °C, observed −8.8): its winters are 4 °C too mild"),
    ("Utqiagvik", "Arctic Alaska runs 6 °C warm (−5.2 °C, observed −11): the modelled January wind there comes off the Pacific"),
];
const RANGE_GAPS: &[(&str, &str)] =
    &[("Manaus", "Manaus's annual range is 4.7 °C (expect 0–4 °C) with the seasonal ITCZ shift on the stationary-wave winds"), ("London", "just over its range (19.3 °C, observed 14)")];
const RAIN_GAPS: &[(&str, &str)] = &[
    ("Riyadh", "just under its range (49 mm, observed 100): Arabia's rain was at the range's edge (50 mm) already"),
    ("Buenos Aires", "the pampas' summers are too dry (Buenos Aires 493 mm, observed 1200)"),
    ("Lhasa", TIBET_RAIN),
    ("Astana", "the Kazakh steppe is nearly three times too wet (875 mm, observed 330)"),
    ("Cairo", "the south-east Mediterranean's winter rain reaches 200 km inland (Cairo 139 mm, observed 25)"),
    ("Lima", LIMA_RAIN),
    ("London", "Europe's western shores are half as wet again as GPCP has them (London 1716 mm, observed 620; GPCP's cell 835), on observed winds too"),
    ("Utqiagvik", "Arctic Alaska is too wet (501 mm, observed 140; GPCP's cell 204)"),
    (
        "Nairobi",
        "East Africa runs wet (2000 mm, observed 870): the monsoons' cross-equatorial flow rains on the Kenyan highlands, which the Somali upwelling and the Indian Ocean's Walker cell keep dry",
    ),
];
const PLACE_GAPS: &[(&str, &str)] = &[
    ("Australian outback", "savanna's dry edge: a tenth more rain (about 320 mm at Alice Springs, observed 285) since the sea off Western Australia is as warm as the real one"),
    ("Kazakh steppe", "nearly three times too wet, it grows forest"),
    ("Congo", "on the line between savanna and seasonal forest: the modelled Congo has a dry season"),
    ("Eastern US", "the Eastern US cell's summers are too dry (temperate grassland)"),
    ("Central Europe", "winters 2–3 °C too cold tip it from broadleaved to boreal forest: the sea's mildness gives out too near the coast"),
    ("Greece", "Greece's summers are not dry enough (temperate deciduous forest)"),
    ("Amazon", "every one-degree lowland cell on a big river turns wetland: the wetland rule keys on discharge, not on how much of the cell floods"),
];
/// Seasons of rain the model gets wrong.
const SEASON_GAPS: &[(&str, &str)] = &[("Beijing", "Beijing's summer share is just short (0.63): storms bring too much winter rain")];
/// Biome shares that follow a known gap.
const SHARE_GAPS: &[(&str, &str)] = &[
    ("temperate_grassland", "just over 0.13 (0.14): the dry central United States and Tibet read as grassland"),
    ("mediterranean_woodland", "just under 0.01: Greece and the lands east of it have summers too wet for it or winters too cold"),
    ("boreal_forest", "just over 0.15 (0.17): the rim of the European and Siberian interiors is a little cold for broadleaved forest"),
];
const CLASSIFIER_GAPS: &[(&str, &str)] = &[
    ("Vancouver", "temperate rainforest needs 1500 mm and a range under 14 °C; Vancouver has 1450 mm and 14.5 °C"),
    ("Reykjavik", "mild-winter subpolar climates fall through to temperate forest: boreal needs winters below −3 °C"),
    ("Tehran", "a semi-arid 18 °C mean reads as savanna even with frosty winters"),
    ("Nairobi", "tropical highlands read as temperate: the tropical classes need an 18 °C coldest month"),
];

/// The modelled climate puts 13 of 31 stations in their full class; fewer is a regression.
const FULL_CLASS_FLOOR: f64 = 0.38;
// Köppen from station normals. The rebuilt months are sinusoids in phase with each other, the
// coldest month is the mean less half the range, and many stations sit on a line.
const ON_THE_LINE: &str = "on a class line with these rounded normals";
const KOPPEN_CLASSIFIER_GAPS: &[(&str, &str)] = &[
    ("Yakutsk", "the coldest month comes out −37.8 °C, just over the −38 °C line for d"),
    ("Beijing", "the coldest month is taken as the mean less half the range (−2.1 °C); Beijing's January is −3.1"),
    ("Vancouver", "a 37 mm driest summer month is under Peel's 40 mm for s; Vancouver is often classed Csb"),
    ("Los Angeles", ON_THE_LINE),
    ("Alice Springs", ON_THE_LINE),
    ("Tehran", ON_THE_LINE),
    ("Dodge City", ON_THE_LINE),
    ("Ulaanbaatar", "270 mm against a 272 mm aridity line; Ulaanbaatar is often classed BSk"),
    ("Astana", ON_THE_LINE),
    ("Lhasa", "430 mm against a 440 mm aridity line; Lhasa is often classed BSk"),
    ("Mumbai", "Am needs a 12 mm driest month at 2200 mm and Mumbai's dry season has none; it is often classed Aw"),
    ("Kinshasa", "the June–August dry season is only part of the cold half-year, which the in-phase rain curve spreads over all of it"),
    ("Nairobi", "two rainy seasons, which an annual sinusoid cannot show"),
];

/// The stations' classes follow Köppen's −3 °C boundary between C and D (Lhasa is Cwb).
const KOPPEN_RULES: KoppenRules = KoppenRules { cold_boundary_c: -3.0 };

fn koppen_of(t: f64, range: f64, precip: f64, warm_share: f64) -> Koppen {
    koppen::classify(t, range, precip, warm_share, &KOPPEN_RULES)
}

fn observed(st: &Station) -> Koppen {
    Koppen::from_code(st.koppen).expect("a Köppen code")
}

/// Earth's climate on its real topography, with the fields the cases read.
struct Earth {
    grid: AnyGrid,
    p: Products,
    elev: Vec<f64>,
    t: Vec<f64>,
    t_range: Vec<f64>,
    precip: Vec<f64>,
    warm_share: Vec<f64>,
}

fn earth() -> &'static Earth {
    static E: OnceLock<Earth> = OnceLock::new();
    E.get_or_init(|| {
        let g = crate::known::grid();
        let e = crate::known::etopo(&g);
        let mut inputs = Products::new();
        inputs.insert(crate::known::elevation_product(&g, e.clone()));
        inputs.insert(crate::known::rough_elevation_product(&g, e.clone()));
        let body = Archetype::Earth.context(Key(1), "Earth");
        let p = crate::known::run(&body, &g, inputs, &[LayerId::Circulation, LayerId::Climate, LayerId::Hydrology, LayerId::Biomes]);
        Earth {
            t: crate::known::scalar(&p, Products::temperature),
            t_range: crate::known::scalar(&p, Products::temperature_range),
            precip: crate::known::scalar(&p, Products::precipitation),
            warm_share: crate::known::scalar(&p, Products::precipitation_warm_share),
            elev: e.iter().map(|&v| f64::from(v)).collect(),
            grid: g,
            p,
        }
    })
}

impl Earth {
    fn sea(&self, lat: RangeInclusive<f64>, lon0: f64, lon1: f64) -> Vec<Cell> {
        cells_in(&self.grid, lat, lon0, lon1).into_iter().filter(|&c| self.elev[c as usize] < 0.0).collect()
    }

    fn land(&self) -> Vec<Cell> {
        self.grid.cells().filter(|&c| self.elev[c as usize] >= 0.0).collect()
    }

    /// The cell at a place, or the nearest land cell (a coastal station whose cell is sea).
    fn at_land(&self, lat: f64, lon: f64) -> usize {
        near(&self.grid, lat, lon, 2, |c| self.elev[c as usize] >= 0.0) as usize
    }

    /// The land cell within a degree of a station whose height is nearest the station's: a
    /// one-degree cell averages over valleys and ranges, and Lima's own cell is mostly Andes.
    fn station_cell(&self, st: &Station) -> usize {
        let near = cells_in(&self.grid, (st.lat - 1.0)..=(st.lat + 1.0), st.lon - 1.0, st.lon + 1.0);
        near.into_iter()
            .filter(|&c| self.elev[c as usize] >= 0.0)
            .min_by(|&a, &b| (self.elev[a as usize] - st.elev_m).abs().total_cmp(&(self.elev[b as usize] - st.elev_m).abs()))
            .map_or_else(|| self.at_land(st.lat, st.lon), |c| c as usize)
    }

    fn station(&self, name: &str) -> (&'static Station, usize) {
        let st = STATIONS.iter().find(|st| st.name == name).unwrap();
        (st, self.station_cell(st))
    }

    /// Area-weighted mean (east, north) of a vector field.
    fn vector_mean(&self, f: &Field<[f32; 2]>, cells: &[Cell]) -> (f64, f64) {
        (mean(&self.grid, cells, |c| f64::from(f.get(c)[0])), mean(&self.grid, cells, |c| f64::from(f.get(c)[1])))
    }

    /// The commonest land biome, by area, within 1.5° of a place (lakes left out: they are
    /// hydrology's).
    fn dominant_biome(&self, lat: f64, lon: f64) -> String {
        let b = self.p.biome().unwrap();
        let mut area: BTreeMap<String, f64> = BTreeMap::new();
        for c in cells_in(&self.grid, (lat - 1.5)..=(lat + 1.5), lon - 1.5, lon + 1.5) {
            if let Some(r) = b.row_at(c).filter(|r| self.elev[c as usize] >= 0.0 && r.slug != "lake") {
                *area.entry(r.slug.clone()).or_default() += self.grid.area_sr(c);
            }
        }
        area.into_iter().max_by(|a, b| a.1.total_cmp(&b.1)).map_or("none".into(), |(k, _)| k)
    }
}

fn winds(s: &mut Scorecard, e: &Earth) {
    let (jan, jul) = (e.p.wind_jan().unwrap(), e.p.wind_jul().unwrap());
    let east = |w, cells: &[Cell]| e.vector_mean(w, cells).0;
    let north = |w, cells: &[Cell]| e.vector_mean(w, cells).1;
    for (name, w) in [("January", jan), ("July", jul)] {
        s.range("winds", format!("{name} trades, 10–20°N, east–west"), east(w, &e.sea(10.0..=20.0, -180.0, 180.0)), -10.0..=-1.0, "m/s");
        s.range("winds", format!("{name} trades, 10–20°S, east–west"), east(w, &e.sea(-20.0..=-10.0, -180.0, 180.0)), -10.0..=-1.0, "m/s");
        s.range("winds", format!("{name} westerlies, 40–55°S, east–west"), east(w, &e.sea(-55.0..=-40.0, -180.0, 180.0)), 2.0..=15.0, "m/s");
    }
    s.range("winds", "January westerlies, 40–55°N, east–west", east(jan, &e.sea(40.0..=55.0, -180.0, 180.0)), 2.0..=15.0, "m/s");
    let arabian = e.sea(8.0..=18.0, 55.0, 72.0);
    s.range("winds", "July southwest monsoon, Arabian Sea, east–west", east(jul, &arabian), 2.0..=15.0, "m/s");
    s.range("winds", "January northeast monsoon, Arabian Sea, east–west", east(jan, &arabian), -10.0..=0.0, "m/s");
    s.range("winds", "July West African monsoon, 5–12°N 10°W–10°E, northward", north(jul, &cells_in(&e.grid, 5.0..=12.0, -10.0, 10.0)), 0.5..=10.0, "m/s");
    s.range("winds", "January South China Sea, northward", north(jan, &e.sea(10.0..=20.0, 110.0, 120.0)), -10.0..=-0.5, "m/s");
}

fn ocean(s: &mut Scorecard, e: &Earth) {
    let cur = e.p.ocean_currents().unwrap();
    let flow = |lat, lon0, lon1| e.vector_mean(cur, &e.sea(lat, lon0, lon1));
    s.range("currents", "Gulf Stream, 30–38°N 80–72°W, northward", flow(30.0..=38.0, -80.0, -72.0).1, 0.1..=2.0, "m/s");
    s.range("currents", "Kuroshio, 25–35°N 125–140°E, northward", flow(25.0..=35.0, 125.0, 140.0).1, 0.05..=2.0, "m/s");
    s.range("currents", "California Current, 25–40°N 130–120°W, northward", flow(25.0..=40.0, -130.0, -120.0).1, -1.0..=-0.01, "m/s");
    s.range("currents", "Humboldt Current, 30–10°S 85–75°W, northward", flow(-30.0..=-10.0, -85.0, -75.0).1, 0.01..=1.0, "m/s");
    s.range("currents", "Benguela Current, 30–15°S 5–15°E, northward", flow(-30.0..=-15.0, 5.0, 15.0).1, 0.01..=1.0, "m/s");
    s.range("currents", "Antarctic Circumpolar, 50–60°S, eastward", flow(-60.0..=-50.0, -180.0, 180.0).0, 0.05..=1.0, "m/s");
    s.range("currents", "South Equatorial, 3°S–3°N 150–100°W, eastward", flow(-3.0..=3.0, -150.0, -100.0).0, -1.0..=-0.02, "m/s");

    s.range("currents", "Leeuwin Current, 32–20°S 112–116°E, northward", flow(-32.0..=-20.0, 112.0, 116.0).1, -1.0..=-0.02, "m/s");
    s.range("currents", "Indonesian Throughflow, 14–8°S 110–122°E, eastward", flow(-14.0..=-8.0, 110.0, 122.0).0, -1.0..=-0.05, "m/s");

    let sst = e.p.sst_anomaly().unwrap();
    let anom = |lat, lon0, lon1| mean(&e.grid, &e.sea(lat, lon0, lon1), |c| f64::from(*sst.get(c)));
    s.range("sea surface", "Gulf Stream, 35–42°N 72–55°W, warmer than the zonal mean", anom(35.0..=42.0, -72.0, -55.0), 0.0..=10.0, "°C");
    // Observed: annual SST departure from the zonal mean (scripts/real-earth/check.py).
    #[rustfmt::skip]
    let observed = [
        ("Kuroshio, 30–40°N 130–150°E", 30.0..=40.0, 130.0, 150.0, 0.2),
        ("California Current, 25–40°N 130–115°W", 25.0..=40.0, -130.0, -115.0, -4.2),
        ("Humboldt, 25–5°S 85–72°W", -25.0..=-5.0, -85.0, -72.0, -4.9),
        ("Benguela, 30–15°S 5–14°E", -30.0..=-15.0, 5.0, 14.0, -4.4),
        ("Canary, 15–30°N 25–12°W", 15.0..=30.0, -25.0, -12.0, -3.0),
        ("NE Atlantic, 45–65°N 30°W–10°E", 45.0..=65.0, -30.0, 10.0, 4.4),
        ("Leeuwin, 32–15°S 105–116°E", -32.0..=-15.0, 105.0, 116.0, 0.5),
        ("Timor Sea, 18–8°S 112–130°E", -18.0..=-8.0, 112.0, 130.0, 1.6),
    ];
    for (name, lat, lon0, lon1, obs) in observed {
        // Within 2.5 °C of observed, on the observed side of zero.
        let (lo, hi) = if obs > 0.0 { (f64::max(0.0, obs - 2.5), obs + 2.5) } else { (obs - 2.5, f64::min(0.0, obs + 2.5)) };
        s.range("sea surface", format!("{name} (observed {obs:+.1})"), anom(lat, lon0, lon1), lo..=hi, "°C").gap_if_listed(name, SST_GAPS);
    }
}

fn temperature(s: &mut Scorecard, e: &Earth) {
    let g = &e.grid;
    let all: Vec<Cell> = g.cells().collect();
    let zone = |lo: f64, hi: f64| mean(g, &cells_in(g, lo..=hi, -180.0, 180.0), |c| e.t[c as usize]);
    s.range("temperature", "global mean", mean(g, &all, |c| e.t[c as usize]), 13.5..=15.5, "°C");
    s.range("temperature", "equator, 5°S–5°N", zone(-5.0, 5.0), 25.0..=28.0, "°C");
    s.range("temperature", "75–90°N", zone(75.0, 90.0), -25.0..=-10.0, "°C");
    s.range("temperature", "75–90°S", zone(-90.0, -75.0), -50.0..=-35.0, "°C");
    for st in STATIONS {
        let c = e.station_cell(st);
        // Compare at the station's height: the cell can be a few hundred metres off.
        let at_station = e.t[c] + 6.5 * (e.elev[c].max(0.0) - st.elev_m) / 1000.0;
        s.range("temperature", format!("{} mean (observed {:.1})", st.name, st.t), at_station, (st.t - 4.0)..=(st.t + 4.0), "°C").gap_if_listed(st.name, TEMPERATURE_GAPS);
    }
    for (name, lo, hi) in [("Singapore", 0.0, 4.0), ("Manaus", 0.0, 4.0), ("London", 9.0, 18.0), ("Perth", 7.0, 15.0), ("Moscow", 18.0, 32.0), ("Beijing", 22.0, 36.0), ("Yakutsk", 45.0, 65.0)] {
        let (st, c) = e.station(name);
        s.range("temperature", format!("{name} annual range (observed {:.0})", st.range), e.t_range[c], lo..=hi, "°C").gap_if_listed(name, RANGE_GAPS);
    }
}

fn precipitation(s: &mut Scorecard, e: &Earth) {
    let g = &e.grid;
    for st in STATIONS {
        let v = e.precip[e.station_cell(st)];
        // Within a factor of two or so; a hyperarid station may read zero.
        let lo = if st.precip < 50.0 { 0.0 } else { st.precip * 0.5 };
        s.range("precipitation", format!("{} (observed {:.0})", st.name, st.precip), v, lo..=(st.precip * 1.8 + 60.0), "mm").gap_if_listed(st.name, RAIN_GAPS);
    }
    for name in ["Los Angeles", "Perth", "Cape Town"] {
        s.range("precipitation", format!("{name}: dry summers, warm-half share"), e.warm_share[e.station(name).1], 0.0..=0.35, "").gap_if_listed(name, SEASON_GAPS);
    }
    for name in ["Mumbai", "Beijing", "Timbuktu"] {
        s.range("precipitation", format!("{name}: summer monsoon, warm-half share"), e.warm_share[e.station(name).1], 0.7..=1.0, "").gap_if_listed(name, SEASON_GAPS);
    }
    s.range("precipitation", "land mean (Earth 780)", mean(g, &e.land(), |c| e.precip[c as usize]), 650.0..=950.0, "mm");
    let both = |lo: f64, hi: f64| [e.sea(lo..=hi, -180.0, 180.0), e.sea(-hi..=-lo, -180.0, 180.0)].concat();
    s.range("precipitation", "subtropical oceans, 20–30° (Earth ~700)", mean(g, &both(20.0, 30.0), |c| e.precip[c as usize]), 450.0..=1000.0, "mm");
    s.range("precipitation", "equatorial oceans, 5°S–10°N (Earth ~2000)", mean(g, &e.sea(-5.0..=10.0, -180.0, 180.0), |c| e.precip[c as usize]), 1500.0..=3000.0, "mm");

    let modelled: Vec<Koppen> = STATIONS
        .iter()
        .map(|st| {
            let c = e.station_cell(st);
            koppen_of(e.t[c], e.t_range[c], e.precip[c], e.warm_share[c])
        })
        .collect();
    let share = |same: fn(Koppen, Koppen) -> bool| STATIONS.iter().zip(&modelled).filter(|&(st, &k)| same(k, observed(st))).count() as f64 / STATIONS.len() as f64;
    s.range("climate class", "stations in their Köppen group", share(|a, b| a.group() == b.group()), 0.65..=1.0, "");
    s.range("climate class", "stations in their full Köppen class", share(|a, b| a == b), FULL_CLASS_FLOOR..=1.0, "");
}

fn hydrology(s: &mut Scorecard, e: &Earth) {
    let g = &e.grid;
    let rivers = e.p.rivers().unwrap();
    let biggest = rivers.nodes.rows.values().max_by(|a, b| a.discharge_m3_s.total_cmp(&b.discharge_m3_s)).unwrap();
    let (lat, lon) = crate::known::lat_lon(g, biggest.cell);
    let at_amazon = (lat + 0.5).abs() < 6.0 && (lon + 50.0).abs() < 8.0;
    s.one_of("hydrology", "largest river reaches the sea near the Amazon mouth", if at_amazon { "Amazon" } else { "elsewhere" }, &["Amazon"]);
    let sheds = e.p.watersheds().unwrap();
    let shed = |lat: f64, lon: f64| sheds.row_at(e.at_land(lat, lon) as Cell);
    let to_med = shed(15.6, 32.5).is_some_and(|w| w.reaches_sea && crate::known::lat_lon(g, w.outlet).0 > 28.0);
    s.one_of("hydrology", "Khartoum drains to the Mediterranean", if to_med { "yes" } else { "no" }, &["yes"]);
    for (name, lat, lon) in [("Great Basin", 40.0, -117.0), ("Tarim", 40.0, 83.0), ("Lake Eyre", -28.0, 137.5), ("Lake Chad", 14.0, 16.0)] {
        let closed = shed(lat, lon).is_some_and(|w| !w.reaches_sea);
        s.one_of("hydrology", format!("{name} is a closed basin"), if closed { "closed" } else { "drains to sea" }, &["closed"]);
    }
}

fn biomes(s: &mut Scorecard, e: &Earth) {
    let biome = e.p.biome().unwrap();
    let land = e.land();
    let share = |slug: &str| mean(&e.grid, &land, |c| f64::from(u8::from(biome.row_at(c).is_some_and(|r| r.slug == slug))));
    for (slug, lo, hi) in [
        ("hot_desert", 0.10, 0.20),
        ("temperate_grassland", 0.04, 0.13),
        ("ice_sheet", 0.08, 0.13),
        ("tropical_rainforest", 0.05, 0.12),
        ("boreal_forest", 0.08, 0.15),
        ("tundra", 0.04, 0.10),
        ("savanna", 0.10, 0.20),
        ("mediterranean_woodland", 0.01, 0.04),
    ] {
        s.range("biomes", format!("{slug}, share of land"), share(slug), lo..=hi, "").gap_if_listed(slug, SHARE_GAPS);
    }
    for (name, lat, lon, want) in [
        ("Sahara", 23.0, 10.0, &["hot_desert"][..]),
        ("Arabia", 22.0, 47.0, &["hot_desert"]),
        ("Australian outback", -25.0, 133.0, &["hot_desert"]),
        ("Amazon", -3.0, -62.0, &["tropical_rainforest"]),
        ("Congo", 0.0, 22.0, &["tropical_rainforest", "tropical_seasonal_forest"]),
        ("Cerrado", -15.0, -50.0, &["savanna", "tropical_seasonal_forest"]),
        ("Sahel", 13.0, 0.0, &["savanna"]),
        ("Siberian taiga", 60.0, 100.0, &["boreal_forest"]),
        ("Canadian taiga", 55.0, -100.0, &["boreal_forest"]),
        ("Canadian Arctic", 68.0, -100.0, &["tundra"]),
        ("Greenland", 75.0, -40.0, &["ice_sheet"]),
        ("Antarctica", -80.0, 0.0, &["ice_sheet"]),
        ("Great Plains", 40.0, -100.0, &["temperate_grassland"]),
        ("Kazakh steppe", 50.0, 70.0, &["temperate_grassland"]),
        ("Pampas", -35.0, -62.0, &["temperate_grassland", TF]),
        ("Central Europe", 50.0, 10.0, &[TF]),
        ("Eastern US", 38.0, -82.0, &[TF]),
        ("Greece", 38.0, 22.0, &["mediterranean_woodland"]),
        ("California", 37.0, -121.0, &["mediterranean_woodland"]),
        ("Tibet", 33.0, 88.0, &["alpine", "cold_desert", "tundra"]),
    ] {
        s.one_of("biomes", name, &e.dominant_biome(lat, lon), want).gap_if_listed(name, PLACE_GAPS);
    }
}

/// Sea ice against NSIDC's 1991–2020 extents, reefs against the Allen Coral Atlas, and the
/// sea's productivity against the great fisheries and the gyre deserts.
fn oceans(s: &mut Scorecard, e: &Earth) {
    use geoforge_analysis::oceans::{Reef, Sea, SeaIce};
    let sea = Sea::read(&e.p, &e.grid, 6371.0, true).unwrap();
    let ice = sea.ice();
    let (max_n, max_s) = sea.ice_area_km2(&ice, &[SeaIce::Seasonal, SeaIce::Perennial]);
    let (min_n, min_s) = sea.ice_area_km2(&ice, &[SeaIce::Perennial]);
    s.range("oceans", "Arctic sea ice in March, million km² (NSIDC ~15)", max_n / 1e6, 13.0..=18.0, "").gap_if_listed("Arctic March", OCEAN_GAPS);
    s.range("oceans", "Arctic sea ice in September, million km² (NSIDC ~6)", min_n / 1e6, 4.0..=9.0, "").gap_if_listed("Arctic September", OCEAN_GAPS);
    s.range("oceans", "Antarctic sea ice in September, million km² (NSIDC ~18.5)", max_s / 1e6, 14.0..=22.0, "").gap_if_listed("Antarctic September", OCEAN_GAPS);
    s.range("oceans", "Antarctic sea ice in February, million km² (NSIDC ~3)", min_s / 1e6, 0.5..=5.0, "").gap_if_listed("Antarctic February", OCEAN_GAPS);
    let at = |lat: f64, lon: f64| e.grid.locate(geoforge_core::geom::UnitVec3::from_lat_lon(lat, lon)) as usize;
    let ice_name = |i: SeaIce| i.info().0;
    for (name, lat, lon, want) in [
        ("central Arctic (85°N 0°)", 85.0, 0.0, SeaIce::Perennial),
        ("Bering Sea (58°N 175°W)", 58.0, -175.0, SeaIce::Seasonal),
        ("Sea of Okhotsk (55°N 150°E)", 55.0, 150.0, SeaIce::Seasonal),
        ("Baltic (60°N 20°E)", 60.0, 20.0, SeaIce::Seasonal),
        ("Norwegian Sea (68°N 5°E)", 68.0, 5.0, SeaIce::Open),
        ("North Sea (56°N 3°E)", 56.0, 3.0, SeaIce::Open),
    ] {
        s.one_of("oceans", format!("sea ice, {name}"), ice_name(ice[at(lat, lon)]), &[ice_name(want)]).gap_if_listed(name, OCEAN_GAPS);
    }
    let reefs = sea.reefs();
    let reef_near = |lat: f64, lon: f64| cells_in(&e.grid, (lat - 2.0)..=(lat + 2.0), lon - 2.0, lon + 2.0).iter().any(|&c| matches!(reefs[c as usize], Reef::Reef | Reef::Atoll));
    for (name, lat, lon, want) in [
        ("Great Barrier Reef (18°S 147°E)", -18.0, 147.0, true),
        ("Red Sea (20°N 38°E)", 20.0, 38.0, true),
        ("Jamaica (18°N 77°W)", 18.0, -77.0, true),
        ("Maldives (4°N 73°E)", 4.0, 73.0, true),
        ("Peru coast (12°S 78°W)", -12.0, -78.0, false),
        ("Amazon mouth (1°N 49°W)", 1.0, -49.0, false),
        ("Mediterranean (35°N 18°E)", 35.0, 18.0, false),
    ] {
        s.one_of("oceans", format!("coral reefs, {name}"), if reef_near(lat, lon) { "reef" } else { "none" }, &[if want { "reef" } else { "none" }]).gap_if_listed(name, OCEAN_GAPS);
    }
    let life = sea.productivity();
    for (name, lat, lon, want) in [
        ("Peru upwelling (12°S 79°W)", -12.0, -79.0, 0.5..=1.0),
        ("Benguela upwelling (25°S 14°E)", -25.0, 14.0, 0.5..=1.0),
        ("North Sea (56°N 3°E)", 56.0, 3.0, 0.5..=1.0),
        ("North Pacific gyre (25°N 150°W)", 25.0, -150.0, 0.0..=0.25),
        ("South Pacific gyre (25°S 120°W)", -25.0, -120.0, 0.0..=0.25),
    ] {
        s.range("oceans", format!("productivity, {name}"), life[at(lat, lon)].unwrap_or(0.0), want, "").gap_if_listed(name, OCEAN_GAPS);
    }
}

const SST_GAPS: &[(&str, &str)] = &[];
const OCEAN_GAPS: &[(&str, &str)] = &[
    ("Arctic September", "1.2 million km² (observed 6): the polar sea's warmest month is 1 °C too warm, over the rule's line; on observed winds the area is right"),
    ("Antarctic September", "just over its range (23 million km², observed 18.5): the sea off Antarctica runs 2–3 °C cold"),
    ("Antarctic February", "11.5 million km² (observed 3): the rule reads the air, which stays cold there while warm water melts the ice from below; ERA-Interim's own temperatures give 11.4"),
    ("Red Sea (20°N 38°E)", "the Red Sea's summers pass the 31 °C that reefs bear"),
    ("Sea of Okhotsk (55°N 150°E)", "the winter air that comes off Siberia is 2 °C too mild to freeze it"),
    ("Baltic (60°N 20°E)", "on the line between seasonal ice and none"),
    ("Bering Sea (58°N 175°W)", "the North Pacific jet, turned up the Alaskan coast and kept off it, runs north into the Bering Sea (0.27 m/s, +0.9 °C), which stays open"),
    ("Maldives (4°N 73°E)", "the atolls are far smaller than a one-degree cell, which averages to deep water"),
];

/// Sea-level pressure recovered from the modelled winds, against ERA5's 1991–2020 seasonal
/// means: the great highs and lows, within 8 hPa.
fn pressure(s: &mut Scorecard, e: &Earth) {
    let land: Vec<bool> = e.elev.iter().map(|&v| v >= 0.0).collect();
    // Northern winter in January: the north at its coldest month, the south at its warmest.
    let season_t =
        |north_cold: bool| -> Vec<f64> { (0..e.t.len()).map(|c| e.t[c] + 0.5 * e.t_range[c] * if (e.grid.center(c as u32).to_lat_lon().lat_deg >= 0.0) == north_cold { -1.0 } else { 1.0 }).collect() };
    for (month, wind, places) in [
        (
            "January",
            &e.p.wind_jan().unwrap().values,
            [
                ("Siberian high (48°N 100°E)", 48.0, 100.0, 1036.0),
                ("Aleutian low (52°N 175°W)", 52.0, -175.0, 1000.0),
                ("Icelandic low (62°N 30°W)", 62.0, -30.0, 998.0),
                ("Azores high (30°N 25°W)", 30.0, -25.0, 1020.0),
                ("Australian heat low (20°S 130°E)", -20.0, 130.0, 1004.0),
                ("South Pacific high (30°S 100°W)", -30.0, -100.0, 1020.0),
            ],
        ),
        (
            "July",
            &e.p.wind_jul().unwrap().values,
            [
                ("Azores–Bermuda high (35°N 40°W)", 35.0, -40.0, 1025.0),
                ("North Pacific high (37°N 150°W)", 37.0, -150.0, 1025.0),
                ("Asian heat low (30°N 65°E)", 30.0, 65.0, 999.0),
                ("South Atlantic high (28°S 10°W)", -28.0, -10.0, 1022.0),
                ("Australian high (30°S 130°E)", -30.0, 130.0, 1022.0),
                ("Antarctic trough (65°S 90°E)", -65.0, 90.0, 987.0),
            ],
        ),
    ] {
        use geoforge_analysis::pressure::{Air, Planet, sea_level_pressure};
        let planet = Planet { radius_km: 6371.0, rotation_h: 23.934, mean_hpa: 1013.25, gravity_m_s2: 9.81 };
        let elevation: Vec<f32> = e.elev.iter().map(|&v| v as f32).collect();
        let p = sea_level_pressure(&e.grid, &planet, &Air { wind, temperature: &season_t(month == "January"), elevation: &elevation, land: &land });
        for (name, lat, lon, want) in places {
            let v = mean(&e.grid, &cells_in(&e.grid, (lat - 3.0)..=(lat + 3.0), lon - 3.0, lon + 3.0), |c| p[c as usize]);
            s.range("pressure", format!("{month} {name}, hPa"), v, (want - 8.0)..=(want + 8.0), "").gap_if_listed(name, PRESSURE_GAPS);
        }
    }
}

const PRESSURE_GAPS: &[(&str, &str)] = &[("Icelandic low (62°N 30°W)", "just under its range (989 hPa, observed 998): the North Atlantic's westerlies blow a little hard")];

const WARM_SOUTH: &str = "storms are born wherever the southern tropics' summer sea passes 26.5 °C, and the wind shear that stops them there is not modelled";
const CYCLONE_GAPS: &[(&str, &str)] = &[("South Atlantic (20°S 25°W)", WARM_SOUTH), ("off Peru (15°S 95°W)", WARM_SOUTH)];

/// Tropical cyclone tracks from the modelled sea temperatures, against IBTrACS: the western
/// Pacific busiest, the Gulf and Caribbean busy, none in the South Atlantic or off Peru.
fn cyclones(s: &mut Scorecard, e: &Earth) {
    let sea: Vec<bool> = e.elev.iter().map(|&v| v < 0.0).collect();
    let (t, r) = (&e.p.temperature().unwrap().values, &e.p.temperature_range().unwrap().values);
    let passes = geoforge_analysis::hazards::cyclones(&e.grid, 6371.0, &sea, t, r);
    for (name, lat, lon, want) in [
        ("Philippine Sea (15°N 130°E)", 15.0, 130.0, 0.3..=5.0),
        ("Gulf of Mexico (25°N 90°W)", 25.0, -90.0, 0.05..=3.0),
        ("Bay of Bengal (15°N 88°E)", 15.0, 88.0, 0.02..=3.0),
        ("South Atlantic (20°S 25°W)", -20.0, -25.0, 0.0..=0.02),
        ("off Peru (15°S 95°W)", -15.0, -95.0, 0.0..=0.02),
        ("equator, mid-Pacific (0° 160°W)", 0.0, -160.0, 0.0..=0.05),
    ] {
        let v = mean(&e.grid, &cells_in(&e.grid, (lat - 2.0)..=(lat + 2.0), lon - 2.0, lon + 2.0), |c| passes[c as usize]);
        s.range("hazards", format!("cyclones a year per 10,000 km², {name}"), v, want, "").gap_if_listed(name, CYCLONE_GAPS);
    }
}

/// The same sites from the storm field the daily weather uses (tracks counted over ten
/// years), and the year's tropical cyclones against ~85 (IBTrACS 1991–2020: 80–90).
fn storm_field(s: &mut Scorecard, e: &Earth) {
    let body = Archetype::Earth.context(Key(1), "Earth");
    let season = geoforge_weather::weather::season_of(None, Key(1), &body, 365.25);
    let atm = geoforge_weather::storms::Atmosphere::read(&e.p, &e.grid, &body, 365.25, season, geoforge_core::seed::Seed(1)).expect("climate");
    let rates = atm.cyclone_rates(10.0);
    for (name, lat, lon, want) in [
        ("Philippine Sea (15°N 130°E)", 15.0, 130.0, 0.3..=5.0),
        ("Gulf of Mexico (25°N 90°W)", 25.0, -90.0, 0.05..=3.0),
        ("Bay of Bengal (15°N 88°E)", 15.0, 88.0, 0.02..=3.0),
        ("South Atlantic (20°S 25°W)", -20.0, -25.0, 0.0..=0.02),
        ("off Peru (15°S 95°W)", -15.0, -95.0, 0.0..=0.02),
        ("equator, mid-Pacific (0° 160°W)", 0.0, -160.0, 0.0..=0.05),
    ] {
        let v = (-1..=1).flat_map(|i| (-1..=1).map(move |j| (lat + 2.0 * f64::from(i), lon + 2.0 * f64::from(j)))).map(|(a, b)| atm.at(&rates, a, b)).sum::<f64>() / 9.0;
        s.range("storms", format!("tropical cyclones passing a year, {name}"), v, want, "").gap_if_listed(name, STORM_GAPS);
    }
    let storms = atm.storms(0.0, 3652.5);
    let tropical = storms.iter().filter(|x| x.kind == geoforge_weather::storms::StormKind::TropicalCyclone).count() as f64 / 10.0;
    s.range("storms", "tropical cyclones a year, world".to_string(), tropical, 50.0..=130.0, "")
        .gap("just over its range (140, observed 85): the southern tropics' summer seas breed storms that wind shear stops in the real ones");
    let lows = storms.iter().filter(|x| x.kind == geoforge_weather::storms::StormKind::Low).count() as f64 / 3652.5;
    s.range("storms", "mid-latitude lows formed a day, world".to_string(), lows, 3.0..=8.0, "");
}

const STORM_GAPS: &[(&str, &str)] = &[("South Atlantic (20°S 25°W)", SOUTH_ATLANTIC), ("off Peru (15°S 95°W)", WARM_SOUTH)];

/// The classifier alone, fed station normals: its own errors, apart from the climate's.
fn classifier(s: &mut Scorecard) {
    let p = BiomesParams::default();
    for st in STATIONS {
        let c = CellClimate { t_mean: st.t, t_range: st.range, precip_mm: st.precip, elevation_m: st.elev_m, lat_deg: st.lat, warm_share: st.warm_share };
        s.one_of("classifier", format!("{} from its normals", st.name), &classify(&c, &p).class().slug, st.biomes).gap_if_listed(st.name, CLASSIFIER_GAPS);
        s.one_of("classifier", format!("{} Köppen from its normals", st.name), koppen_of(st.t, st.range, st.precip, st.warm_share).code(), &[st.koppen]).gap_if_listed(st.name, KOPPEN_CLASSIFIER_GAPS);
    }
}

fn scorecard() -> &'static Scorecard {
    static S: OnceLock<Scorecard> = OnceLock::new();
    S.get_or_init(|| {
        let e = earth();
        crate::known::dump("climate_temperature", e.t.iter().copied());
        crate::known::dump("climate_precipitation", e.precip.iter().copied());
        crate::known::dump("climate_warm_share", e.warm_share.iter().copied());
        crate::known::dump("climate_t_range", e.t_range.iter().copied());
        crate::known::dump("climate_elevation", e.elev.iter().copied());
        crate::known::dump(
            "climate_koppen",
            (0..e.t.len()).map(|c| match e.elev[c] < 0.0 {
                true => -1.0,
                false => Koppen::ALL.iter().position(|&k| k == koppen_of(e.t[c], e.t_range[c], e.precip[c], e.warm_share[c])).unwrap() as f64,
            }),
        );
        crate::known::dump("circulation_sst_anomaly", e.p.sst_anomaly().unwrap().values.iter().map(|&v| f64::from(v)));
        let (jul, jan) = (e.p.wind_jul().unwrap(), e.p.wind_jan().unwrap());
        crate::known::dump("circulation_wind_jul", jul.values.iter().flat_map(|w| [f64::from(w[0]), f64::from(w[1])]));
        crate::known::dump("circulation_wind_jan", jan.values.iter().flat_map(|w| [f64::from(w[0]), f64::from(w[1])]));
        crate::known::dump("circulation_currents", e.p.ocean_currents().unwrap().values.iter().flat_map(|w| [f64::from(w[0]), f64::from(w[1])]));
        let mut s = Scorecard::default();
        winds(&mut s, e);
        ocean(&mut s, e);
        temperature(&mut s, e);
        precipitation(&mut s, e);
        hydrology(&mut s, e);
        biomes(&mut s, e);
        cyclones(&mut s, e);
        storm_field(&mut s, e);
        pressure(&mut s, e);
        oceans(&mut s, e);
        classifier(&mut s);
        s
    })
}

#[test]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-001"))]
fn climate_known_cases() {
    let s = scorecard();
    println!("{}", s.report());
    s.assert_cases("earth_climate");
}

#[test]
#[ignore = "known gaps: run with --ignored"]
#[cfg_attr(any(), bloomery("PIPELINE-GENERATION-KNOWN_CASES-004"))]
fn climate_known_gaps() {
    scorecard().assert_gaps();
}
