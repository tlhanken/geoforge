//! The maps of a world as a menu: under what a person looks for, the ones looked at most
//! first, each by a short name. (The report page tells them in the order they are made.)

/// A map in the menu.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Item<'a> {
    pub name: &'a str,
    pub label: &'a str,
    pub group: &'static str,
}

/// Each heading, and its maps by name with their labels.
const MENU: &str = "\
Overview: appearance = True colour | elevation = Elevation | koppen = Climate types (Köppen) | biome = Biomes | population = Population | plates = Tectonic plates | cloud_bands = Cloud bands
Land and rivers: relief = Relief | passes = Mountain passes | features = Seas, lands and mountains by name | rivers = Rivers | watersheds = River basins | lakes = Lakes | dunes = Sand seas | rough_elevation = Elevation before erosion
Climate: temperature = Temperature, yearly mean | temperature_range = Temperature, summer to winter | precipitation = Rain and snow, yearly | precipitation_warm_share = Rain, share in the warm half | wind_jan = Winds, January | wind_jul = Winds, July | pressure_jan = Air pressure, January | pressure_jul = Air pressure, July | zonal_wind = Winds by latitude
Oceans: ocean_currents = Currents | sst_anomaly = Warm and cold seas | sea_ice = Sea ice | tides = Tides | productivity = Life in the sea | reefs = Coral reefs
Soils, plants and animals: soil = Soil groups | fertility = Soil fertility | timber = Timber | creatures = Animals
People: settlements = Cities and towns | roads = Trade routes | states = States | cultures = Cultures | ways = Ways of life | mixing = Mixed peoples | ancestry = Mixed descent | herding = Herders' summer and winter | faiths = Faiths | landmarks = Forts and holy places | technology = Technology | settled_years = Years settled
Metals: iron = Iron | copper = Copper | tin = Tin | lead_zinc_silver = Lead, zinc and silver | gold = Gold | nickel_chromium_platinum = Nickel, chromium and platinum | aluminium = Aluminium | rare_earths = Rare earths | lithium = Lithium | uranium = Uranium
Fuels, minerals and stone: coal = Coal | petroleum = Oil and gas | peat = Peat | salt = Salt | toolstone = Flint, chert and obsidian | gemstones = Gemstones | diamonds = Diamonds | sulfur = Sulfur | saltpeter = Saltpeter | phosphate = Phosphate | potash = Potash
Dangers and storms: earthquakes = Earthquakes | volcanoes = Volcanic eruptions | tsunamis = Tsunamis | landslides = Landslides | floods = River floods | wildfire = Wildfires | cyclones = Tropical cyclones | tornadoes = Tornadoes | lightning = Lightning | blizzards = Blizzards | dust_storms = Dust storms | fog = Fog | auroras = Auroras
Rocks: lithology = Surface rock | rock_age = Age of the rock | provinces = Geologic provinces | blocks = Old blocks (cratons and terranes) | past_events = The world's past
Plates and the deep Earth: crust_type = Continental and oceanic crust | crust_age = Age of the ocean floor | crust_thickness = Crust thickness | stretching = Stretching by rifts | boundary_age = Age of the plate edges | drift_past = The plates' past | thermotectonic_age = When last heated or reworked | plumes = Mantle plumes | upwellings = Mantle upwellings
";

/// Every map the menu has, in its order.
pub fn listed<'a>() -> impl Iterator<Item = Item<'a>> {
    let headings = MENU.lines().filter_map(|l| l.split_once(": "));
    headings.flat_map(|(group, maps)| maps.split(" | ").filter_map(|m| m.split_once(" = ")).map(move |(name, label)| Item { name, label, group }))
}

/// `names` in the menu's order; one it does not have comes last, under its own name.
#[must_use]
pub fn menu<'a>(names: &[&'a str]) -> Vec<Item<'a>> {
    let unlisted = names.iter().filter(|n| listed().all(|i| i.name != **n)).map(|&name| Item { name, label: name, group: "Other" });
    listed().filter(|i| names.contains(&i.name)).chain(unlisted).collect()
}
