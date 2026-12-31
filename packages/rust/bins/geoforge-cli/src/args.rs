//! Command-line argument types for `geoforge`.

use crate::stars;
use crate::world::parse_galaxy;
use clap::{Parser, Subcommand};
use geoforge_galaxy::GalaxyPreset;
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "geoforge",
    version,
    about = "Procedural worlds you can edit at any layer",
    long_about = "Procedural worlds you can edit at any layer.\n\nA world is a directory: a solar system drawn from a galaxy, and its focus body generated layer by layer (tectonics, geology, elevation, circulation, climate, erosion, hydrology, biomes, resources, people, towns, states). Any layer can be exported to images, edited or redrawn, and imported back; downstream layers follow. Places and days can then be asked about: what is there, its weather, its sky.",
    after_help = "Getting started:\n  geoforge new worlds/demo --seed 42        make a world (a system and its most Earth-like body)\n  geoforge generate worlds/demo --render    build every layer, with preview images in the folder it names\n  geoforge show worlds/demo                 the system and the world\n  geoforge place worlds/demo --lat 45 --lon 10     what is at a place\n  geoforge weather worlds/demo --lat 45 --lon 10   two weeks of weather there\n\nEditing:\n  geoforge export worlds/demo rough_elevation      write edit images to the folder it names\n  geoforge import worlds/demo rough_elevation      bring your edit back as a patch\n  geoforge generate worlds/demo                    the layers below follow\n\nRun `geoforge help <command>` for a command's options. Guide: docs/GETTING_STARTED.md"
)]
pub(crate) struct Cli {
    #[command(subcommand)]
    pub(crate) cmd: Cmd,
}

#[derive(Subcommand)]
pub(crate) enum Cmd {
    /// Create a world: a body of a universe, made from the universe's seed and its address.
    ///
    /// By default the universe's default body: in its galaxy most like the Milky Way, the
    /// wet world of a Sun-like star near that galaxy's reference circle. --at makes any other
    /// galaxy's, system's or body's instead; in a directory that already holds the universe it
    /// is added there and becomes the focus. A real body on its own (--archetype) or your own
    /// body file (--body) make a world outside any universe.
    New(New),
    /// Remove universes or worlds: what geoforge made, never files of yours beside it.
    ///
    /// A directory with work of your own in it (edits, painted maps, peoples, stars, a
    /// calendar, changed settings) is left alone unless --edits is given.
    Clear {
        /// The universe (or world) directories.
        #[arg(required = true)]
        dirs: Vec<PathBuf>,
        /// Remove your own work in them too.
        #[arg(long)]
        edits: bool,
    },
    /// The bodies made in a universe's directory, or make one of them its focus.
    Focus {
        /// The universe directory.
        dir: PathBuf,
        /// The body to work on: its address (the universe part may be left out).
        at: Option<String>,
    },
    /// Build every layer that is missing or stale.
    Generate {
        /// The world directory.
        dir: PathBuf,
        /// Rebuild everything.
        #[arg(long)]
        force: bool,
        /// Stop after this layer.
        #[arg(long)]
        until: Option<String>,
        /// Rebuild this layer and everything after it.
        #[arg(long)]
        from: Option<String>,
        /// Also write preview renders to the world's `renders` folder, which is named.
        #[arg(long)]
        render: bool,
    },
    /// Show what generate would do and why.
    Plan {
        /// The world directory.
        dir: PathBuf,
    },
    /// Where every product comes from (generated, patched, authored) and whether it is fresh.
    Status {
        /// The world directory.
        dir: PathBuf,
    },
    /// Write layers as images to edit elsewhere.
    ///
    /// Products become edit views (PNG + world file + sidecar) that GIMP, Krita, QGIS or
    /// Blender open; derived views (koppen, hazards, …) are written as PNG + legend + world
    /// file for reference.
    Export {
        /// The world directory.
        dir: PathBuf,
        /// Product names, layer names, view names, or "all".
        what: Vec<String>,
        /// Where to write (a folder, or a file for single outputs).
        #[arg(long)]
        to: Option<PathBuf>,
        /// Write rasters this many times the grid's size (each cell repeated), for detail.
        #[arg(long, default_value_t = 1)]
        scale: u32,
        /// Also write polar cap views (PRODUCT.north.png, .south.png) for painting the
        /// poles without the map's stretching.
        #[arg(long)]
        caps: bool,
    },
    /// Bring an edited image back.
    ///
    /// By default the edit becomes a patch on the generated product (only what you changed,
    /// kept when the layer regenerates); with --authored it replaces the product.
    Import {
        /// The world directory.
        dir: PathBuf,
        /// The product (run `geoforge export --help` for names).
        product: String,
        /// Folder holding the edited views (default: the world's edit folder).
        #[arg(long)]
        from: Option<PathBuf>,
        /// Replace the product with your data instead of patching it.
        #[arg(long)]
        authored: bool,
    },
    /// Discard a product's edits; it is generated again.
    Reset {
        /// The world directory.
        dir: PathBuf,
        /// The product (see `export` for names).
        product: String,
    },
    /// Write preview images of products and derived views.
    Render {
        /// The world directory.
        dir: PathBuf,
        /// Product names, layer names, view names, or "all" (the default).
        what: Vec<String>,
        /// Where to write (a folder, or a file for single outputs).
        #[arg(long)]
        to: Option<PathBuf>,
    },
    /// Describe the system and the focus: stars, planets, air, water, field, tides, calendar.
    Show {
        /// The world directory.
        dir: PathBuf,
    },
    /// What is at a place: climate, soil, deposits and hazards.
    ///
    /// Climate, soil and timber at the centre; the deposits likely within reach (and how many
    /// a local map holds); and each hazard's yearly rate and chance over a stretch of days.
    Place {
        /// The world directory.
        dir: PathBuf,
        /// Latitude, degrees (south negative).
        #[arg(long, allow_hyphen_values = true)]
        lat: f64,
        /// Longitude, degrees (west negative).
        #[arg(long, allow_hyphen_values = true)]
        lon: f64,
        /// Radius of the area, km.
        #[arg(long, default_value_t = 100.0)]
        radius_km: f64,
        /// The stretch of days: from this day (Earth days from the present), for this many
        /// (default: one of the world's years).
        #[arg(long, default_value_t = 0.0)]
        from_day: f64,
        /// How many days.
        #[arg(long)]
        days: Option<f64>,
        /// Print JSON instead.
        #[arg(long)]
        json: bool,
    },
    /// Map the country about a place: ground, streams, fields, villages, mines and lanes.
    ///
    /// Writes a page to look at (map.html), pictures, heights and GeoJSON. Nothing is kept in the
    /// world: the same place gives the same map, and follows what is painted.
    Local {
        /// The world directory.
        dir: PathBuf,
        /// Latitude, degrees (south negative).
        #[arg(long, allow_hyphen_values = true)]
        lat: f64,
        /// Longitude, degrees (west negative).
        #[arg(long, allow_hyphen_values = true)]
        lon: f64,
        /// How far across the map is, km.
        #[arg(long, default_value_t = 80.0)]
        km: f64,
        /// How wide one of its cells is, km.
        #[arg(long, default_value_t = 0.2)]
        cell: f64,
        /// Where to write it (default: in the world's renders).
        #[arg(long)]
        to: Option<PathBuf>,
    },
    /// Where every star, planet and moon is on a day.
    ///
    /// Days are Earth days from the present; also the focus's date on its own calendar and
    /// how lit its moons are.
    Positions {
        /// The world directory.
        dir: PathBuf,
        /// Earth days from the present (the focus's northern spring equinox).
        #[arg(long, default_value_t = 0.0)]
        day: f64,
        /// Also write them as JSON.
        #[arg(long)]
        to: Option<PathBuf>,
    },
    /// The night sky on a day: stars, planets, moons and the year's eclipses.
    ///
    /// With --to, also a star chart (sky.png) and a catalogue of every naked-eye star
    /// (sky.json).
    Sky {
        /// The world directory.
        dir: PathBuf,
        /// Earth days from the present (the focus's northern spring equinox).
        #[arg(long, default_value_t = 0.0)]
        day: f64,
        /// Where to write (a folder, or a file for single outputs).
        #[arg(long)]
        to: Option<PathBuf>,
        /// Chart width in pixels (half as tall).
        #[arg(long, default_value_t = 2048)]
        width: u32,
    },
    /// Day-by-day weather at a place.
    ///
    /// Drawn from its climate, the season of the date and the storms passing; with the day's
    /// phenomena (thunderstorms, tornadoes, quakes, auroras, …). The same every time for the
    /// same date. Days are Earth days from the present.
    Weather {
        /// The world directory.
        dir: PathBuf,
        /// Latitude, degrees (south negative).
        #[arg(long, allow_hyphen_values = true)]
        lat: f64,
        /// Longitude, degrees (west negative).
        #[arg(long, allow_hyphen_values = true)]
        lon: f64,
        /// Earth days from the present (the focus's northern spring equinox).
        #[arg(long, default_value_t = 0.0)]
        day: f64,
        /// How many days (local days on a world with days).
        #[arg(long, default_value_t = 14)]
        days: usize,
        /// Print JSON instead of a table.
        #[arg(long)]
        json: bool,
    },
    /// A place's year day by day: sunrise and sunset, the moons, the weather and the day's
    /// events; then the year's months of rain, drought index (SPI-3) and soil water, and the
    /// place's droughts over 30 years.
    Almanac {
        /// The world directory.
        dir: PathBuf,
        /// Latitude, degrees (south negative).
        #[arg(long, allow_hyphen_values = true)]
        lat: f64,
        /// Longitude, degrees (west negative).
        #[arg(long, allow_hyphen_values = true)]
        lon: f64,
        /// The local year (0 the present one).
        #[arg(long, default_value_t = 0, allow_hyphen_values = true)]
        year: i64,
        /// The calendar dates are shown in: `world` (its own `calendar.json`, else
        /// twelfths), `twelfths`, `lunar` (the heaviest moon) or `lunar:<moon>`.
        #[arg(long, default_value = "world")]
        calendar: geoforge_ephemeris::calendar::Choice,
        /// Print JSON instead.
        #[arg(long)]
        json: bool,
    },
    /// The weather map of a day: isobars, fronts, rain and storm centres.
    WeatherMap {
        /// The world directory.
        dir: PathBuf,
        /// Earth days from the present (the focus's northern spring equinox).
        #[arg(long, default_value_t = 0.0)]
        day: f64,
        /// Where to write (a folder, or a file for single outputs).
        #[arg(long)]
        to: Option<PathBuf>,
        /// Image width in pixels.
        #[arg(long, default_value_t = 1440)]
        width: u32,
    },
    /// Try the naming styles: a few names in each, or in one, given by its name or its text.
    Names {
        /// A style (`norse`), `invented` for one drawn from the seed, or a style's own text.
        style: Option<String>,
        #[arg(long, default_value_t = 1)]
        seed: u64,
        #[arg(long, default_value_t = 8)]
        count: u64,
    },
    /// Print the seed a product is generated from.
    Seed {
        /// The world directory.
        dir: PathBuf,
        /// The product (run `geoforge export --help` for names).
        product: String,
        /// Owner key (defaults to the focus body).
        #[arg(long)]
        owner: Option<u64>,
    },
    /// Summary statistics of the products, with Earth's for comparison.
    Stats {
        /// The world directory.
        dir: PathBuf,
    },
    /// The A/B page: every product an observed world holds as authored data, beside the same
    /// product in each model world, with one renderer and key and the numbers between them.
    Compare {
        /// The observed world (its authored products are the observations).
        real: PathBuf,
        /// The model worlds.
        #[arg(required = true)]
        models: Vec<PathBuf>,
        /// A label for each model, in order; default its folder's name.
        #[arg(long = "label")]
        labels: Vec<String>,
        /// A place or box whose values are listed, "name:lat,lon" or
        /// "name:lat0..lat1,lon0..lon1" (repeat for more).
        #[arg(long = "probe")]
        probes: Vec<String>,
        /// Where an observed product came from, "product=text" (repeat for more), for its
        /// caption.
        #[arg(long = "source")]
        sources: Vec<String>,
        /// Folder to write (index.html and img/); default REAL/compare.
        #[arg(long)]
        to: Option<PathBuf>,
        /// Width of the maps, px.
        #[arg(long, default_value_t = 1200)]
        width: u32,
    },
    /// A report page to take the world's pulse: every map with its key, the numbers against
    /// Earth's, places and their weather, the weather map and the night sky.
    Report {
        /// The world directory.
        dir: PathBuf,
        /// Folder to write (index.html and img/); default the world's `report`, which is named.
        #[arg(long)]
        to: Option<PathBuf>,
        /// Width of the maps, px.
        #[arg(long, default_value_t = 1200)]
        width: u32,
        /// Every map (hazards, seasons, soils, resources) and the system's bodies, not only
        /// the main maps.
        #[arg(long)]
        full: bool,
    },
    /// Edit the galaxy's stars around the world: add one, move, change or remove one, add a
    /// cluster. Positions are in the focus's sky (RA and Dec in degrees, distance in light
    /// years); stars by identity (from `stars near` or `stars export`) or name.
    Star {
        #[command(subcommand)]
        action: StarCmd,
    },
    /// The stars around the world: the nearest of every brightness, or the sky's to a
    /// magnitude written out to edit in a spreadsheet and read back.
    Stars {
        #[command(subcommand)]
        action: StarsCmd,
    },
    /// The world's own constellations, drawn on its sky chart.
    Constellation {
        #[command(subcommand)]
        action: ConstellationCmd,
    },
    /// The galaxies around the world's own: its place in the universe, its satellites and
    /// neighbours, nearest first.
    Universe {
        dir: PathBuf,
        /// How far to look, Mpc.
        #[arg(long, default_value_t = 5.0)]
        radius_mpc: f64,
        /// Only galaxies brighter than this (apparent V from the home galaxy's centre).
        #[arg(long, default_value_t = 12.0)]
        limit: f64,
    },
    /// Go to a star of this world's sky: its system's most Earth-like body, made in the same
    /// universe (and made its focus). A world on its own makes a new one in --to, its galaxy
    /// and star edits carried over.
    Visit {
        /// The world whose sky holds the star.
        dir: PathBuf,
        /// The star: its identity or name.
        star: String,
        /// For a world on its own: the new world's directory.
        #[arg(long)]
        to: Option<PathBuf>,
    },
    /// Draw many systems from a galaxy and count them.
    ///
    /// Kinds of star, planets and wet worlds, with example seeds of each for `new`.
    Census {
        /// The galaxy (as for `new`): milky-way, sa … sd, sba … sbd, lenticular, elliptical,
        /// dwarf-spheroidal, dwarf, starburst.
        #[arg(long, default_value = "milky-way", value_parser = parse_galaxy)]
        galaxy: GalaxyPreset,
        /// How many seeds, and the first.
        #[arg(long, default_value_t = 10_000)]
        count: u64,
        /// First seed to sample.
        #[arg(long, default_value_t = 0)]
        from: u64,
    },
}

#[derive(Subcommand)]
pub(crate) enum StarCmd {
    /// Add a star.
    Add {
        dir: PathBuf,
        #[command(flatten)]
        star: stars::NewStar,
    },
    /// Move a star (any of RA, Dec, distance).
    Move {
        dir: PathBuf,
        star: String,
        #[arg(long, allow_hyphen_values = true)]
        ra: Option<f64>,
        #[arg(long, allow_hyphen_values = true)]
        dec: Option<f64>,
        #[arg(long)]
        distance_ly: Option<f64>,
    },
    /// Rename a star or make it something else.
    Change {
        dir: PathBuf,
        star: String,
        #[arg(long)]
        name: Option<String>,
        #[arg(long)]
        mass: Option<f64>,
        #[arg(long)]
        age_gyr: Option<f64>,
        #[arg(long, allow_hyphen_values = true)]
        feh: Option<f64>,
    },
    /// Take a star away.
    Remove { dir: PathBuf, star: String },
    /// Add a cluster of stars born together.
    Cluster {
        dir: PathBuf,
        #[command(flatten)]
        cluster: stars::NewCluster,
    },
}

impl StarCmd {
    pub(crate) fn run(self) -> crate::R<()> {
        match self {
            Self::Add { dir, star } => stars::add(&dir, &star),
            Self::Move { dir, star, ra, dec, distance_ly } => stars::move_star(&dir, &star, ra, dec, distance_ly),
            Self::Change { dir, star, name, mass, age_gyr, feh } => stars::change(&dir, &star, name, mass, age_gyr, feh),
            Self::Remove { dir, star } => stars::remove(&dir, &star),
            Self::Cluster { dir, cluster } => stars::cluster(&dir, &cluster),
        }
    }
}

#[derive(Subcommand)]
pub(crate) enum StarsCmd {
    /// The systems within a distance, nearest first, faint ones and all.
    Near {
        dir: PathBuf,
        #[arg(long, default_value_t = 20.0)]
        radius_ly: f64,
    },
    /// Write the sky's stars to a magnitude (CSV, or JSON for a .json file).
    Export {
        dir: PathBuf,
        #[arg(long)]
        to: PathBuf,
        #[arg(long, default_value_t = 6.5)]
        limit: f64,
    },
    /// Read an edited export back: changed rows become changes, rows without an identity
    /// added stars.
    Import { dir: PathBuf, from: PathBuf },
}

#[derive(Subcommand)]
pub(crate) enum ConstellationCmd {
    /// Add (or replace) a constellation from lines between stars, each `A-B` (identities or
    /// names).
    Add {
        dir: PathBuf,
        name: String,
        #[arg(long = "line", required = true)]
        lines: Vec<String>,
    },
    Remove {
        dir: PathBuf,
        name: String,
    },
    List {
        dir: PathBuf,
    },
    /// Save the figures drawn from the brightest stars as the world's own, to rename or
    /// edit (the sky chart draws them anyway while the world has none).
    Auto {
        dir: PathBuf,
        /// Replace the world's own constellations.
        #[arg(long)]
        replace: bool,
    },
}

impl ConstellationCmd {
    pub(crate) fn run(self) -> crate::R<()> {
        match self {
            Self::Add { dir, name, lines } => stars::constellation_add(&dir, &name, &lines),
            Self::Remove { dir, name } => stars::constellation_remove(&dir, &name),
            Self::List { dir } => stars::constellation_list(&dir),
            Self::Auto { dir, replace } => stars::constellation_auto(&dir, replace),
        }
    }
}

/// What `new` makes, and where.
#[derive(clap::Args)]
pub struct New {
    /// The universe (or world) directory.
    pub dir: PathBuf,
    /// The universe's seed: the same seed makes the same universe.
    #[arg(long, default_value_t = 42, value_parser = clap::value_parser!(u64).range(..=i64::MAX as u64))]
    pub seed: u64,
    /// Where in the universe: an address, e.g. `42/h6:0,0,-1:17.0/f12:3,-4,0:5/4`, or
    /// `real` for the real universe (the Earth). A galaxy is taken to its default star, a
    /// system to its most Earth-like body. In a universe's directory the universe part may
    /// be left out.
    #[arg(long, conflicts_with_all = ["body", "archetype"])]
    pub at: Option<String>,
    /// Grid width in cells (height is half).
    #[arg(long, default_value_t = 2048, default_value_if("quick", "true", "512"))]
    pub width: u32,
    /// For a quick look, under half a minute and not three and a half: a world 512 cells
    /// wide unless --width is given, its climate on a coarser grid. Lands and climates are the
    /// full world's; peoples and towns are not.
    #[arg(long)]
    pub quick: bool,
    /// A body file (TOML or JSON BodyContext) instead of a generated system.
    #[arg(long)]
    pub body: Option<PathBuf>,
    /// Start from a real body instead of a generated system: earth, mars, venus, mercury,
    /// moon, titan, europa, gas_giant, ice_giant.
    #[arg(long, conflicts_with = "body")]
    pub archetype: Option<geoforge_body::Archetype>,
    /// Focus on another body of the system: its name (see `show`), or "BELT #N" (a belt and the number of one of its members)
    /// for a belt's n-th largest member.
    #[arg(long, conflicts_with_all = ["body", "archetype"])]
    pub focus: Option<String>,
    /// From scratch: first clear away the universe or world the directory holds. One with
    /// work of your own in it is left alone (see `clear`).
    #[arg(long)]
    pub fresh: bool,
}
