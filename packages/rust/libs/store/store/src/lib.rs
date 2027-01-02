//! The universe and world directories. Your sources and edits are kept; generated products
//! are a cache that can always be rebuilt.
//!
//! A universe directory holds what of a universe has been looked at or edited; everything
//! else regenerates from its seed. Each body made there is a world, at its address:
//!
//! ```text
//! universe/
//!   universe.json                    the universe (its seed, or real) and the focus body
//!   galaxies/<galaxy>/
//!     galaxy.json                    the galaxy's model, if edited (else generated)
//!     stars.json                     edits over its generated stars
//!   bodies/<galaxy>/<star>/<body>/   a world (below), one per body made
//! ```
//!
//! A world (on its own, or a body of a universe):
//!
//! ```text
//! world/
//!   world.toml                       manifest: seed, grid, focus, address, sources, provenance
//!   system.json                      the solar system (absent for a hand-written body)
//!   bodies/<body>/
//!     body.json                      BodyContext (the handoff to the surface pipeline)
//!     products/<product>.json|.bin   canonical stored products
//!     edits/<product>.*              authored data and patches (never auto-overwritten)
//!   galaxy/                          a world on its own: its galaxy.json and stars.json
//!   cache/baselines/                 last edit-view export of each product (for diffs)
//! ```

pub mod cache;
pub mod codec;
pub mod edit;
pub mod polar;
pub mod report;
pub mod universe;

pub use universe::{UniverseDir, UniverseDoc, slug};
use universe::{galaxy_dir_in, read_json, universe_above, write_json};

use geoforge_body::{BodyContext, SolarSystem};
use geoforge_core::address::Address;
use geoforge_core::grid::GridSpec;
use geoforge_core::key::Key;
use geoforge_core::product::{Hash, ProductId, Source};
use geoforge_core::seed::Seed;
use geoforge_products::ProductData;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

#[derive(Debug, thiserror::Error)]
pub enum StoreError {
    #[error("io: {0}")]
    Io(#[from] std::io::Error),
    #[error("json: {0}")]
    Json(#[from] serde_json::Error),
    #[error("toml: {0}")]
    TomlDe(#[from] toml::de::Error),
    #[error("toml: {0}")]
    TomlSer(#[from] toml::ser::Error),
    #[error("image: {0}")]
    Image(#[from] image::ImageError),
    #[error("{0}")]
    Core(#[from] geoforge_core::Error),
    #[error("{0}")]
    Invalid(String),
}

pub type Result<T> = std::result::Result<T, StoreError>;

/// In a galaxy's directory: its model and the edits over its stars.
pub const GALAXY_MODEL: &str = "galaxy.json";
pub const STAR_EDITS: &str = "stars.json";
pub const CONSTELLATIONS: &str = "constellations.json";
pub const UNIVERSE: &str = "universe.json";
/// In a universe directory: its fictional materials, written by hand.
pub const EXOTICS: &str = "exotics.toml";
/// In a universe directory (or that of a world on its own): files of animals added to Earth's.
pub const CREATURES: &str = "creatures";
/// In a universe directory (or that of a world on its own): files of kinds of people beside humans.
pub const PEOPLES: &str = "peoples";
/// What a new universe's first one says: how to write one, with an example left off.
const PEOPLES_TEMPLATE: &str = r##"# Kinds of people of this universe, beside its humans. Every .toml file in this folder is read,
# by name. docs/PEOPLES.md tells every line. Remove the '#' marks to try this one, and generate.
#
# [[people]]
# id = "dwarf"
# homelands = 2                    # how many a world gets
# namers = ["delver"]              # how their names sound: `geoforge names` shows every style
# living = "farming"               # or herding, or hunting
# relief_m = { from = 500, to = 9000 }   # their own land: mountains
# feeds = 4                        # people per km2 there, whatever the soil
# way = "Deep holds"               # their way of life, by any name
"##;
/// What a new universe's first one says: how to write one, with an example left off.
const CREATURES_TEMPLATE: &str = r##"# Animals of this universe, added to Earth's. Every .toml file in this folder is read, by name.
# A kind with the id of one there is changes only what it says; `like` starts a new one as another
# is. docs/CREATURES.md tells every line. Remove the '#' marks to try this one, and generate.
#
# [[kind]]
# id = "frost-wyrm"
# like = "polar-bear"
# name = "Frost wyrm"
# plural = "frost wyrms"
# group = "monster"                # what it is listed with
# niche = "wyrm"                   # of those that share one, each place has only one
# moves = "flies"
# weight_kg = 2500
# lives = { ice_sheet = "rare", tundra = "rare", alpine = "uncommon" }
# coldest_month_c = { from = -60, to = -5 }
# people_per_km2 = 4               # more people than this drive it out
# roams = { how = "territory", km = 150 }
"##;
/// What a new universe's `exotics.toml` says: how to write one, with an example left off.
const EXOTICS_TEMPLATE: &str = r##"# Fictional materials of this universe. They appear only as deposits and markers, flagged
# fictional, and change nothing else that is made. Each is drawn from its own stream (keyed
# by its name), so adding or editing one moves no other. Remove the '#' marks to try this one.
#
# [[material]]
# name = "Xylarium"
# note = "a metastable superheavy alloy"
# colour = "#7fffd4"
#
# [[material.found]]
# in = "asteroid"             # asteroid | world | nebula
# kinds = ["M"]               # asteroid: S C M V P D icy; world: rocky icy ocean giant small;
#                             # nebula: emission reflection dark planetary supernova_remnant
# stars = ["neutron_star"]    # only round these stars (main_sequence, subgiant, giant,
#                             # supergiant, white_dwarf, neutron_star, black_hole, brown_dwarf)
# chance = 0.002              # per asteroid, world or nebula of those kinds
"##;

/// `world.toml`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Manifest {
    pub schema_version: u32,
    pub code_version: String,
    pub root_seed: Seed,
    /// Key and name of the body whose surface this world builds.
    pub focus: Key,
    pub focus_name: String,
    pub grid: GridSpec,
    /// Layer parameters by layer name (defaults are written out so they can be edited).
    #[serde(default)]
    pub params: BTreeMap<String, serde_json::Value>,
    /// Sources by product name; a product not listed is generated.
    #[serde(default)]
    pub sources: BTreeMap<String, Source>,
    /// For each stored product, the hash of everything it was built from.
    #[serde(default)]
    pub provenance: BTreeMap<String, Hash>,
    /// Layers that do not apply to the focus body, with the reason.
    #[serde(default)]
    pub not_applicable: BTreeMap<String, String>,
    /// Where the focus body is in its universe; `None` for a world on its own.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub address: Option<Address>,
    /// The hash of the `params` the world was made with, by which changed ones are told.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub made_with: Option<Hash>,
}

impl Manifest {
    /// The hash of the parameters as they are now.
    #[must_use]
    pub fn settings_hash(&self) -> Hash {
        hash_parts(&[b"params", serde_json::to_string(&self.params).unwrap_or_default().as_bytes()])
    }

    #[must_use]
    pub fn source(&self, p: ProductId) -> Source {
        self.sources.get(p.name()).cloned().unwrap_or_else(Source::generate)
    }
}

/// An open world directory.
#[derive(Debug, Clone)]
pub struct World {
    pub root: PathBuf,
    pub manifest: Manifest,
    /// The universe directory it is a body of, if any.
    pub universe: Option<PathBuf>,
}

/// A world's body, grid and stored products, loaded once for a command.
pub struct Snapshot {
    pub body: BodyContext,
    pub grid: geoforge_core::grid::AnyGrid,
    pub products: geoforge_products::Products,
}

/// blake3 of arbitrary parts, as a [`Hash`](struct@Hash).
#[must_use]
pub fn hash_parts(parts: &[&[u8]]) -> Hash {
    let mut h = blake3::Hasher::new();
    for p in parts {
        h.update(&(p.len() as u64).to_le_bytes());
        h.update(p);
    }
    Hash(*h.finalize().as_bytes())
}

impl World {
    /// Create a new world directory.
    ///
    /// # Errors
    /// If the directory already holds a world, or on IO errors.
    pub fn create(root: &Path, mut manifest: Manifest, system: Option<&SolarSystem>, body: &BodyContext) -> Result<Self> {
        if root.join("world.toml").exists() {
            return Err(StoreError::Invalid(format!("{} already holds a world", root.display())));
        }
        std::fs::create_dir_all(root)?;
        let universe = manifest.address.and_then(|_| universe_above(root));
        manifest.made_with = Some(manifest.settings_hash());
        let w = Self { root: root.to_path_buf(), manifest, universe };
        if let Some(s) = system {
            geoforge_files::write_whole(&w.root.join("system.json"), serde_json::to_string_pretty(s)?)?;
        }
        std::fs::create_dir_all(w.body_dir().join("products"))?;
        std::fs::create_dir_all(w.body_dir().join("edits"))?;
        w.save_body(body)?;
        w.save_manifest()?;
        Ok(w)
    }

    /// The files of `folder` ([`CREATURES`] or [`PEOPLES`]) that add to this world, by name, with what they say.
    ///
    /// # Errors
    /// On unreadable files.
    pub fn added_files(&self, folder: &str) -> Result<Vec<(String, String)>> {
        let dir = self.universe.as_ref().unwrap_or(&self.root).join(folder);
        if !dir.is_dir() {
            return Ok(Vec::new());
        }
        let mut files: Vec<PathBuf> = std::fs::read_dir(&dir)?.map(|e| e.map(|e| e.path())).collect::<std::io::Result<_>>()?;
        files.retain(|f| f.extension().is_some_and(|e| e == "toml"));
        files.sort();
        files.iter().map(|f| Ok((format!("{folder}/{}", f.file_name().unwrap_or_default().to_string_lossy()), std::fs::read_to_string(f)?))).collect()
    }

    /// The world at `root`; at a universe directory, its focus body's.
    ///
    /// # Errors
    /// If there is no world at `root` or its manifest is invalid.
    pub fn open(root: &Path) -> Result<Self> {
        if !root.join("world.toml").exists() && UniverseDir::is_at(root) {
            let u = UniverseDir::open(root)?;
            let focus = u.doc.focus.ok_or_else(|| StoreError::Invalid(format!("the universe at {} has no body yet: geoforge new {} --at <address>", root.display(), root.display())))?;
            return Self::open(&u.body_root(&focus));
        }
        let text = std::fs::read_to_string(root.join("world.toml")).map_err(|e| StoreError::Invalid(format!("no world at {}: {e}", root.display())))?;
        let manifest: Manifest = toml::from_str(&text)?;
        if manifest.schema_version != geoforge_core::SCHEMA_VERSION {
            return Err(StoreError::Invalid(format!("world schema {} but this build reads {}", manifest.schema_version, geoforge_core::SCHEMA_VERSION)));
        }
        let universe = manifest.address.and_then(|_| universe_above(root));
        Ok(Self { root: root.to_path_buf(), manifest, universe })
    }

    /// # Errors
    /// On IO errors.
    pub fn save_manifest(&self) -> Result<()> {
        geoforge_files::write_whole(&self.root.join("world.toml"), toml::to_string_pretty(&self.manifest)?)?;
        Ok(())
    }

    #[must_use]
    pub fn body_dir(&self) -> PathBuf {
        self.root.join("bodies").join(slug(&self.manifest.focus_name))
    }
    #[must_use]
    pub fn products_dir(&self) -> PathBuf {
        self.body_dir().join("products")
    }
    #[must_use]
    pub fn edits_dir(&self) -> PathBuf {
        self.body_dir().join("edits")
    }
    #[must_use]
    pub fn baseline_dir(&self) -> PathBuf {
        self.root.join("cache").join("baselines")
    }

    /// # Errors
    /// On IO or parse errors.
    pub fn load_body(&self) -> Result<BodyContext> {
        Ok(serde_json::from_str(&std::fs::read_to_string(self.body_dir().join("body.json"))?)?)
    }
    /// # Errors
    /// On IO errors.
    pub fn save_body(&self, b: &BodyContext) -> Result<()> {
        std::fs::create_dir_all(self.body_dir())?;
        geoforge_files::write_whole(&self.body_dir().join("body.json"), serde_json::to_string_pretty(b)?)?;
        Ok(())
    }
    /// The world's galaxy documents: the galaxy model (`galaxy.json`, if edited or the world
    /// has its own) and the edits over its stars (`stars.json`). A body of a universe shares
    /// its galaxy's with every other body there.
    #[must_use]
    pub fn galaxy_dir(&self) -> PathBuf {
        match (&self.universe, self.manifest.address) {
            (Some(u), Some(a)) => galaxy_dir_in(u, &a),
            _ => self.root.join("galaxy"),
        }
    }

    /// The galaxy model the world keeps, if any (else its galaxy's is generated).
    ///
    /// # Errors
    /// On IO or parse errors.
    pub fn load_galaxy_model<T: serde::de::DeserializeOwned>(&self) -> Result<Option<T>> {
        read_json(&self.galaxy_dir().join(GALAXY_MODEL))
    }

    /// # Errors
    /// On IO errors.
    pub fn save_galaxy_model<T: Serialize>(&self, model: &T) -> Result<()> {
        write_json(&self.galaxy_dir().join(GALAXY_MODEL), model)
    }

    /// A JSON document at `rel` under the world, if it exists.
    ///
    /// # Errors
    /// On IO or parse errors (a missing file is `Ok(None)`).
    pub fn load_doc<T: serde::de::DeserializeOwned>(&self, rel: &str) -> Result<Option<T>> {
        read_json(&self.root.join(rel))
    }

    /// Write `doc` as JSON at `rel` under the world.
    ///
    /// # Errors
    /// On IO errors.
    pub fn save_doc<T: Serialize>(&self, rel: &str, doc: &T) -> Result<()> {
        write_json(&self.root.join(rel), doc)
    }

    /// The edits over the galaxy's generated stars (none if the world has made none).
    ///
    /// # Errors
    /// On IO or parse errors.
    pub fn load_star_edits(&self) -> Result<geoforge_core::galactic::StarEdits> {
        Ok(read_json(&self.galaxy_dir().join(STAR_EDITS))?.unwrap_or_default())
    }

    /// # Errors
    /// On IO errors.
    pub fn save_star_edits(&self, edits: &geoforge_core::galactic::StarEdits) -> Result<()> {
        write_json(&self.galaxy_dir().join(STAR_EDITS), edits)
    }

    /// The constellations the focus's sky is drawn with.
    ///
    /// # Errors
    /// On IO or parse errors.
    pub fn load_constellations(&self) -> Result<Vec<geoforge_core::galactic::Constellation>> {
        Ok(self.load_doc(CONSTELLATIONS)?.unwrap_or_default())
    }

    /// # Errors
    /// On IO errors.
    pub fn save_constellations(&self, c: &[geoforge_core::galactic::Constellation]) -> Result<()> {
        self.save_doc(CONSTELLATIONS, &c)
    }

    /// The focus world's own calendar (`calendar.json` beside its `body.json`), if it has one.
    ///
    /// # Errors
    /// On IO or parse errors (a missing file is `Ok(None)`).
    pub fn load_calendar(&self) -> Result<Option<geoforge_physics::time::CalendarDef>> {
        let p = self.body_dir().join("calendar.json");
        if !p.exists() {
            return Ok(None);
        }
        Ok(Some(serde_json::from_str(&std::fs::read_to_string(p)?)?))
    }
    /// # Errors
    /// On parse errors (a missing file is `Ok(None)`).
    pub fn load_system(&self) -> Result<Option<SolarSystem>> {
        let p = self.root.join("system.json");
        if !p.exists() {
            return Ok(None);
        }
        Ok(Some(serde_json::from_str(&std::fs::read_to_string(p)?)?))
    }

    /// A short name for the stored layers as they are now: hashes provenance, sources, settings,
    /// layers that do not apply, and validated patch file bytes.
    #[must_use]
    pub fn stamp(&self) -> String {
        let m = &self.manifest;
        let text = serde_json::to_string(&(&m.provenance, &m.sources, &m.not_applicable, &m.params)).unwrap_or_default();
        let patches: Vec<(&[u8], Vec<u8>)> = m.sources.iter().filter_map(|(k, s)| self.patch_bytes(s).map(|b| (k.as_bytes(), b))).collect();
        let mut slices = vec![text.as_bytes()];
        patches.iter().for_each(|(k, b)| slices.extend([*k, b.as_slice()]));
        hash_parts(&slices).to_string().chars().take(16).collect()
    }

    fn patch_bytes(&self, src: &geoforge_core::product::Source) -> Option<Vec<u8>> {
        let geoforge_core::product::Source::Patched { patch, .. } = src else { return None };
        let p = std::path::Path::new(patch);
        p.components().all(|c| matches!(c, std::path::Component::Normal(_))).then(|| std::fs::read(self.body_dir().join(p)).ok()).flatten()
    }

    /// Is a product stored?
    #[must_use]
    pub fn has_product(&self, p: ProductId) -> bool {
        self.products_dir().join(format!("{}.json", p.name())).exists()
    }

    /// # Errors
    /// On IO or format errors.
    pub fn save_product(&self, data: &ProductData, provenance: Hash) -> Result<Hash> {
        codec::write_canonical(&self.products_dir(), data, provenance)
    }

    /// Every stored product (no generation).
    ///
    /// # Errors
    /// On unreadable products.
    pub fn load_products(&self) -> Result<geoforge_products::Products> {
        let mut out = geoforge_products::Products::new();
        for p in ProductId::ALL {
            if let Some(d) = self.load_product(p)? {
                out.insert(d);
            }
        }
        Ok(out)
    }

    /// The body, its grid and every stored product, loaded together.
    ///
    /// # Errors
    /// On unreadable files or an unbuildable grid.
    pub fn snapshot(&self) -> Result<Snapshot> {
        Ok(Snapshot { body: self.load_body()?, grid: self.manifest.grid.build().map_err(|e| StoreError::Invalid(e.to_string()))?, products: self.load_products()? })
    }

    /// # Errors
    /// On IO or format errors.
    pub fn load_product(&self, p: ProductId) -> Result<Option<ProductData>> {
        if !self.has_product(p) {
            return Ok(None);
        }
        codec::read_canonical(&self.products_dir(), p, self.manifest.grid).map(Some)
    }

    /// Take the world to change it (see [`geoforge_files::lock`]).
    ///
    /// # Errors
    /// If another program is changing it, or on IO errors.
    pub fn lock(&self) -> Result<geoforge_files::Lock> {
        Ok(geoforge_files::lock(&self.root)?)
    }

    /// Whether stored product `p` reads back as it was written.
    #[must_use]
    pub fn intact(&self, p: ProductId) -> bool {
        codec::intact(&self.products_dir(), p)
    }

    /// The provenance recorded inside a stored product.
    #[must_use]
    pub fn stored_provenance(&self, p: ProductId) -> Option<Hash> {
        codec::read_provenance(&self.products_dir(), p)
    }

    /// # Errors
    /// On IO errors.
    pub fn remove_product(&self, p: ProductId) -> Result<()> {
        for ext in ["json", "bin"] {
            let f = self.products_dir().join(format!("{}.{ext}", p.name()));
            if f.exists() {
                std::fs::remove_file(f)?;
            }
        }
        Ok(())
    }
}
