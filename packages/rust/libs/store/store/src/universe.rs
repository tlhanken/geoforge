//! Universe directory layout, document persistence, and filesystem slugs.

use crate::*;
use geoforge_core::address::{Address, Level};

/// `universe.json`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct UniverseDoc {
    /// The universe (an address at its level).
    pub universe: Address,
    /// The body commands work on when given the universe directory.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub focus: Option<Address>,
}

/// An open universe directory.
#[derive(Debug, Clone)]
pub struct UniverseDir {
    pub root: PathBuf,
    pub doc: UniverseDoc,
}

impl UniverseDir {
    /// Start a universe directory for `universe` (any address in it: it is cut to the
    /// universe).
    ///
    /// # Errors
    /// If the directory already holds a universe or a world, or on IO errors.
    pub fn create(root: &Path, universe: Address) -> Result<Self> {
        if root.join(UNIVERSE).exists() || root.join("world.toml").exists() {
            return Err(StoreError::Invalid(format!("{} already holds a universe or a world", root.display())));
        }
        std::fs::create_dir_all(root)?;
        let u = Self { root: root.to_path_buf(), doc: UniverseDoc { universe: universe.up_to(Level::Universe), focus: None } };
        u.save()?;
        if !root.join(EXOTICS).exists() {
            geoforge_files::write_whole(&root.join(EXOTICS), EXOTICS_TEMPLATE)?;
        }
        for (folder, template) in [(CREATURES, CREATURES_TEMPLATE), (PEOPLES, PEOPLES_TEMPLATE)] {
            if !root.join(folder).exists() {
                std::fs::create_dir_all(root.join(folder))?;
                geoforge_files::write_whole(&root.join(folder).join("own.toml"), template)?;
            }
        }
        Ok(u)
    }

    /// The universe's fictional materials (`exotics.toml`; none if there is no such file).
    ///
    /// # Errors
    /// If the file is unreadable, not TOML of the list's shape, or fails its checks.
    pub fn exotics(&self) -> Result<geoforge_body::exotics::Exotics> {
        let path = self.root.join(EXOTICS);
        if !path.exists() {
            return Ok(geoforge_body::exotics::Exotics::default());
        }
        let list: geoforge_body::exotics::Exotics = toml::from_str(&std::fs::read_to_string(&path)?).map_err(|e| StoreError::Invalid(format!("{}: {e}", path.display())))?;
        list.validate()?;
        Ok(list)
    }

    /// # Errors
    /// If there is no universe at `root`.
    pub fn open(root: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(root.join(UNIVERSE)).map_err(|e| StoreError::Invalid(format!("no universe at {}: {e}", root.display())))?;
        Ok(Self { root: root.to_path_buf(), doc: serde_json::from_str(&text)? })
    }

    /// Whether `root` holds a universe.
    #[must_use]
    pub fn is_at(root: &Path) -> bool {
        root.join(UNIVERSE).exists()
    }

    fn save(&self) -> Result<()> {
        geoforge_files::write_whole(&self.root.join(UNIVERSE), serde_json::to_string_pretty(&self.doc)?)?;
        Ok(())
    }

    /// Make body `address` the one commands work on.
    ///
    /// # Errors
    /// On IO errors.
    pub fn set_focus(&mut self, address: Address) -> Result<()> {
        self.doc.focus = Some(address);
        self.save()
    }

    /// Where the world of body `address` is (whether or not it has been made).
    #[must_use]
    pub fn body_root(&self, address: &Address) -> PathBuf {
        address.segments().iter().skip(1).fold(self.root.join("bodies"), |p, s| p.join(s))
    }

    /// Where the documents of `address`'s galaxy are.
    #[must_use]
    pub fn galaxy_dir(&self, address: &Address) -> PathBuf {
        galaxy_dir_in(&self.root, address)
    }

    /// # Errors
    /// On IO or parse errors.
    pub fn galaxy_model<T: serde::de::DeserializeOwned>(&self, address: &Address) -> Result<Option<T>> {
        read_json(&self.galaxy_dir(address).join(GALAXY_MODEL))
    }

    /// # Errors
    /// On IO or parse errors.
    pub fn star_edits(&self, address: &Address) -> Result<geoforge_core::galactic::StarEdits> {
        Ok(read_json(&self.galaxy_dir(address).join(STAR_EDITS))?.unwrap_or_default())
    }

    /// # Errors
    /// If its manifest is unreadable.
    pub fn world(&self, address: &Address) -> Result<Option<World>> {
        let root = self.body_root(address);
        root.join("world.toml").exists().then(|| World::open(&root)).transpose()
    }

    /// # Errors
    /// On unreadable directories or manifests.
    pub fn worlds(&self) -> Result<Vec<World>> {
        fn walk(dir: &Path, out: &mut Vec<PathBuf>) -> std::io::Result<()> {
            if dir.join("world.toml").exists() {
                out.push(dir.to_path_buf());
                return Ok(());
            }
            if dir.is_dir() {
                std::fs::read_dir(dir)?.try_for_each(|e| walk(&e?.path(), out))?;
            }
            Ok(())
        }
        let mut roots = Vec::new();
        walk(&self.root.join("bodies"), &mut roots)?;
        roots.sort();
        roots.iter().map(|r| World::open(r)).collect()
    }
}

pub(crate) fn galaxy_dir_in(universe: &Path, address: &Address) -> PathBuf {
    universe.join("galaxies").join(address.segments().get(1).map_or("_", String::as_str))
}

pub(crate) fn read_json<T: serde::de::DeserializeOwned>(p: &Path) -> Result<Option<T>> {
    p.exists().then(|| Ok(serde_json::from_str(&std::fs::read_to_string(p)?)?)).transpose()
}

pub(crate) fn write_json<T: Serialize>(p: &Path, doc: &T) -> Result<()> {
    if let Some(dir) = p.parent() {
        std::fs::create_dir_all(dir)?;
    }
    Ok(geoforge_files::write_whole(p, serde_json::to_string_pretty(doc)?)?)
}

/// The universe directory holding the world at `root`: the nearest ancestor with a
/// `universe.json`.
pub(crate) fn universe_above(root: &Path) -> Option<PathBuf> {
    root.ancestors().skip(1).find(|a| UniverseDir::is_at(a)).map(Path::to_path_buf)
}

/// Lower-case, filesystem-safe form of a name.
#[must_use]
pub fn slug(s: &str) -> String {
    let mut out: String = s.chars().map(|c| if c.is_ascii_alphanumeric() { c.to_ascii_lowercase() } else { '-' }).collect();
    while out.contains("--") {
        out = out.replace("--", "-");
    }
    out.trim_matches('-').to_string()
}
