//! Clearing a universe's or world's directory away: what geoforge made there, and nothing of
//! yours unless told to.

use geoforge_store::{CONSTELLATIONS, CREATURES, EXOTICS, GALAXY_MODEL, Manifest, PEOPLES, STAR_EDITS, UNIVERSE};
use std::path::{Path, PathBuf};

/// Why a directory was not cleared.
#[derive(Debug, thiserror::Error)]
pub enum ClearError {
    #[error("io: {0}")]
    Io(#[from] std::io::Error),
    #[error("{} holds no universe or world", .0.display())]
    NoWorld(PathBuf),
    #[error("{0} holds work of your own: {own}\nto keep it and build the world around it: geoforge generate {0} --render\nto lose it too: geoforge clear {0} --edits", root.display(), own = first_few(own))]
    OwnWork { root: PathBuf, own: Vec<PathBuf> },
}

pub type Result<T> = std::result::Result<T, ClearError>;

/// Everything geoforge keeps in a universe's or world's directory.
const KEPT: [&str; 16] = [UNIVERSE, EXOTICS, CREATURES, PEOPLES, "world.toml", "system.json", CONSTELLATIONS, ".lock", "galaxies", "galaxy", "bodies", "cache", "edit", "renders", "report", "compare"];
/// Folders of what is made (or drawn from it), where nothing is yours.
const MADE: [&str; 5] = ["products", "cache", "renders", "report", "compare"];
/// The documents that hold only what you wrote or changed.
const YOURS: [&str; 4] = [GALAXY_MODEL, STAR_EDITS, CONSTELLATIONS, "calendar.json"];

/// Whether `root` holds a universe or a world, readable by this build or not.
#[must_use]
pub fn holds_world(root: &Path) -> bool {
    root.join(UNIVERSE).is_file() || root.join("world.toml").is_file()
}

/// What of the directory `root` is your own work, as paths under it: edits and what is
/// exported for editing, calendars, constellations, star and galaxy edits, fictional
/// materials, added animals and peoples, and manifests whose settings are not the ones the world was made with.
///
/// # Errors
/// On IO errors.
pub fn own_work(root: &Path) -> Result<Vec<PathBuf>> {
    let mut found = Vec::new();
    look(root, &mut found)?;
    let mut own: Vec<PathBuf> = found.into_iter().filter_map(|p| p.strip_prefix(root).ok().map(Path::to_path_buf)).collect();
    own.sort();
    Ok(own)
}

/// What of yours is in `dir`: folders of edits whole, other files each.
fn look(dir: &Path, found: &mut Vec<PathBuf>) -> Result<()> {
    for entry in std::fs::read_dir(dir)? {
        let entry = entry?;
        let (path, name) = (entry.path(), entry.file_name().to_string_lossy().into_owned());
        if entry.file_type()?.is_dir() {
            if name == "edits" || name == "edit" {
                if std::fs::read_dir(&path)?.next().is_some() {
                    found.push(path);
                }
            } else if !MADE.contains(&name.as_str()) {
                look(&path, found)?;
            }
        } else if YOURS.contains(&name.as_str())
            || ((name == EXOTICS || dir.ends_with(CREATURES) || dir.ends_with(PEOPLES)) && lists_something(&path))
            || (name == "world.toml" && settings_changed(&path))
        {
            found.push(path);
        }
    }
    Ok(())
}

/// Whether a list of fictional materials, of animals or of peoples, says more than the comments it began with.
fn lists_something(path: &Path) -> bool {
    match std::fs::read_to_string(path) {
        Ok(text) => text.lines().map(str::trim).any(|l| !l.is_empty() && !l.starts_with('#')),
        Err(_) => true,
    }
}

/// Whether a manifest's settings are known not to be the ones its world was made with.
fn settings_changed(path: &Path) -> bool {
    let Ok(text) = std::fs::read_to_string(path) else { return true };
    let Ok(m) = toml::from_str::<Manifest>(&text) else { return false };
    m.made_with.is_some_and(|made| made != m.settings_hash())
}

/// Remove the universe or world at `root`, and the directory if nothing else is in it. What
/// geoforge did not put there stays, and is returned.
///
/// # Errors
/// If `root` holds no world, if it holds work of yours and not `edits_too`, if another program
/// is changing a world there, or on IO errors.
pub fn clear(root: &Path, edits_too: bool) -> Result<Vec<PathBuf>> {
    if !holds_world(root) {
        return Err(ClearError::NoWorld(root.to_path_buf()));
    }
    if !edits_too {
        let own = own_work(root)?;
        if !own.is_empty() {
            return Err(ClearError::OwnWork { root: root.to_path_buf(), own });
        }
    }
    let mut worlds = Vec::new();
    worlds_in(root, &mut worlds)?;
    let locks = worlds.iter().map(|w| geoforge_files::lock(w)).collect::<std::io::Result<Vec<_>>>()?;
    // What makes it a world goes last: stopped halfway, it can be cleared again.
    for name in KEPT.iter().rev() {
        let path = root.join(name);
        match std::fs::symlink_metadata(&path) {
            Ok(m) if m.is_dir() => std::fs::remove_dir_all(&path)?,
            Ok(_) => std::fs::remove_file(&path)?,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(e.into()),
        }
    }
    drop(locks);
    let left: Vec<PathBuf> = std::fs::read_dir(root)?.map(|e| e.map(|e| e.path())).collect::<std::io::Result<_>>()?;
    if left.is_empty() {
        std::fs::remove_dir(root)?;
    }
    Ok(left)
}

/// The directories under `dir` that hold a world.
fn worlds_in(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    if dir.join("world.toml").is_file() {
        out.push(dir.to_path_buf());
        return Ok(());
    }
    for entry in std::fs::read_dir(dir)? {
        let entry = entry?;
        if entry.file_type()?.is_dir() {
            worlds_in(&entry.path(), out)?;
        }
    }
    Ok(())
}

/// Clear `root` away to make room for a new world, if it holds one; whether it did.
///
/// # Errors
/// As [`clear`], your own work never cleared.
pub fn make_way(root: &Path) -> Result<bool> {
    Ok(holds_world(root) && clear(root, false).map(|_| true)?)
}

/// Clear each of `roots` that can be, and say what became of each, in order; how many are
/// still there.
#[must_use]
pub fn clear_each(roots: &[PathBuf], edits_too: bool) -> (Vec<String>, usize) {
    let mut kept = 0;
    let told = roots.iter().map(|root| match clear(root, edits_too) {
        Ok(left) if left.is_empty() => format!("cleared {}", root.display()),
        Ok(left) => format!("cleared {}, but for {} files or folders geoforge did not put there", root.display(), left.len()),
        Err(e) => {
            kept += 1;
            format!("left as it was: {e}")
        }
    });
    (told.collect(), kept)
}

/// A few paths by their last two names, and how many more there are.
fn first_few(paths: &[PathBuf]) -> String {
    const FEW: usize = 4;
    let named: Vec<String> = paths.iter().take(FEW).map(|p| p.iter().skip(p.iter().count().saturating_sub(2)).collect::<PathBuf>().display().to_string()).collect();
    let more = paths.len().saturating_sub(FEW);
    named.join(", ") + &if more > 0 { format!(" and {more} more") } else { String::new() }
}
