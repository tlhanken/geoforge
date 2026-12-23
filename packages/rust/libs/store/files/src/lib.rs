//! Files written whole or not at all, and one writer at a time in a directory.

use std::fs::{File, TryLockError};
use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

/// Write `bytes` to `path` whole: beside it first, then in its place, so a program stopped
/// halfway leaves the old file (or none), never half a new one.
///
/// # Errors
/// On IO errors; the old file then stands.
pub fn write_whole(path: &Path, bytes: impl AsRef<[u8]>) -> std::io::Result<()> {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let name = path.file_name().ok_or_else(|| std::io::Error::other(format!("{} names no file", path.display())))?;
    let beside = path.with_file_name(format!(".{}.{}-{}.tmp", name.to_string_lossy(), std::process::id(), NEXT.fetch_add(1, Ordering::Relaxed)));
    let written = File::create(&beside).and_then(|mut f| f.write_all(bytes.as_ref()).and_then(|()| f.sync_all())).and_then(|()| std::fs::rename(&beside, path));
    if written.is_err() {
        let _ = std::fs::remove_file(&beside);
    }
    written
}

/// The right to change what a directory holds, until dropped (or the program ends, however
/// it does).
#[derive(Debug)]
pub struct Lock {
    _file: File,
}

/// Take the directory `dir` to change it.
///
/// # Errors
/// If another program (or another part of this one) is changing it, or on IO errors.
pub fn lock(dir: &Path) -> std::io::Result<Lock> {
    let file = File::options().create(true).truncate(false).write(true).open(dir.join(".lock"))?;
    match file.try_lock() {
        Ok(()) => Ok(Lock { _file: file }),
        Err(TryLockError::WouldBlock) => Err(std::io::Error::other(format!("{} is being changed by another geoforge: wait for it to finish", dir.display()))),
        Err(TryLockError::Error(e)) => Err(e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dir(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("geoforge-files-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    #[cfg_attr(any(), bloomery("STORE-FILES-WRITING-001"))]
    fn a_file_is_replaced_whole_or_left() {
        let d = dir("whole");
        let f = d.join("a.json");
        write_whole(&f, "one").unwrap();
        write_whole(&f, "two").unwrap();
        assert_eq!(std::fs::read_to_string(&f).unwrap(), "two");
        // What cannot take the file's place leaves nothing behind.
        std::fs::create_dir_all(d.join("b.json").join("full")).unwrap();
        assert!(write_whole(&d.join("b.json"), "three").is_err());
        let left: Vec<_> = std::fs::read_dir(&d).unwrap().map(|e| e.unwrap().file_name()).collect();
        assert_eq!(left.len(), 2, "{left:?}");
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    #[cfg_attr(any(), bloomery("STORE-FILES-WRITING-002"))]
    fn one_changes_a_directory_at_a_time() {
        let d = dir("lock");
        let first = lock(&d).unwrap();
        assert!(lock(&d).unwrap_err().to_string().contains("another geoforge"));
        drop(first);
        assert!(lock(&d).is_ok());
        std::fs::remove_dir_all(&d).unwrap();
    }
}
