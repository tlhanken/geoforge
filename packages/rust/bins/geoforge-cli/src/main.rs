//! `geoforge`: make a world, generate it, look at it, edit any layer and regenerate.

use clap::Parser;
use std::process::ExitCode;

mod almanac;
mod args;
mod edit;
mod stars;
mod system;
mod world;

use args::{Cli, Cmd, StarsCmd};

fn main() -> ExitCode {
    // Piped into `head` and the like, stop quietly when the reader goes away.
    #[cfg(unix)]
    // SAFETY: restoring the default SIGPIPE action before any other thread starts.
    unsafe {
        libc::signal(libc::SIGPIPE, libc::SIG_DFL);
    }
    match run(Cli::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

type R<T> = Result<T, Box<dyn std::error::Error>>;

fn run(cli: Cli) -> R<()> {
    use geoforge_store::World;
    match cli.cmd {
        Cmd::New(new) => world::new_world(new),
        Cmd::Clear { dirs, edits } => world::clear(&dirs, edits),
        Cmd::Focus { dir, at } => world::focus(&dir, at.as_deref()),
        Cmd::Star { action } => action.run(),
        Cmd::Stars { action } => match action {
            StarsCmd::Near { dir, radius_ly } => stars::near(&dir, radius_ly),
            StarsCmd::Export { dir, to, limit } => stars::export(&dir, &to, limit),
            StarsCmd::Import { dir, from } => stars::import(&dir, &from),
        },
        Cmd::Constellation { action } => action.run(),
        Cmd::Universe { dir, radius_mpc, limit } => stars::universe(&dir, radius_mpc, limit),
        Cmd::Visit { dir, star, to } => stars::visit(&dir, &star, to.as_deref()),
        Cmd::Generate { dir, force, until, from, render } => world::generate(&dir, force, until, from, render),
        Cmd::Plan { dir } => world::plan(&dir),
        Cmd::Status { dir } => world::status(&dir),
        Cmd::Export { dir, what, to, scale, caps } => edit::export(&dir, &what, to, scale, caps),
        Cmd::Import { dir, product, from, authored } => edit::import(&dir, &product, from, authored),
        Cmd::Reset { dir, product } => edit::reset(&dir, &product),
        Cmd::Render { dir, what, to } => edit::render(&dir, &what, to),
        Cmd::Show { dir } => system::show(&World::open(&dir)?),
        Cmd::Positions { dir, day, to } => system::positions(&World::open(&dir)?, day, to.as_deref()),
        Cmd::Census { galaxy, count, from } => {
            system::print_census(&geoforge_systems::census::census(&galaxy.galaxy(), from..from.saturating_add(count)));
            Ok(())
        }
        Cmd::Sky { dir, day, to, width } => almanac::sky(&World::open(&dir)?, day, to.as_deref(), width),
        Cmd::Place { dir, lat, lon, radius_km, from_day, days, json } => almanac::place(&dir, lat, lon, radius_km, from_day, days, json),
        Cmd::Local { dir, lat, lon, km, cell, to } => almanac::local(&dir, lat, lon, geoforge_local_map::Options { km, cell_km: cell }, to),
        Cmd::Weather { dir, lat, lon, day, days, json } => almanac::weather(&dir, lat, lon, day, days, json),
        Cmd::Almanac { dir, lat, lon, year, calendar, json } => almanac::almanac(&dir, lat, lon, year, &calendar, json),
        Cmd::WeatherMap { dir, day, to, width } => almanac::weather_map(&dir, day, to, width),
        Cmd::Names { style, seed, count } => world::names(style.as_deref(), seed, count),
        Cmd::Seed { dir, product, owner } => world::seed(&dir, &product, owner),
        Cmd::Stats { dir } => world::stats(&dir),
        Cmd::Report { dir, to, width, full } => world::report(&dir, to, width, full),
        Cmd::Compare { real, models, labels, probes, sources, to, width } => world::compare(&real, &models, &labels, &probes, &sources, to, width),
    }
}

#[cfg(test)]
mod tests {
    use super::{Cli, Cmd};
    use clap::error::ErrorKind;
    use clap::{CommandFactory, Parser};

    /// Every argument, default, alias and conflict is well formed, as clap checks them.
    #[test]
    #[cfg_attr(any(), bloomery("CLI-COMMANDS-COMMANDS-001"))]
    fn the_command_line_is_well_formed() {
        Cli::command().debug_assert();
    }

    /// Every command is offered, under its name.
    #[test]
    #[cfg_attr(any(), bloomery("CLI-COMMANDS-COMMANDS-002"))]
    fn every_command_is_offered() {
        let names: Vec<String> = Cli::command().get_subcommands().map(|c| c.get_name().to_owned()).collect();
        let want = "new clear focus generate plan status export import reset render show place local positions sky weather almanac weather-map names seed stats compare report star stars constellation universe visit census";
        assert_eq!(names.join(" "), want);
    }

    /// A new world is universe 42's on a 2048-cell grid unless told otherwise; a body file and a
    /// real body exclude each other, a usage error that exits with 2.
    #[test]
    #[cfg_attr(any(), bloomery("CLI-COMMANDS-COMMANDS-003"))]
    #[cfg_attr(any(), bloomery("CLI-COMMANDS-COMMANDS-004"))]
    fn a_new_world_has_defaults_and_refuses_conflicts() {
        let Cmd::New(crate::args::New { seed, width, at, .. }) = Cli::parse_from(["geoforge", "new", "w"]).cmd else { panic!("not new") };
        assert_eq!((seed, width, at), (42, 2048, None));
        assert!(Cli::try_parse_from(["geoforge", "clear"]).is_err(), "clear names what it clears");
        let Err(err) = Cli::try_parse_from(["geoforge", "new", "w", "--body", "b.toml", "--archetype", "mars"]) else { panic!("accepted") };
        assert_eq!((err.kind(), err.exit_code()), (ErrorKind::ArgumentConflict, 2));
    }

    /// A quick world is small, its climate coarse, and it still makes way for the next: its settings
    /// are the ones it was made with, not the user's work.
    #[test]
    #[cfg_attr(any(), bloomery("CLI-COMMANDS-COMMANDS-007"))]
    fn a_quick_world_is_small_and_coarse() {
        let Cmd::New(crate::args::New { width, quick, .. }) = Cli::parse_from(["geoforge", "new", "w", "--quick"]).cmd else { panic!("not new") };
        assert_eq!((width, quick), (512, true));
        let dir = std::env::temp_dir().join(format!("geoforge-quick-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        for _ in 0..2 {
            super::run(Cli::parse_from(["geoforge", "new", dir.to_str().unwrap(), "--fresh", "--quick", "--width", "64"])).unwrap();
        }
        let w = geoforge_store::World::open(&dir).unwrap();
        assert_eq!(w.manifest.grid, geoforge_core::grid::GridSpec::Equirect { width: 64, height: 32 });
        assert_eq!(w.manifest.params["climate"]["resolution_deg"], geoforge_pipeline::QUICK_CLIMATE_DEG);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Made afresh, a world's old directory makes way, unless your own work is in it: then
    /// nothing goes and what to do is said.
    #[test]
    #[cfg_attr(any(), bloomery("CLI-COMMANDS-COMMANDS-006"))]
    fn a_world_is_made_afresh() {
        let dir = std::env::temp_dir().join(format!("geoforge-fresh-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let make = |width: &str| super::run(Cli::parse_from(["geoforge", "new", dir.to_str().unwrap(), "--fresh", "--width", width])).map_err(|e| e.to_string());
        let open = || geoforge_store::World::open(&dir).unwrap();
        make("64").unwrap();
        make("32").unwrap();
        let w = open();
        assert_eq!(w.manifest.grid, geoforge_core::grid::GridSpec::Equirect { width: 32, height: 16 });
        std::fs::write(w.edits_dir().join("plates.patch.json"), "{}").unwrap();
        let refused = make("64").unwrap_err();
        assert!(["edits", "geoforge generate", "geoforge clear"].iter().all(|say| refused.contains(say)), "{refused}");
        assert_eq!(open().manifest.grid, w.manifest.grid);
        super::run(Cli::parse_from(["geoforge", "clear", dir.to_str().unwrap(), "--edits"])).unwrap();
        assert!(!dir.exists());
    }
}
