# Agents working on geoforge

Read these first, whatever agent you are:

- `.bloomery/specs/` — the specification (Bloomery): areas → features, each with a
  `README.md`, design documents under `design/` and EARS requirements under
  `requirements/<GROUP>.toml`. A feature starts as a design change and its requirements
  (`bloomery spec add`); tests carry the IDs they check, `#[cfg_attr(any(),
  bloomery("ID"))]`. The rules are in `CLAUDE.md` → *Specifications*.
- `docs/ADDING_A_LAYER.md` — where a new product, derived view or almanac feature must be
  wired (renderer, report, Earth A/B page, tests), with file paths, and the process rules
  no test can check.
- `docs/TODO.md` — the ordered queue; `docs/DONE.md` — its record; `docs/V2_ROADMAP.md` — the detail and findings;
  `docs/V2_REALISM.md` — the scorecards against Earth.
- `CLAUDE.md` — the development workflow (specify and design the API, then tests, then
  code), commands and the crate map; it applies to every agent.

Before finishing: `bloomery check` green (formatting, code health, Clippy, unused
dependencies, spec structure and traceability, every crate's tests), and the known-case
scorecards (`known_cases`) for layers you touched.
