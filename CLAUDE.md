# Geoforge Project

**Procedural worlds you can edit at any layer**

## Project Overview
Geoforge makes a solar system and generates its focus world layer by layer — tectonics,
geology, elevation, circulation, climate, erosion, hydrology, biomes, animals, resources, people, passes, towns, states, names — with every
layer exportable to images and GIS files, editable or hand-drawn, and re-importable;
downstream layers regenerate from the edits. Derived views (Köppen climates, soils and
deposits, hazards, oceans, pressure) and time (orbits, calendar, eclipses, night sky, storms,
daily weather) are worked out from the stored world. Everything is deterministic by seed.

## Current Status
- The v2 workspace below; v1 is only in git's history (up to `65be0a7`). Generated worlds'
  plates run forward from a supercontinent (`drift`, proposal 0009); painted plates take the
  partition's way.
- Each layer is checked against real Earth (and Mars, the Moon) in the `known_cases` test
  (`earth_tectonics`, `earth_climate`, `planets`); scorecards and open gaps are in `docs/V2_REALISM.md`.
- What comes next: `docs/TODO.md` (the ordered queue); what was done and measured:
  `docs/DONE.md`; the detail: `docs/V2_ROADMAP.md`.
- The specification is Bloomery's, in `.bloomery/specs/`: areas, features, design documents
  and EARS requirements, every test tied to the requirements it checks and every crate mapped
  to the features it owns (agent-agnostic entry: `AGENTS.md`). Adding a product, a view or an
  almanac feature: follow `docs/ADDING_A_LAYER.md`, so it reaches the renders, the report,
  the Earth A/B page (`geoforge compare`) and the tests.

## Development Workflow

**IMPORTANT:** When implementing new features, always follow this workflow:

### 1. API Design First
- **Specify first** - Write the desired state into the feature's design document and add its
  requirements (`bloomery spec add`) before the code; see *Specifications* below
- **Start with interface design** - Define public APIs and function signatures first
- **Review and proposal** - Present the API design for review before implementation
- **Consider ergonomics** - Ensure APIs are intuitive and follow Rust best practices
- **Document early** - Write doc comments during API design phase

### 2. Test-Driven Development
- **Write tests second** - After API approval, write comprehensive test cases
- **Cover edge cases** - Include boundary conditions, error cases, and integration scenarios
- **Test organization:**
  - Unit tests: `#[cfg(test)] mod tests` in source files
  - Integration tests: `/tests/stageN_*_integration.rs` for pipeline stages
  - Examples: `/examples/` for user-facing demonstrations
- **Tie every test to its requirements** - `#[cfg_attr(any(), bloomery("ID"))]` above the
  `fn`, one ID per attribute; Playwright tests (`packages/playwright/<suite>/*.spec.ts`)
  carry `tag: ['@bloomery:ID', …]`; no test stays untied
- **Test before implementation** - Tests should fail initially (Red-Green-Refactor)

### 3. Implementation
- **Implement to tests** - Write code to satisfy the test requirements
- **Maintain test coverage** - Ensure all tests pass before marking complete
- **Refactor iteratively** - Improve code quality while keeping tests green

### 4. Code Review
- **Ensure all code is sensible** - Make sure code is sensible and not bloated.  Implement what is needed efficiently, nothing more.
- **Meets style guidelines** - Ensure all code uses best practices for rust
- **Remove unnessary code** - Simplify down to just needed code, and clean it up

### 5. Workflow Summary
```
1. Specify → Design API → Review → Approve
2. Write Tests, tied to requirements → Review
3. Implement → Tests Pass → Done
4. Code Review
```

### 6. Test Coverage Standards
- **Unit tests** - All public functions and methods
- **Integration tests** - Full pipeline workflows for each major stage
- **Edge cases** - Boundary conditions, empty inputs, extreme values
- **Error handling** - All error paths and failure modes
- **Determinism** - Verify the same seed reproduces the same output every time.

### 7. Specifications
Bloomery's rules, as its own repository keeps them:
- Reflect every change in the `.bloomery/specs` design and requirement files, in the same
  commit as the code. Prefer the CLI: `bloomery spec add`, `spec set`, `spec remove`; look
  with `spec list`, `spec show`, `spec trace ID…` and `spec candidates` (tests tied to
  nothing); `bloomery review` lists the requirements that need a person.
- Design documents capture the desired state only, in terse prose. Never describe the current
  state, the path to the desired state, or missing implementation.
- Red-green spec design: `MissingAutomatedTest` is expected at the end of a design phase, and
  gone before the work is done.
- Each requirement covers one story. Prefer several similar requirements over one that
  validates several things. EARS types: `ubiquitous`, `event` (`trigger`), `state`
  (`state`), `unwanted_behavior` (`trigger`), `optional` (`feature`) and `complex`.
- Mark a requirement manual only when it cannot possibly be tested automatically.
- A test carries at most 5 requirements and a requirement at most 5 tests; split tests rather
  than adding `testExceptions`. Untied tests fail the check.
- Every crate is mapped to the features it owns (`checks.specifications.crates` in
  `.bloomery/config.toml`) and needs at least one automated requirement with a test.
- Process rules that no test can check stay in `docs/ADDING_A_LAYER.md`: bump a generator's
  `VERSION` when its output changes for the same inputs; seed every draw from the world and
  the step, month or cell, never the query or the clock; keep stored results products,
  on-demand readings derived views and date-dependent results almanac features; run a layer's
  known cases before and after a change, and record a case it loses as a gap that states
  what was measured.

### 8. Ideas and Proposals Convention

Unscheduled ideas and committed design proposals live in `docs/` under a two-stage lifecycle:

```
docs/ideas/              # Seeds, brainstorming, future possibilities
                         # No template required — just capture the thought
                         # Descriptive kebab-case names (e.g., geologic-cartography-as-narrative-memory.md)

docs/proposals/          # Committed design proposals
                         # Numbered: 0001-name.md, 0002-name.md, ...
                         # Uses docs/proposals/0000-template.md
                         # Status field: draft | accepted | implemented | rejected | deferred
```

Lifecycle:
```
Idea (docs/ideas/)           → write freely, no structure required
  ↓ you decide to pursue it
Proposal (docs/proposals/)   → move file, add structure, assign next number
  ↓ design is approved
Implementation               → reference proposal # in commits, CLAUDE.md, tests
```

- Most ideas will never become proposals — that's fine. They stay in `docs/ideas/` as a record of thinking.
- Proposal numbers are referenced in commit messages (e.g., "Implements proposal 0003") and can be linked from the Pipeline Roadmap.
- When an idea graduates to a proposal, move the file from `docs/ideas/` to `docs/proposals/`, rename with the next number, and expand using the template.

## Pipeline Roadmap

See `docs/V2_ROADMAP.md`. Layers and products: `docs/V2_PIPELINE.md`.

## Development Commands
```bash
just build        # target/release/geoforge and target/release/geoforge-viewer
just view 42      # the viewer at http://127.0.0.1:8137/
just world 42     # make worlds/world-42 from scratch and generate it with previews
just clear        # remove the worlds in worlds/ that hold no edits (just clear 42: that one)
                  # every task takes a world by its short name: 42, or middle_earth for worlds/middle_earth
just check        # bloomery check: the gate (below)
just test         # every crate's tests and the viewer page's Playwright tests
bloomery check    # formats, then the static checks (code health, Clippy suppressions, unused
                  # dependencies, spec structure and traceability) and every Nix check: each
                  # crate's clippy (which type checks it), doc, doctest and tests, licences, bans, vulnerabilities
bloomery check details F --run R   # a failure's detail, by the IDs a run prints
bloomery sync     # after changing dependencies or crates: reconcile Cargo.lock and bloomery.lock
nix fmt           # Bloomery's formatters (treefmt: rustfmt, taplo, toml-sort, alejandra, …)
cargo test --release --workspace   # quick iteration in the dev shell (`nix develop`)
```
The flake is a Bloomery workspace (`flake.nix`, `.bloomery/config.toml`, `bloomery.lock`;
proposal 0002): every crate is its own Nix derivation built with nixpkgs' `rustc`, and each
check its own derivation. `bloomery check` is the gate: when it is green the work is ready.
Every dependency is declared once in `[workspace.dependencies]` with `default-features =
false` and the features it needs; members take it with `workspace = true`. No Clippy lint is
allowed inline or in the config; code health holds every crate at 80 or more and under 5000
production lines, against the reviewed baseline in `.bloomery/code-health-summary.toml`. When a
crate gains dependents, `static:blast-radius` fails and names the new count for
`.bloomery/blast-radius-summary.toml`: put it there if the dependency is wanted. A
crate that needs files beyond `src/` and `tests/` says so in an `overrides.nix` beside its
`Cargo.toml` (the viewer's `web/`).
Getting started with the command: `docs/GETTING_STARTED.md`. Formatting is Bloomery's
treefmt set (`nix fmt`); rustfmt keeps `rustfmt.toml`'s long lines.

## Architecture
Crates live in `packages/rust/libs/<group>/<crate>` (programs in `packages/rust/bins/`), in
dependency order:

| Group | Crates (`geoforge-…`) |
|---|---|
| `core` | `core` (keys, seeds, addresses, geometry, grids, the five shapes, product identities and provenance), `body` (body and system types, derived quantities, exotic materials), `physics` (radiation and energy balance, magnetism, time and calendars), `products` (`ProductData`, `Products`, surface entity types, the `Generator` trait) — data and pure functions only |
| `names` | `names`: the plain namer, and naming styles for peoples, themed, drawn or written by hand, with daughters (no dependencies) |
| `cosmos` | `draw` (seeded draws), `stars` (evolution, binaries, remnants), `galaxy`, `starfield` (stars by sectors with edits, population, the sky), `deep-sky` (nebulae, nuclei, constellations), `bodies` (what a world is made of, spin, belts, the Solar System, the `BodyContext` handoff), `systems` (the orbital tree, planets, moons, `Recipe`), `universe` (galaxies, address resolution, exotic deposits) |
| `surface` | one crate per layer, each a `Generator`: `surface-common` (noise, preconditions, relief, easing, blurs), `tectonics`, `drift` (plates run forward from a supercontinent: the tectonics layer's second method, proposal 0009), `history` (a world's old blocks and its past as events, compiled into fields), `crust` (the crust's thickness), `lithology` (the rock catalogue and surface rocks), `geology`, `elevation`, `atmosphere` (the shared model), `heat` (the year's temperatures as a budget of heat), `rain` (the air's water as a closed budget through the year), `climate` (with circulation), `hydrology` (with erosion and the methane cycle), `biomes`, `bands` (giants), `lid` (rigid-lid and ice-shell worlds) |
| `analysis` | `analysis`: derived readings of the surface: Köppen, soils and timber, hazards, oceans, pressure; `creatures`: kinds of animal as data files, and how far each has spread (`docs/CREATURES.md`); `passes`: the ways over high ground, and the divides closed but for them; `deposits`: where 21 kinds of ore, fuel, salt and stone are likely, and the giant-deposit generator; `silt`: the plains great rivers lay down; `tides`: how far the sea rises under moons and star; `people`: homelands, spread and cultures, human ones but for the kinds a universe's `peoples` folder adds (`docs/PEOPLES.md`), what people can do (the technology dial) how many live where (proposal 0013) and where herders go through the year; `towns`: cities and towns, what they make and trade, and the roads between them; `states`: who rules where and believes what, forts and holy places (proposal 0018); `folk`: sister cultures that lasting borders make, who lives among others, and each culture's way of life, worked out and never stored; `features`: names for seas, gulfs, lands, mountains, deserts, plains, forests, lakes and great rivers (proposal 0019) |
| `local` | maps of a place, drawn from the world and never stored, but for what a hand changes (proposal 0014): `terrain` (window, heights, streams, climate at some 200 m), `country` (villages by Domesday's law, fields and woods, work, mines, lanes), `sites` (castles, abbeys and ruins, forts and holy places), `marks` (what a hand changes on them), `map` (the page, pictures and GeoJSON) |
| `store` | `files` (files written whole, one program changing a directory at a time), `clear` (a world cleared away, but for your own work), `store` (the universe and world directories: manifest, products, edit views and patches, derived cache), `raster` (the pixels of edit views), `render` (preview renders) |
| `almanac` | `ephemeris` (orbits, calendars, eclipses, the night sky), `nights` (eclipses and meteor showers as a place sees them), `weather` (storms, daily weather, droughts, hazards near a place) |
| `pipeline` | `pipeline` (registry, plan, provenance, generation, export/import, views, place reports), `report` (the report page, the Earth A/B page, realism stats, maps by name), `lists` (a world's past and its places, in words), `marks` (regions, kinds, winds, rivers, roads and places set down by hand), `strokes` (brush strokes on a world's ground, maps, peoples and towns, and marks, kept as its edits; its homelands) |
| `viewer` | `http`: the local server: who may ask, and how much |
| bins | `geoforge-cli` (the `geoforge` command), `geoforge-viewer` (scenes by address, search, maps; a local web server and its page in `web/`, three.js, tested in a browser by `packages/playwright/viewer`, the `viewer:playwright` check) |

Everything in a universe has an address (`7/h6:0,0,-1:17.0/f12:3,-4,0:5/4`: universe /
galaxy / star's system / body) and is generated from the seed and that address alone
(`geoforge_universe::resolve`); a universe directory keeps only what is made or edited.

Rules: the `core` group has no algorithms that generate and no I/O; generators never branch
on the kind of body (another kind gets another generator); surface layers see a
`BodyContext` and earlier products, never cosmology; algorithms ask a `Grid` for positions
and neighbours; only the `store` group reads or writes files.
