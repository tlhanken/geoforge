# Geoforge Project

**Procedural worlds you can edit at any layer**

## Project Overview
Geoforge makes a solar system and generates its focus world layer by layer — tectonics,
geology, elevation, circulation, climate, erosion, hydrology, biomes, resources — with every
layer exportable to images and GIS files, editable or hand-drawn, and re-importable;
downstream layers regenerate from the edits. Derived views (Köppen climates, soils and
deposits, hazards, oceans, pressure) and time (orbits, calendar, eclipses, night sky, storms,
daily weather) are worked out from the stored world. Everything is deterministic by seed.

## Current Status
- Branch `v2-implementation`: the v2 workspace below; v1 has been removed.
- Each layer is checked against real Earth (and Mars, the Moon) in the `known_cases` test
  (`earth_tectonics`, `earth_climate`, `planets`); scorecards and open gaps are in `docs/V2_REALISM.md`.
- What comes next: `docs/TODO.md` (the ordered queue) and `docs/V2_ROADMAP.md` (the detail).
- Specs and changes are in `openspec/` (agent-agnostic entry: `AGENTS.md`). Adding a
  product, a view or an almanac feature: follow `docs/ADDING_A_LAYER.md` and the
  `layer-integration` spec, so it reaches the renders, the report, the Earth A/B page
  (`geoforge compare`) and the tests.

## Development Workflow

**IMPORTANT:** When implementing new features, always follow this workflow:

### 1. API Design First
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
1. Design API → Review → Approve
2. Write Tests → Review
3. Implement → Tests Pass → Done
4. Code Review
```

### 6. Test Coverage Standards
- **Unit tests** - All public functions and methods
- **Integration tests** - Full pipeline workflows for each major stage
- **Edge cases** - Boundary conditions, empty inputs, extreme values
- **Error handling** - All error paths and failure modes
- **Determinism** - Verify the same seed reproduces the same output every time.

### 7. Ideas and Proposals Convention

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
just view worlds/world-42   # the viewer at http://127.0.0.1:8137/
just test         # cargo test --release --workspace
just check        # clippy + rustfmt --check
just world 42     # make worlds/world-42 and generate it with previews
bloomery check    # the Nix checks: each crate's test, clippy, doc and doctest, licences, formatting
bloomery sync     # after changing dependencies or crates: reconcile Cargo.lock and bloomery.lock
```
The flake is a Bloomery workspace (`flake.nix`, `.bloomery/config.toml`, `bloomery.lock`;
proposal 0002): every crate is its own Nix derivation built with `rustc`, and each check its
own derivation. A crate that needs files beyond `src/` and `tests/` says so in an
`overrides.nix` beside its `Cargo.toml` (the viewer's `web/`).
Getting started with the command: `docs/GETTING_STARTED.md`. Formatting follows
`rustfmt.toml` (long lines); run `cargo fmt --all`.

## Architecture
Crates live in `packages/rust/libs/<group>/<crate>` (programs in `packages/rust/bins/`), in
dependency order:

| Group | Crates (`geoforge-…`) |
|---|---|
| `core` | `core` (keys, seeds, addresses, geometry, grids, the five shapes, product identities and provenance), `body` (body and system types, derived quantities, exotic materials), `physics` (radiation and energy balance, magnetism, time and calendars), `products` (`ProductData`, `Products`, surface entity types, the `Generator` trait) — data and pure functions only |
| `names` | `names`: pronounceable names from a seed (no dependencies) |
| `cosmos` | `draw` (seeded draws), `stars` (evolution, binaries, remnants), `galaxy`, `starfield` (stars by sectors with edits, population, the sky), `deep-sky` (nebulae, nuclei, constellations), `bodies` (what a world is made of, spin, belts, the Solar System, the `BodyContext` handoff), `systems` (the orbital tree, planets, moons, `Recipe`), `universe` (galaxies, address resolution, exotic deposits) |
| `surface` | one crate per layer, each a `Generator`: `surface-common` (noise, preconditions, relief, easing), `tectonics`, `geology`, `elevation`, `atmosphere` (the shared model), `climate` (with circulation), `hydrology` (with erosion and the methane cycle), `biomes`, `bands` (giants), `lid` (rigid-lid and ice-shell worlds) |
| `analysis` | `analysis`: derived readings of the surface: Köppen, soils and deposits (and the giant-deposit generator), hazards, oceans, pressure |
| `store` | `store` (the universe and world directories: manifest, products, edit views and patches, derived cache), `render` (preview renders) |
| `almanac` | `ephemeris` (orbits, calendars, eclipses, the night sky), `weather` (storms, daily weather, droughts, hazards near a place) |
| `pipeline` | `pipeline` (registry, plan, provenance, generation, export/import, views, place reports), `report` (the report page, the Earth A/B page, realism stats, maps by name) |
| bins | `geoforge-cli` (the `geoforge` command), `geoforge-viewer` (scenes by address, search, maps; a local web server and its page in `web/`, three.js) |

Everything in a universe has an address (`7/h6:0,0,-1:17.0/f12:3,-4,0:5/4`: universe /
galaxy / star's system / body) and is generated from the seed and that address alone
(`geoforge_universe::resolve`); a universe directory keeps only what is made or edited.

Rules: the `core` group has no algorithms that generate and no I/O; generators never branch
on the kind of body (another kind gets another generator); surface layers see a
`BodyContext` and earlier products, never cosmology; algorithms ask a `Grid` for positions
and neighbours; only `geoforge-store` reads or writes files.
