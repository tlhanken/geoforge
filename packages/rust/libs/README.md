# Geoforge libraries

| Group | Crate | Role | Depends on (geoforge-…) |
|---|---|---|---|
| core | `geoforge-core` | Keys, seeds, addresses, geometry, the `Grid` trait and `EquirectGrid`, the five shapes (`Table`, `Field`, `Partition`, `Network`, `Timeline`), product identities, sources and provenance, `Error` | — |
| core | `geoforge-body` | Body and system types, the `BodyContext`, derived quantities, exotic materials | core |
| core | `geoforge-physics` | The gray-atmosphere radiation model and energy balance, magnetism, time and calendars | body, core |
| core | `geoforge-products` | `ProductData`, `Products`, the surface entity types, the `Generator` trait | body, core |
| names | `geoforge-names` | Pronounceable names from a seed | — |
| cosmos | `geoforge-draw` | Deterministic draws from a seed | core |
| cosmos | `geoforge-stars` | Stellar evolution, binaries, remnants | body, core, draw |
| cosmos | `geoforge-galaxy` | Galaxy models: components, morphologies, presets, shapes | core, draw |
| cosmos | `geoforge-starfield` | A galaxy's stars by sectors with edits, the stellar population, the sky they make | body, core, draw, galaxy, names, stars |
| cosmos | `geoforge-deep-sky` | Nebulae, galactic nuclei, constellations | body, core, draw, galaxy, names, starfield, stars |
| cosmos | `geoforge-bodies` | What a world is made of, spin, belts' small bodies, the Solar System, the `BodyContext` handoff | body, core, draw, names, physics |
| cosmos | `geoforge-systems` | The orbital tree, planets, moons, dynamics, censuses, `Recipe` | bodies, body, core, draw, galaxy, names, starfield, stars |
| cosmos | `geoforge-universe` | A universe's galaxies, address resolution, exotic deposits | bodies, body, core, deep-sky, draw, galaxy, names, starfield, systems |
| surface | `geoforge-surface-common` | Noise, the preconditions that pick a layer's generator, relief by gravity, easing | body, core |
| surface | `geoforge-tectonics`, `-geology`, `-elevation` | Plates and crust; provinces and lithology (rock catalog); heights | body, core, products, surface-common |
| surface | `geoforge-atmosphere`, `-climate` | The shared atmosphere model; circulation and climate | body, core, physics, products, surface-common |
| surface | `geoforge-hydrology`, `-biomes`, `-bands`, `-lid` | Rivers, lakes, erosion, the methane cycle; biomes (biome catalog); giants' bands; rigid-lid and ice-shell worlds | body, climate, core, elevation, geology, products, surface-common |
| analysis | `geoforge-analysis` | Köppen classes, soils, timber and ore deposits (with the giant-deposit generator), natural hazards, sea ice, reefs and productivity, sea-level pressure | body, core, physics, products, surface-common, tectonics |
| store | `geoforge-store` | The world directory: manifest, lossless products with content hashes, edit views (PNG + world file + sidecar, scaled, polar caps), patches, the derived cache, report folders | body, core, physics, products |
| store | `geoforge-render` | Preview renders: products, class, chance and quantity maps, the sky, the weather, globes | body, core, products, store |
| almanac | `geoforge-ephemeris` | Kepler positions, calendars, eclipses, the night sky | body, core, deep-sky, galaxy, physics, starfield, store, universe |
| almanac | `geoforge-weather` | The storm field, daily weather and its phenomena, droughts, hazards near a place | analysis, body, core, ephemeris, names, physics, products, render, store |
| pipeline | `geoforge-pipeline` | The generator registry, plan, provenance, incremental generation, export/import/reset, derived views, place reports | analysis, bands, biomes, bodies, body, climate, core, elevation, ephemeris, geology, hydrology, lid, products, render, store, systems, tectonics, universe, weather |
| pipeline | `geoforge-report` | The report page, the Earth A/B page, realism stats, maps by name | bodies, body, core, ephemeris, pipeline, products, render, store, weather |

Programs, side by side on the pipeline: `packages/rust/bins/geoforge-cli` (`geoforge`) and
`packages/rust/bins/geoforge-viewer` (`geoforge-viewer`, the viewer in a browser).

Rules:

- The `core` group has no generation algorithms and no I/O; its physics is pure functions
  of a body that both cosmology and the surface use.
- A generator never branches on the kind of body: a different kind of body gets a different
  generator for the same layer, chosen by its preconditions.
- Surface layers see a `BodyContext` and earlier products, never cosmology.
- Algorithms ask a `Grid` for positions, areas and neighbours; they never use pixel x/y, so a
  Goldberg grid can be added without touching them.
- Only `geoforge-store` reads or writes files.

See `docs/GETTING_STARTED.md` to use them through the `geoforge` command.
