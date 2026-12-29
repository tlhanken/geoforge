# Adding a layer, a view or an almanac feature

A checklist for anyone adding to geoforge, so a new piece reaches every place it should:
the pipeline, the renders, the report, the Earth A/B page and the tests. Follow the
workflow in `CLAUDE.md` (specify, then the API, then tests, then code).

## 1. Decide what it is

| It is… | When | Lives in |
|---|---|---|
| A **product** of a layer | stored, editable, regenerated when its inputs change (heights, winds, rain, biomes) | a `Generator` in its layer's crate (`packages/rust/libs/surface`) |
| A **derived view** | worked out from stored products whenever asked, never edited (Köppen, soils, hazards, sea ice) | `pipeline/pipeline/src/views.rs`, its rules in `geoforge-analysis` |
| An **almanac feature** | depends on the date or a place over time (weather, droughts, sky, tides) | `geoforge-ephemeris` or `geoforge-weather` |

If it changes with the date, it is not a product.

## 2. A new product

Paths below are under `packages/rust/libs/`.

1. **Declare it** in `core/core/src/product.rs`: a `ProductId` variant, its entry in
   `ProductId::ALL`, `name()` and `from_name()`; in `core/products/src/lib.rs` a `ProductData` variant (the shape: `Field<f32>`
   for a quantity, `Field<[f32; 2]>` for a flow, a `Partition` or catalog for classes); a
   typed accessor on `Products`.
2. **Generate it** in the layer's `Generator` (its crate under `packages/rust/libs/surface`): list it among the layer's
   products; read only what `needs()`/`wants()` declare; respect products already in the
   inputs (authored or patched); put every tunable number in `Params` with an Earth default.
3. **Version it**: bump the generator's `VERSION` whenever its output changes for the same
   inputs (this is how stored worlds know they are stale). The pipeline's `versions` test
   fails until you do; then record the new output with
   `GEOFORGE_RECORD=1 cargo test --release -p geoforge-pipeline --test versions` (on x86-64
   Linux; elsewhere take the record that GitHub's failed check prints).
4. **Register a new generator** in `pipeline/pipeline/src/registry.rs` (`Implementation`
   and `dispatch!`). A different kind of body gets a different generator, never a branch.
5. **Render it** in `store/render/src/lib.rs`: a ramp or palette and a `legend`,
   with units in the legend.
6. **Report it**: add its name to `GROUPS` in `pipeline/report/src/lib.rs`, in
   pipeline order inside its layer's group, and a caption in `caption()`.
7. **Compare it**: add the variant to `Values::of` in `pipeline/report/src/compare.rs`
   (and to `over()` if it belongs to land or sea only), so `geoforge compare` sets it beside
   an observed map.
8. **Document it** in `docs/V2_PIPELINE.md` (the products table) and, if the export or
   import format is new, the editing section.

## 3. A new derived view

1. Add a `View` variant and its `compute` arm in `views.rs`; put the rule itself in
   `geoforge-analysis`, as a function of products, so it can be unit-tested alone.
2. Report it (`GROUPS`, after the layer it is read from) and, when it is a class map,
   compare it (as `compare.rs` does for Köppen).

## 4. A new almanac feature

- Seed every draw from the world (`root_seed.child(b"…")`) and the step or month index,
  never from the query, so the same date gives the same answer however it is asked.
- Time is `geoforge_physics::time` (`Instant`, `Span`, a world's `Clock`); the ephemeris
  still takes Earth days from the present (the focus's northern spring equinox). Show dates
  through a `Calendar` (`geoforge_ephemeris::calendar::of_world`), and keep statistics over
  months that follow the seasons on twelfths of the year (`.bloomery/specs/CORE/PHYSICS`,
  `design/time.md`).
- Reach it from a command in `geoforge-cli/src/almanac.rs` and from `place` when it is a
  fact about a place.

## 5. Check it against Earth

1. **A baseline.** Find the observed data (`docs/REFERENCE_DATA.md`); convert it once into
   a product of the real-Earth world (`scripts/real-earth/`), so `geoforge compare` shows
   the observed map first.
2. **Known cases.** Add rows to the `known_cases` suite for the layer: named places with
   observed values and honest ranges. A case the model misses becomes a gap whose text says
   what was measured and why, never a widened range.
3. **Before and after.** Run the suite and the A/B page before and after; report both, and
   what was lost as well as gained. On the A/B page each layer runs on observed inputs, so
   a miss there belongs to that layer.

## 6. Specify, test and finish

- Describe the desired state in the owning feature's design document under
  `.bloomery/specs/` and add its requirements (`bloomery spec add`), one story each.
- Unit tests for the new functions; a determinism test (same seed, same output); an
  integration test that generates a small world and reads the product. Tie each test to the
  requirements it checks with `#[cfg_attr(any(), bloomery("ID"))]`.
- A new crate is mapped to the features it owns in `.bloomery/config.toml`
  (`checks.specifications.crates`); then `bloomery sync`.
- A change the viewer's page shows gets Playwright tests in `packages/playwright/viewer`
  (tagged `@bloomery:ID`, run by the `viewer:playwright` check); the page exposes what it
  draws as `window.geoforge` for them.
- Physical constants carry units in their names (`_km`, `_m_s`, `_days`, `_ma`) and a doc
  comment with what they mean and where the value comes from.
- `bloomery check` green: formatting, code health, Clippy, unused dependencies, the spec's
  structure and traceability, and every crate's tests.
- Update `docs/TODO.md` (still needed), `docs/DONE.md` (done, with what it measured) and `docs/V2_ROADMAP.md`.
