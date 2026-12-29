# Earth-like suite and Earth error map

Measures how Earth-like generated worlds are, and where the model misses Earth on its real
plates. Nothing here is fitted to; it is how changes are judged.

- `scorecard.sh BIN LABEL [N]` — the scorecard: N worlds at 512 (default 32, ~8 min), each
  measured by `scorecard.py measure` (heights, ruggedness, plateaus, islands, active
  settings, drainage, big rivers, rain, deserts), then `scorecard.py compare` against Earth
  (`earth_scorecard.json`: ETOPO1 with the observed climate through the model's hydrology,
  at 512, and the model on Earth's plates for active settings): the worlds' mean and its
  standard error, their 10th–90th percentile, and Earth's percentile among them. Earth is
  one draw, not the target mean: a measure where Earth falls outside the worlds' 10th–90th
  is a bias. `scorecard.py diff earth_scorecard.json DIR A B` pairs two versions seed by
  seed (worlds differ by their plates far more than versions do), and `scorecard.py sheet`
  draws shaded relief and biomes of Earth and the worlds for a look. `METHOD=partition` draws
  the worlds' plates as a partition instead of running them forward (the default); `KEEP=1`
  keeps the worlds; `SCORE_DIR` is where the measures go.
- `../drift/`: `frames.py` (paleo-maps) and `masses.py` (continents at a run's end) read the
  frames the drift crate's `drift_report` example writes.
- `suite.sh BIN LABEL SEED...` — makes Earth-archetype worlds (1024 wide) with the `geoforge`
  binary BIN, writes `$SUITE_DIR/LABEL-SEED.json` (metrics) and `.relief` (interior relief by
  scale), and deletes each world. `TOMLSED` applies a sed expression to `world.toml` first.
- `suite_cmp.py SEEDS LABEL...` — means over seeds (comma-separated), beside Earth's
  (`earth_reference.json`, the same metrics on ETOPO1 through the model's hydrology).
- `many.sh BIN LABEL WIDTH SEED...` and `many_eval.py SEEDS LABEL...` — many cheaper worlds
  (16 at 512 take ~4 min) for a change that reshapes them: worlds differ by their plates
  (one's bands sit 14 from Earth's, another's 49), so a mean over five says little. Per
  world: the bands' L1, the share of land in active settings, the sea's level.
- `suite_metrics.py WORLD...` — land share, land above 1 km, mean land height, largest
  drainage basins and their share of land and of their continent, mean height by distance
  inland, share of coast near active belts.
- `bandrelief.py [--stable] WORLD...` — interior relief at 100 / 300 / 1000 / 3000 km scales.
- `coastplate.py`, `inland_diag.py`, `platemap.py` — coast-to-plate-edge distances, inland
  profiles split by active and passive coasts, a map of plates and the five largest basins.
- `errmask.py OUT.png` — the model on Earth's plates (`KNOWN_CASES_DUMP=1` known cases'
  `tectonics_elevation.f32`) against ETOPO1: the regional (~200 km) error and its largest
  regions.
- `sea_errmask.py OUT.png` — the same under the sea: the error by depth, by ocean-floor age
  and by region, regional and per cell.
- `heightmaps.py OUT_DIR` — real and model heightmaps, their difference, hypsometry and
  summary numbers.
