# Diagnostics on Earth's plates

Run the Earth known cases with dumps first (`KNOWN_CASES_DUMP=1 cargo test -p
geoforge-pipeline --release --test known_cases -- --ignored earth_tectonics --nocapture`);
these read `target/known-cases/` and the fixtures, 720x360.

- `step_table.py LABEL=elev.f32 ...` regional |error| by continent and at named spots, for
  saved elevation dumps side by side.
- `edge_table.py LABEL=elev.f32 ...` height and land share by distance from the crust's
  edge (Earth's 2 km one-degree isobath), both sides, and the shelf and slope shares.
- `crust_err.py [thickness.f32]` model crust against CRUST1.0 by province.
- `crust_by_age.py` CRUST1.0 by block age where the model's crust is its block's base.
- `collisions.py [elev.f32]` Earth's past collisions: crust and heights inside each belt.
- `ttage_resid.py [elev.f32]` Earth minus model by thermotectonic age on flat-segment crust.
- `pits.py LABEL=elev.f32 ...` land in closed depressions (priority flood from the sea).
- `gen_prov.py WORLD` a generated world's heights by province in inland-distance bins.
- `residual_test.py BINNED_1DEG.dat [elev.f32]` the heights beyond the crust's own isostasy,
  Earth's and the model's, against continental residual topography (Stephenson et al. 2024,
  MIT; `BINNED_RESIDUAL_ELEVATION/binned_res_topo_1_deg.dat` from
  github.com/sstephenson2/global-residual-topography) at 1–10°.
- `lithosphere_check.py POINTWISE.csv [elev.f32]` the most a lithosphere or a mantle term
  could remove from the error: the error at stations against their measured lithosphere
  thickness (Hoggard et al. 2021) and residual topography, and the support beyond the crust
  by lithosphere thickness (`POINTWISE_RESIDUAL_ELEVATION/res_topo_pointwise.csv`, same
  repository).
