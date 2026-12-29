# Lithosphere and mantle support: one model, checked against residual topography

- Proposal #: 0007
- Start Date: 2026-12-12
- Status: deferred
- Origin: emerged in discussion, from the error budget after the crust rework (8891e64)

## Summary

The heights stand continents on their crust by isostasy (proposal 0005) and then add about
ten separate terms for what lies under the crust: warmth by thermotectonic age, a craton's
root shift, back-arc heat, plume-head heat, the African and Pacific superswells, plume swells,
a slab sag, random basins and swells, filled sags, and (now needed for northern Tibet) plateau
mantle. Each was calibrated on end heights, so they compensate one another and for errors
elsewhere. This proposal replaces them with two products made by physics and checked against
independent observations rather than against heights: the thickness of the lithosphere
(thermal isostasy) and the mantle's support (dynamic topography). Earth's heights become the
last check, not the fitting target.

## Motivation

The regional height error on Earth's land (~200 km means, 60°S–60°N) went from 284 m at the
start of proposal 0006 to 253 m; the last dozen experiments mostly failed to beat it, and the
crust rework brought the model's crust close to CRUST1.0 while moving the heights by 2 m.
The error budget says why:

- **The crust is no longer the main cost.** Before erosion, CRUST1.0's own crust run through
  the same heights misses by 250 m, the model's crust by 284 m: ~30 m at every scale
  (347/279/214/148 m against 300/246/186/129 m at 200/500/1000/2000 km).
- **The rest is long-wavelength.** Even on CRUST1.0's crust, the error smoothed over 1000 km
  is 186 m and over 2000 km 129 m. Crust, relief and erosion do not make errors that wide;
  the lithosphere and mantle do.
- **The stand-ins catch half of it.** Earth's height beyond the crust's own isostasy matches
  continental residual topography (Stephenson et al. 2024, 1149 one-degree bins on land) at
  r = 0.83 at 3–10°. The model's height beyond its crust matches it at r = 0.49–0.60. By term:
  warmth 0.52, swells 0.48; the slab sag 0.01, the random basins −0.04, the rift lift 0.03.
- **What a better mantle would buy.** If the model's support beyond the crust matched the
  observed residual as well as Earth's does, the error at those sites would fall from 338 to
  225 m at 5° and from 333 to 196 m at 10°: a third.

Generated worlds show the same gap from the other side: land 1500+ km inland stands ~570 m
below Earth's, interior relief at 300–1000 km is about half Earth's, and the largest drainage
basins are nearly twice Earth's, because their interiors have only random swells and basins
where Earth has structured ones (swells over plumes and upwellings, lows over sinking slabs,
thin and thick lithosphere).

## Design

1. **Lithosphere** (a product, km): the thermal lithosphere's thickness per cell. It thickens
   with thermotectonic age by conductive cooling toward a cap (oceanic-like for young and
   reworked ground, ~150 km; cratons' depleted roots ~200–250 km, chemically buoyant so they
   stand near neutral: Jordan 1978); thins now behind active arcs (60–80 km: Hyndman & Currie
   2011), under plume heads (recovering with age), where stretched (by β), and under plateaus
   whose thickened root foundered (northern Tibet, the Puna: Molnar et al. 1993). Its height
   is thermal isostasy against a reference column. Replaces: warmth by age, the craton root
   shift, back-arc heat, plume-head heat, the thermal part of the stretch lift, and the
   missing plateau mantle.
2. **Mantle support** (a product, m): dynamic topography, a smooth field over 1000–3000 km
   from the mantle's density: up over upwellings and plume clusters, down over sinking slabs,
   today's and those subducted in the last ~100 Myr (their footprint following the slab's
   descent behind its trench). Replaces: the superswells, plume swells, the slab sag, and the
   random basins and swells (a small random part may stay for what tomography cannot
   resolve, scored by its own variance).
3. **Checks against what was measured, not against heights** (known cases):
   - the lithosphere against Hoggard et al. 2021's thickness (station values in the
     Stephenson et al. dataset, binned);
   - the height beyond the crust's own isostasy (lithosphere + mantle) against Stephenson et
     al. 2024's residual topography: correlation and amplitude at 3°, 5° and 10° (today
     r = 0.60/0.56/0.49);
   - the end heights, as now.
   A component that improves its own check but worsens the heights points at another
   component; none is tuned on end heights alone.
4. **Generated worlds** read the same physics from their own history (subduction events,
   plume heads, upwellings), and the realism suite (hypsometry, inland rise, interior relief
   by scale, drainage basins) is scored beside the Earth case.

Stages: (1) the residual-topography check and component dumps (the baseline above);
(2) lithosphere and thermal isostasy; (3) mantle support from upwellings and slabs;
(4) recalibrate the end heights and retire the replaced terms; (5) the generated suite.

## Findings of the stage 1 check (11 December)

Run before building stage 2 (`scripts/earthlike/diag/lithosphere_check.py`, on the 3473
one-degree bins on land with stations in the Stephenson et al. dataset, which also carries
Hoggard et al. 2021's thickness at each station):

- **The lithosphere's thickness explains little of the error.** A perfect lithosphere term
  can remove no more than a straight-line fit of the error on the measured thickness: 373 ->
  367 m at 1°, 341 -> 324 m at 5°, 350 -> 308 m at 10° (r = -0.16 to -0.27). Thermal
  isostasy at its physical slope (αTm/2 ≈ 22 m per km of lithosphere) makes the heights
  worse (356 -> 418 m at 1° on CRUST1.0's crust, chemical buoyancy offsetting 80% of a
  craton's root); the best fit wants 7–9 m/km and then matches today's warmth by
  thermotectonic age (353 against 356 m). The age already carries what the thickness knows.
- **Thin lithosphere is under-supported, as a class.** Where the lithosphere is under 110 km
  the model stands 170–440 m below what Earth needs beyond its crust; over 130 km it is
  within ~100 m. That is the part a lithosphere term would fix, and it is the 5% above.
- **The model's predictors are spent.** Over all land, the best straight-line combination of
  every under-crust predictor the model has (warmth by age, plume distance, upwellings,
  connected distance from convergence through non-cratonic ground, cratons, orogens) leaves
  182 m at 5°; the model's own terms leave 189.
- **A perfect mantle term removes at most ~12%.** The error's fit on residual topography:
  373 -> 341 m at 1°, 341 -> 300 m at 5°, 350 -> 289 m at 10°. The earlier figure (a third)
  compared Earth's own support with the residual, not the model's error.
- **Where the error is instead** (share of the regional error, ~200 km, with the signed
  mean): platforms 21% (-50 m), basement uplifts 13% (-28), cratons 12% (-69), paleo-orogens
  12% (-75), extended crust 10% (-159), rifts 7.6% (-233), plateaus 7.1% (+107), forelands
  5.8%, arcs 3.4%, collision orogens 3.2% (+150), forearcs 1.9% (-164). At active margins
  erosion strips over-thick forearcs and its full rebound lifts the arc behind (the Atacama
  forearc at 24.75°S stands 5200 m before erosion, 660 m after, against Earth's 2950; the arc
  150 km inland rises ~1000 m above its rough height).

So stage 2 as designed would be a refactor without a measurable gain on Earth. Stage 3 keeps
its case for generated worlds (structured interiors in place of random swells and basins),
with a ceiling of about a tenth of Earth's error.

Deferred (12 December). What the error pointed to instead, and was done: the crust thinning
toward the ocean (CRUST1.0's profile), coastal plains behind the shelves, erosion's rebound
kept on the land, no random basins and swells where the crust is given, PB2002's microplate
edges at their own ages and Arabia's at GPS's budget, the upper plate of the Andes' retroarc
front, and the documented Cenozoic heat under Arabia, Kenya and the Atlas: Earth's regional
error 253 -> 224 m. A lift far from active margins, a refit of the swells, and moving the
African upwelling made the heights worse or no better.

## Alternatives Considered

- **Keep tuning the terms.** Diminishing returns: each fix moves a compensation elsewhere
  (the margins that hid sea level, the thick crust that hid plateau support).
- **Import residual topography for Earth.** It would fit Earth and teach generated worlds
  nothing; it stays a check.
- **A mantle convection model.** Too heavy for a layer; instantaneous response kernels from a
  density field carry most of the long-wavelength signal (Steinberger 2016).

## Open Questions

- Data: Stephenson et al. 2024 is MIT (a binned fixture with attribution); Hoggard et al.
  2021's full grid and its licence.
- Earth's slab history: which past subduction to import (the history's events hold some).
- How much random structure generated worlds keep, and how it is scored.
