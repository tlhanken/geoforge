# Plates run forward: a generated world's present from its past

- Proposal #: 0009
- Start Date: 2026-12-18
- Status: implemented (the default method since 20 December 2026; the partition stays)
- Origin: the scorecard of 18 December (`docs/V2_REALISM.md` → *Scorecard*); `V2_ROADMAP` §9

## Summary

A generated world draws today's plates as a partition of the sphere, sets continents on
them, and then draws a past backward onto that present. Its heights, given its plates and
past, are Earth-like (the model on Earth's plates with Earth's past: regional error 220 m),
but what it is given is not: Earth has 32% of its land in active settings, generated worlds
21% (Earth at their 97th percentile), and fewer islands, less rugged land and larger
drainage basins follow. This proposal runs a world's plates forward from a supercontinent
over the last ~250 million years on a coarse fixed grid: plates rotate about Euler poles,
ridges make ocean floor, slabs consume it, continents rift apart and collide. What is left
at the end is the world's present (plates, their motions, continental and oceanic crust,
the ocean floor's age), and what happened on the way is its past, written as the past
events `geoforge-history` already compiles. Earth and worlds with painted plates keep the
backward draw; nothing downstream of the tectonics layer changes.

## Motivation

The scorecard measures 32 generated worlds and Earth the same way and asks where Earth
falls among them. Earth's heights band by band are a plausible draw (percentiles 31–84);
what falls outside comes from what the worlds are drawn with:

| Measure | Earth | Worlds (mean, 10th–90th) | Earth's percentile |
|---|---|---|---|
| Land in active settings, % | 32 | 21 (16–28) | 97 |
| Rugged land (1500 m within ~400 km), % | 27 | 21 (16–26) | 94 |
| Islands of 25 000 km² to 2.5 Mkm² | 26 | 15 (9–20) | 98 |
| Largest drainage basin, Mkm² | 5.8 | 11.5 (6.2–15.9) | 6 |
| Land draining inland, % | 24 | 10 (4–17) | 94 |

The December work found the same from the other side (`V2_ROADMAP` §8m): generated worlds
lack young, recently reworked land (20–26% of land, Earth 35%), continents on both sides
of a plate edge (9–14% of edge length, Earth 31%), plateaus ringed by young terranes rather
than cratons, and rifts that stand as high as East Africa's. Each was patched by a rule
standing in for a history: continents set on the side of their plates away from the
ridges, sutures drawn at Earth's rate, terranes accreted at today's trenches, young domes.
Each moved the worlds' height bands by about their standard error. On Earth these
features come from one cause, the plates' motion over the last few hundred million years:
Pangaea's break-up left conjugate passive margins and the Atlantic's young floor; India and
Africa's northward drift built the Alpine-Himalayan belt across Eurasia; the Pacific's
trenches built arcs, back-arcs and accreted terranes around its rim; East Africa is a
supercontinent's remnant splitting today.

The backward draw cannot make these consistent with each other: it places each kind of
event by its own rule on a present it did not make. A forward run makes them consistent by
construction.

## Design

### What runs

A new crate, `geoforge-drift`, runs plates forward on a coarse grid fixed by the body, not
by the world's width (about 1°, ~110 km cells on an Earth-sized world), so a seed gives the
same history at any resolution.

1. **The start: a supercontinent.** Continental crust of the world's share (40% of the
   surface, as now) gathered into one or two masses, with their old blocks (cratons,
   Precambrian terranes, Paleozoic sutures) drawn on them by `geoforge-history::blocks` as
   today. The ocean around them is one plate or a few, its floor of ages drawn from a
   steady spreading history.
2. **Steps of ~5 Myr.** Each plate rotates about its Euler pole; a cell takes the plate
   whose rotated material covers it. Material carries its crust type, its formation age
   and where it was at each step.
3. **Motions.** Plates move as their slabs pull them (`tectonics::motion`'s fit on PB2002,
   r = 0.74), recomputed each step from the plate's trenches; a plate without slabs drifts
   slowly. Continents never subduct.
4. **Boundaries.** Where plates part, new ocean floor of age 0 fills the gap (the ridge).
   Where they converge, ocean floor goes down under the other side (a trench, with an arc
   and back-arc behind it). Where continent meets continent, they suture: the two plates
   join, and the collision runs on at a slowing rate for ~30–50 Myr, as India's has.
5. **Rifting.** A continent splits along a path of weak ground (an old suture, a block
   edge) between triple junctions over upwellings, as Wilson cycles do: two arms open into
   an ocean, the third fails (an aulacogen). Large continents and continents over
   upwellings split more often. Microcontinents and arcs ride with their plates until they
   reach a margin and accrete as terranes.
6. **The end: today.** The last step's plates, their Euler poles and their crust are the
   world's `plates`, `crust_type` and `crust_age` (ocean floor's age from when its material
   was made; continental crust's from its blocks and terranes), resampled onto the world's
   grid, with the coastline's raggedness added at the world's own resolution as now.

### The past it leaves

Every event is written where its rock is today, through the material's path:

| Happened | Event (`past_events`) |
|---|---|
| A suture closed | Collision: the suture line, its age, the width of crust that thickened |
| A margin's slab went down | Subduction: the former trench, its upper side, from and to, its reach |
| A continent split, or an arm failed | Rift: the stretched ground, its age, β, failed or not |
| A plume head under a rifting continent | Plume head (the large igneous provinces of break-ups) |
| An arc or microcontinent welded on | Terrane: its outline, age and origin |

`geoforge-history` compiles them as it compiles Earth's (roots, thermotectonic age,
stretching, plume crust). The draws `geoforge-history::drawn` makes today (accreted margins,
interior collisions, sags, domes, plume heads) are retired for drifted worlds where the run
gives the same thing, and kept where it does not (domes over plumes the run does not track).

### Products

| Product | Layer | What |
|---|---|---|
| `drift_past` (new, stage 2) | Tectonics | The run's past on today's map, as `past_events` holds a past: its rifts (β, failed or not), its ended collisions and the sutures its supercontinent was gathered along |
| `plate_history` (new, stage 4) | Tectonics | The run's stages: per step, each plate's rotation, and the start's plates and crust; enough to reconstruct the world at any step |
| `plates`, `crust_type`, `crust_age` | Tectonics | Today's, from the run's last step (as now from the partition) |
| `past_events` | Geology | The run's past (`drift_past`) with the draws it does not give, when no past is authored |

`plate_history` exports as GeoJSON paleo-maps (coastlines and plate edges every 10 Myr), so
a world's history can be looked at and, later, edited (stage 4).

### A choice of method, and what is painted wins

The forward run is a second way to make a world's plates, beside the partition, chosen by
the tectonics layer's parameters (`method`: `partition`, the default until the run wins on
the scorecard, or `drift`). Painting stays a first-class input whichever method is chosen:

- **Painted plates and their directions** (an authored `plates` product: today's plates and
  their Euler poles) are used as given, and the run is skipped. Crust is set on them and the
  past drawn backward as now; a later stage rewinds the given motions over the last 50–100
  Myr for a recent past consistent with them (old trenches, collisions under way, the ocean
  floor's age), which known motions allow over that span.
- **Painted provinces, blocks, past events and crust** win over anything the run or the
  draws make, cell by cell, as every authored product does: a painted plateau or a painted
  stretch of old stable ground holds whatever the plates beneath it would imply.
- What is left blank is filled by the chosen method.

### Who is not affected

- **Earth** keeps its authored plates (PB2002) and imported past: its known cases do not
  move, which is this proposal's first check.
- **Painted plates** (an authored `plates` product) keep today's path: crust set on them and
  the past drawn backward.
- **Bodies without plate tectonics** never run the tectonics layer.

### API sketch

```rust
// geoforge-drift
pub struct DriftParams {
    /// How far back the run starts, Myr (Pangaea's assembly: ~300).
    pub duration_myr: f64,
    pub step_myr: f64,
    /// The run's grid, degrees: fixed by the body, never by the world's width.
    pub resolution_deg: f64,
    /// Share of the surface that is continental crust.
    pub continental_share: f64,
}

/// A world's plates over time.
pub struct Drift {
    pub start: Snapshot,
    /// Each step's rotations: plate id → (Euler pole, angle).
    pub stages: Vec<Stage>,
    pub present: Snapshot,
    pub events: PastEvents,
}

pub fn run(body: &BodyContext, seed: Seed, p: &DriftParams) -> Drift;
/// The world at `ma` million years ago (a paleo-map).
pub fn at(drift: &Drift, ma: f64) -> Snapshot;
```

The tectonics generator calls `run` when no `plates` product is authored, and resamples
`Drift::present` onto the world grid; geology compiles `Drift::events` (from the stored
`plate_history`) when no `past_events` are authored.

### Stages

1. **The kinematic core.** Plates rotate, ridges make floor, trenches consume it,
   continents collide and join; motions from slab pull. No rifting yet: the start's
   plates split a single supercontinent along drawn paths. Output only today's plates,
   crust and ages. Checks: the ocean floor's area by age falls as Earth's (about linearly to
   ~180 Ma, mean ~60 Ma); continental crust is conserved; the same seed gives the same
   world at 256, 512 and 1024; plates' sizes as Earth's (the seven largest ~80% of the
   surface). Judged on the scorecard: active settings, islands, rugged land.
2. **Events.** Collisions, subduction, rifts, terranes and break-up plume heads written to
   `past_events`; the backward draws they replace retired for drifted worlds. First step
   (19 December): the run's rifts (stretched crust, β 2), ended collisions (piled crust) and
   the supercontinent's sutures stored as `drift_past`, which replace the drawn sutures;
   subduction, terranes and break-up plume heads still drawn.
3. **Rifting as it happens:** splits over upwellings along weak ground, failed arms,
   microcontinents; a second supercontinent cycle if one run of 250–300 Myr proves too short.
   19 December: microcontinent slivers drawn off margins by slabs tried and not kept (no
   more collision front at a run's end, more broken continents); the supercontinent now
   starts round a Tethys-like embayment, its halves on two plates (collision front +50%).
4. **Editing a history:** paleo-maps exported; an authored start (a painted supercontinent)
   run forward.

Each stage on its own branch, judged by the scorecard's paired difference on 32 seeds and
Earth's known cases (which must not move). Temporary regressions are acceptable inside a
stage, as on `crust-heights`.

## Alternatives Considered

- **Keep the backward draw and add rules** (as in December): each rule moved the worlds'
  heights by about their standard error, and no rule makes the events consistent with each
  other or with the ocean floor's ages.
- **Tune the present-day partition** (put more plate edges through continents, draw more
  arcs and microcontinents): cheaper, but it reproduces the symptoms without their pasts
  (an edge through a continent with no rift history, an arc with no back-arc), and the
  heights read the past.
- **A full mantle-convection model:** physical, but far too slow, and plate tectonics from
  convection is still a research problem.
- **Run forward for Earth too:** Earth's past is better imported (published reconstructions
  and province ages), and its known cases are the fixed point that keeps the response model
  honest.

## Open Questions

1. **Where the run lives:** a new crate called by the tectonics layer as one of its methods
   (stages 1–3), or later a layer of its own before tectonics, so a painted supercontinent
   can be authored and regenerated downstream like any other layer (stage 4).
2. **How long:** one supercontinent cycle (~300 Myr) or two (~600). Older events matter for
   sutures and cratons' edges, but the backward draw already gives those on the start's
   supercontinent.
3. **How rifting starts:** Artifexian's rules (triple junctions between cratons, never
   through them) as written, or a stress proxy (slab pull on a continent's sides, upwellings
   beneath, weak sutures) of which those rules are the outcome.
4. **The start:** one supercontinent, or one to three large masses (the scorecard can say
   which gives Earth-like spreads).
5. **Painted histories:** stage 4's authored start sits beside painting today's plates and
   their directions, which stays (decided 18 December).
