# History lite: a world's past, drawn or imported

- Proposal #: 0006
- Start Date: 2026-12-08
- Status: implemented (events, roots and stretching, stages 1 and 1b; generated pasts by proposal 0009). Not kept: Earth's blocks from Hasterok's provinces (stage 2). Open: basins inside continents (stage 4), in `docs/TODO.md`
- Origin: emerged in discussion, from the error map of proposal 0005 (stage 10)

## Summary

The surface layers see only today's plates, so everything a continent owes to its past (old
belts and their roots, accreted crust, cold cratons, lithosphere heated by long-gone
subduction, stretched basins, flood basalts) is either missing or painted by hand on Earth.
History lite gives every world a past as a few stored products: blocks with kinds and ages,
a thermotectonic age, stretching, and large igneous provinces. A generated world draws its
past backward from its present plates by rules that hold on Earth; Earth imports its past
from published global compilations. The crust and elevation models read the past the same
way whichever it came from, and like every product it can be exported, edited and
re-imported.

## Motivation

After proposal 0005's stages, the mean regional height error on Earth's land (~200 km means,
60°S–60°N) is 284 m, and the three largest regions of error share one cause:

| Region | Share | Bias | What the present cannot give it |
|---|---|---|---|
| Central Asia (Mongolia, Altai, Tarim, Gobi) | 18% | −670 m | crust thickened in past orogenies; lithosphere reworked since |
| Africa (south and east) | 15% | −560 m | Pan-African belts between unpainted cratons; old plume heads |
| Western North America | 8% | −600 m | lithosphere heated by the Farallon slab, gone from today's plates |

Mongolia's and Madagascar's highlands, the Colorado Plateau's crust, and the subsiding
shelves and basins of northern Europe, West Siberia and East China are the same failure.

On Earth these have been patched by painting (the belts of stage 7) and by rules reading
only today's margins (the back-arc heat of stage 8). Generated worlds get neither: a
generated world has 9.9% of its land above 1 km where Earth has 21%, because nothing but
today's edges lifts it. Painting Earth fits Earth; it teaches the model nothing, and it is
where overfitting creeps in.

## Design

### The past is a list of events

A world's past is one product, `past_events`: a list of events, each a shape on today's map
(events stay where their ground is now; reconstructing where it was is another, larger
proposal) with a kind and its dates. Everything below is compiled from it.

| Event | Shape | Properties | It sets |
|---|---|---|---|
| Craton | area | `age_ma` | an old block, strong and cold |
| Terrane | area | `age_ma`, `origin` (arc, ocean, microcontinent) | an accreted block |
| Collision | line | `age_ma`, `width_km` | a belt with its root along the line; reworked lithosphere across the width |
| Subduction | line (the former trench) | `from_ma`, `to_ma`, `upper` (left or right of the line), `reach_km` | arc crust on the upper side; lithosphere heated out to the reach (a flat slab is a long reach) |
| Rift | area, or line with `width_km` | `age_ma`, `beta`, `failed` | stretching and later subsidence; reworked lithosphere |
| Plume head | point | `age_ma`, `radius_km`, `added_km` | flood-basalt crust; reworked lithosphere |

The product's document is a GeoJSON FeatureCollection (longitude and latitude in degrees,
the kind and dates as each feature's properties), so `geoforge export past_events` writes a
file any GIS opens and `geoforge import past_events --authored` reads it back.

**Compiling.** One pure function turns the events into fields, oldest first: blocks
(cratons, then terranes, then belts over them); the thermotectonic age, at each cell the
youngest event that reworked it and otherwise its block's age, with a soft edge so heat
fades over ~200 km rather than stepping; stretching, multiplied where rifts overlap; and
igneous crust, added where plume heads overlap. Cratons keep their age: a craton is
lithosphere that escaped reworking, and an event that destroyed one (the North China
craton) says so by repainting its block.

**Three ways to edit.** Edit the events (the usual way), in a GIS or by hand. Patch a
compiled field directly when the data is a grid rather than events (TC1's thermotectonic
ages): a patch wins over the compiled value, as edits do everywhere. Or edit a generated
past: the backward draw writes events, never fields, so an exported drawn past can have an
event moved, re-dated or deleted and be imported back.

**The past against the present.** An event is clipped to today's continental crust, and
the report lists what was clipped. A subduction event on a trench that is active today
joins today's arc.

**Where it lives.** A new crate, `geoforge-history`, holds the compiler and (stage 3) the
backward draw. The geology layer runs it and stores `past_events` and the compiled fields;
crust, geology and elevation read the fields, never the events. The geology timeline
(`geology_events`) stays what it is: a record of what the geology layer built, not an input.

### Compiled products (Geology layer, all editable)

| Product | Shape | Meaning |
|---|---|---|
| `Blocks` (exists) | Partition of `Block { kind, age_ma, strength }` | Cratons, terranes and belts; history fills what painting fills today |
| `ThermotectonicAge` | Field<f32>, Ma | When the lithosphere was last heated or reworked (orogeny, subduction behind it, rifting, a plume head); ocean floor carries its crust age |
| `Stretching` | Field<f32> β (≥ 1) and Field<f32> Ma | How far and when continental crust was thinned (rifts, margins, back-arcs) |
| `IgneousProvinces` | Field<f32>, km of added crust, with an age | Flood basalts and the crust they add (the Deccan, Ethiopia, Siberia) |
| `SubductionPolarity` | per boundary segment | Which side goes down where it is not ocean under continent (Timor) |

Each follows `docs/ADDING_A_LAYER.md`: product identity, store ranges, render ramps, report
groups, the A/B page.

### Who reads them

- **Crust** (`geoforge-crust`): base thickness from block age (as now), belts' roots,
  arc-built crust along past margins, thinning by β, crust added by igneous provinces.
- **Elevation**: warmth from the thermotectonic age instead of rock age (which retires
  stage 8's back-arc rule into a special case: subduction behind today's arcs is the most
  recent heating); subsidence of stretched crust by McKenzie's cooling curve after its
  stretching age; the craton root still from rock age.
- **Geology**: block strength for the push field from the thermotectonic age (reworked
  lithosphere is weak); sutures from belts.

### Generated worlds: a past drawn backward from the present

A forward plate simulation over a billion years cannot be made to land on today's plates
cheaply or stably. The past is instead drawn to fit the present, seeded from the world and
the episode:

1. **Continents grow outward.** Each continent (connected continental crust) gets a core
   of one or more cratons (2–3.5 Ga), wrapped by successively younger terranes toward its
   margins, today's and former ones, so age falls with distance from the core.
2. **Supercontinent cycles.** Two or three past assemblies, ~400–600 Myr apart. An assembly
   joins continents along sutures: belts between cratons, dated to the assembly, with
   their roots. Its break-up rifts margins (β, dated) and leaves failed rifts (aulacogens)
   reaching inland from triple junctions.
3. **Past subduction.** Some former margins carried arcs: their terranes get arc-built
   crust, and their lithosphere the thermotectonic age of the subduction's end. Today's
   arcs are the youngest case; a margin whose subduction ended recently (a transform that
   replaced a trench) stays hot.
4. **Plume heads.** A few large igneous provinces, some dated to break-ups (the Karoo, the
   Deccan) and placed under today's or former hotspot tracks.

The draws are coarse (blocks a few hundred km across) and everything downstream treats
them as it treats a painted or imported past.

### Earth: imported

| What | Source | Licence |
|---|---|---|
| Provinces: kinds and last orogenic event (blocks, belts, a thermotectonic age) | Hasterok et al. (2022), *Earth-Sci. Rev.* 231, 104069; Zenodo record 6586972 | CC-BY 4.0 (the Zenodo release; the GitHub repository is GPL-3.0, not used) |
| Archean cratons, with post-Archean reworking flagged | the same compilation (`cratons.shp`) | CC-BY 4.0 |
| Thermotectonic ages on a 1° grid | Artemieva (2006) TC1, *Tectonophysics* 416, 245 | to be confirmed |
| Slab geometry (flat slabs, polarity) | Slab2 (Hayes et al. 2018) | to be confirmed (USGS) |
| Subduction polarity at PB2002 boundaries | PB2002's boundary names | ODC-By 1.0 (in use) |
| Large igneous provinces | a published LIP compilation | to be chosen |

Imports are rasterised to the known cases' grids by scripts in `scripts/known-cases/`, as
the blocks and crust are today, and replace the hand-painted `earth_blocks` map.

### Stages

1. **Events and the thermotectonic age** (in, on trial). `past_events` and the compiler's
   first field; elevation's warmth and its craton root read the thermotectonic age.
   Generated worlds have no events yet (their thermotectonic age is their blocks' age, so
   their heights do not change); Earth gets a first, small set of Cenozoic events from the
   literature (the Farallon slab under western North America, Mongolia's Cenozoic
   volcanism) while its blocks stay painted. Only events younger than ~50 Myr, where the
   warmth curve calibrated on block ages and a physical cooling curve (McKenzie's ~60 Myr
   time constant) both call the lithosphere warm; older events wait for the curve to be
   recalibrated on thermotectonic ages.
1b. **Roots and stretching** (in, on trial). Collisions leave roots over whatever block they
   cross, so a block's age is its rock's and an orogeny's is its event's; rifts stretch the
   crust (`stretching`, β), which the elevation lifts by McKenzie's thermal uplift. Tried on
   the western US: the Wyoming province and Yavapai-Mazatzal crust repainted as the old
   terranes they are, the Laramide and Sevier orogenies as collisions, the Basin and Range
   as a rift (β 1.5, 17 Ma). The Rockies' crust comes to CRUST1.0's (45.9 km vs 45.6) and
   the Basin and Range's height on CRUST1.0's crust to ETOPO1's (1768 m vs 1781).
   *Tried for the rest of Earth (2026-12-09), not kept:* every province of Hasterok et
   al. (2022) whose orogeny has ended as a collision dated by that orogeny
   (`scripts/known-cases/hasterok_events.py`, ~300 events, +2.8 s per Earth run). The Tian
   Shan, Mongolia, Ethiopia and central Australia rose toward Earth's; Sundaland, Kazakhstan,
   northern Europe and the West Siberian plain rose ~500 m above it, where the old roots
   collapsed or were stretched away (the Variscides, Sundaland) or a stretched basin sank
   (West Siberia). Regional error 277 -> 293 m, so the import waits for what decides whether
   an old root survives: Earth's crust thickness or post-orogenic stretching per province.
   The GitHub copy of the provinces is GPL-3.0; fixtures come from the Zenodo release only.
2. **Earth's blocks from Hasterok's provinces,** replacing the painted map; the known cases
   re-baselined against them.
3. **Generated pasts:** cratons, terranes, sutures and rifted margins from drawn
   supercontinent cycles; the Earth-like terrain test as the check.
   *First step in, on trial:* continents grow outward at today's subduction margins (a
   terrane accreted 100–250 Ma over the upper plate's ground out to a drawn 500–1500 km),
   and only cratons keep a cold root (terranes, however old, do not; Earth's heights do not
   move, as its old terranes are cratons or reheated). Land above 1 km on seeds 42, 7 and
   2026: 11 / 2.3 / 11.6% before, 18 / 3.4 / 22% after (Earth 27% with its ice caps); the
   lithosphere under 250 Ma rises from none of the continents to 17 / 17 / 5% (Earth ~20%).
   Seed 7 stays low: a larger, wetter world (radius 7350 km, its relief scaled down by its
   gravity, its sea higher).
4. **Subsidence of stretched crust as it cools** (thermal sag basins), then **igneous
   provinces** and **subduction polarity.**

Each stage is judged on both Earth (the known cases and the error map, with constants from
the literature, not fitted to the error map) and a generated world's hypsometry.

## Alternatives Considered

- **Import a full plate reconstruction for Earth** (GPlates/EarthByte models): the most
  complete past, but large, and it gives plate motions, not the products the surface needs;
  deriving those is this proposal's work anyway. Usable later as another Earth source.
- **Simulate the past forward for generated worlds:** physical, but it cannot be steered
  onto today's plates and costs far more than a backward draw.
- **Keep painting Earth:** cheapest, and it already paid for Central Asia, but it fits
  Earth without teaching the model, and generated worlds gain nothing.
- **Do nothing and tune today's rules:** each rule that reads today's plates (stage 8's
  back-arc heat, stage 9's slab reach) stands in for a piece of the past and trades one
  region's error for another's.

## Open Questions

- The warmth curve (fading from 150 to 450 Ma) was fitted with block ages, which are rock
  ages and older than the heating they stand for; on thermotectonic ages it should fade
  faster. Refit it on CRUST1.0 once Earth's thermotectonic ages are imported (stage 2),
  against McKenzie's cooling as the physical prior.
- TC1's and Slab2's terms of use; which LIP compilation, and its licence.
- How Hasterok's province classes map onto block kinds and strengths, and how coarse a
  rasterised province map may be before small terranes vanish.
- Whether the thermotectonic age should drive strength in the push field at once, or only
  heights at first (two changes at once confound the known cases).
- How many supercontinent cycles a generated world needs, and whether worlds without plate
  tectonics (rigid lids) get a past of their own kind.
- How an edited past interacts with an edited present (a user repainting both).
