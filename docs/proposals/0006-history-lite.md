# History lite: a world's past, drawn or imported

- Proposal #: 0006
- Start Date: 2026-12-08
- Status: draft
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

### Products (Geology layer, all optional inputs, all editable)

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

1. **Thermotectonic age.** The product; Earth's from Hasterok's last orogenic events (or
   TC1); generated worlds' from today's plates plus drawn past subduction; elevation's
   warmth reads it (stage 8's rule becomes its youngest case).
2. **Earth's blocks from Hasterok's provinces,** replacing the painted map; the known cases
   re-baselined against them.
3. **Generated pasts:** cratons, terranes, sutures and rifted margins from drawn
   supercontinent cycles; the Earth-like terrain test as the check.
4. **Stretching and subsidence,** then **igneous provinces** and **subduction polarity.**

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

- TC1's and Slab2's terms of use; which LIP compilation, and its licence.
- How Hasterok's province classes map onto block kinds and strengths, and how coarse a
  rasterised province map may be before small terranes vanish.
- Whether the thermotectonic age should drive strength in the push field at once, or only
  heights at first (two changes at once confound the known cases).
- How many supercontinent cycles a generated world needs, and whether worlds without plate
  tectonics (rigid lids) get a past of their own kind.
- How an edited past interacts with an edited present (a user repainting both).
