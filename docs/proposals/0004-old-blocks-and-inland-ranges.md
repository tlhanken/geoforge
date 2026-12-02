# Old blocks and inland ranges

- Proposal #: 0004
- Start Date: 2026-11-30
- Status: implemented
- Origin: emerged in discussion (TODO item 10, "mountains away from plate edges")

## Summary

Divide every continent into old blocks: cratons and the terranes welded to them, each with
an age and a strength, stored as a partition the geology layer makes. The blocks do not move
on their own: plates still carry them. Where a converging plate edge pushes a continent,
the weak seams between blocks and the young, weak blocks within reach give way and rise as
ranges of basement far inland (the Tian Shan, the Laramide Rockies, central Australia's
ranges), while strong old blocks stay low. The block boundaries replace today's sutures
drawn along the midline between cratons. Plateaus from light or thin blocks are a second
step, measured separately.

## Motivation

Mountains on the model's continents come only from plate edges. On Earth's real plates
(the `known_cases` Earth run, ETOPO1 alongside, 0.5° grid):

| Region | Model | ETOPO1 |
|---|---|---|
| Rocky Mountains, 38–42°N 110–105°W | 113 m | 2335 m |
| Tian Shan, 40–44°N 74–88°E | 1356 m | 1973 m |
| Mongolian plateau, 44–50°N 95–110°E | 386 m | 1620 m |
| Central Australian ranges, 25–22°S 128–136°E | 387 m | 527 m |
| Colorado Plateau | 251 m | 1873 m |
| Brazilian highlands | 80 m | 734 m |
| East African plateau | 530 m | 1330 m |
| Southern African plateau | −37 m | 1248 m |
| West Siberian plain | 924 m | 80 m |
| Canadian Shield | 155 m | 123 m |
| Siberian craton | 511 m | 437 m |
| Amazon basin | 279 m | 72 m |
| Land above 1000 m, share of land 60°S–60°N | 0.092 | 0.211 |
| Land above 500 m, share of land 60°S–60°N | 0.278 | 0.417 |

The West Siberian plain stands 900 m too high because today's suture is drawn as a belt
along the midline between two cratons, and Eurasia's midline runs through it. Real sutures
follow the outlines of the blocks they join, and Earth's inland ranges stand where those
old seams and weak young blocks were squeezed by distant plate edges: the Tian Shan by
India's collision 2000 km away, the Laramide ranges by the Farallon slab, central
Australia's ranges by stress across the whole plate.

## Design

### Blocks (geology layer, new product `blocks`)

- A partition of continental crust: each continent's cratons (as today) plus the terranes
  accreted around them, grown outward from seeds over the continent's crust. Each block
  records its kind (craton or terrane), its age (Ma) and a strength (0–1): cratons are
  strong and old; terranes younger and weaker the farther out they lie.
- Block count and size follow the world's tectonic history, not its gravity: more and
  faster plates (more collisions, more pieces) and older crust give more, smaller blocks.
  Earth-like settings give 4–8 major blocks for North America or Eurasia and 2–4 for
  Australia; the smallest blocks are about 1 million km².
- The blocks are drawn from their own seed stream (`geology/blocks`), so the plate model
  and the draws that follow it keep their v1 values where nothing else changed.
- Blocks move with their plate. They are never plates: no new boundaries, no relative
  motion, no change to `tectonics`.
- Stored as a partition with a table (kind, age, strength), so it can be exported, painted
  and imported like the other partitions; an edited block map feeds back into the rest of
  the geology layer.

### Sutures along block boundaries

- The old belts between blocks run along their shared boundaries, wandering, swelling and
  pinching as the current belts do, 300–1900 Ma old. The midline sutures go.
- A paleo-orogen keeps its place between the outermost blocks and the coast.

### Inland ranges where the push reaches weak ground

- Each convergent edge pushes into the continent behind it. The push falls off with
  distance from the edge (an e-folding of about 1000 km, up to about 2500 km for a fast
  collision like India's) and grows with the convergence rate.
- Where the push at a block seam or in a weak block exceeds that ground's strength, the
  ground rises as basement uplift (the existing `BasementUplift` province that flat slabs
  already make), its relief growing with the excess. Strong cratons stay low; seams break
  first.
- Nothing far from any convergent edge rises: the push is the only cause in this step.

### What it must reach (Earth's real plates, the `known_cases` run)

| Check | Now | Target |
|---|---|---|
| Tian Shan | 1356 m | 1500–2500 m |
| Mongolian plateau | 386 m | 800 m or more |
| Rocky Mountains | 113 m | 500 m or more (1500 is the follow-on target) |
| Central Australian ranges | 387 m | 300–900 m |
| West Siberian plain | 924 m | under 300 m |
| Canadian Shield, Siberian craton, Amazon basin | 155, 511, 279 m | stay under 500, 700, 300 m |
| Land above 1000 m, share of land | 0.092 | 0.13 or more |
| Every case that passes today | — | still passes |

On generated Earth-like worlds (`earthlike_terrain`): land above 1000 m nearer Earth's 27%
with ice (today's 8–42% spread narrowing), and Earth-like worlds keep draining as they do.

### Requirements (SURFACE/GEOLOGY, drafted for review)

- *Continents are mosaics of old blocks*: the geology layer shall divide each continent's
  crust into blocks, each with a kind, an age and a strength.
- *Block sizes follow the world's history*: the geology layer shall make more and smaller
  blocks for worlds with more and faster plates and for older crust.
- *Blocks ride their plates*: the geology layer shall leave plates, boundaries and plate
  motion unchanged by the blocks.
- *Sutures follow block boundaries*: the geology layer shall run old belts along the
  boundaries between blocks.
- *Edited blocks feed back*: when the block map is edited, the geology layer shall place
  sutures and ranges on the edited blocks.
- *The push raises weak ground*: while a convergent edge pushes a continent, the geology
  layer shall raise block seams and weak blocks where the push exceeds their strength.
- *Strong blocks stay low*: the geology layer shall not raise a craton by the push alone.
- *Inland ranges as Earth has them*: on Earth's plates the geology and elevation layers shall
  reach the targets in the table above.

### Integration

- `geoforge-geology`: blocks, block-boundary sutures, push and ranges; `VERSION` bumped.
- `geoforge-products`: the `blocks` product (a partition and its table).
- `geoforge-store`, `geoforge-render`, the report and the viewer: the new map, by the
  checklist in `docs/ADDING_A_LAYER.md`.
- Known cases: the table's checks move from gaps into cases as they pass; `docs/V2_REALISM.md`
  gets the before and after.

## Alternatives Considered

- **Blocks as plates.** Every block edge would become a plate boundary with its own motion,
  and continents would shatter into small plates. Rejected.
- **Keeping midline sutures and adding ranges.** Leaves the West Siberian belt and puts
  ranges where no seam is.
- **Noise-driven inland uplift.** Mountains with no cause, in no particular place.
- **Plateaus in the same step.** Light or thin blocks standing high overlaps with the
  dynamic topography already lifting East Africa and Brazil; both at once would count
  the same uplift twice and hide which change moved which number. Second step.
- **Widening plate-edge deformation first (the Rockies).** Part of the Rockies' miss may
  close once seams near the western margin can rise; doing both at once would hide how much.
  If the blocks leave the Rockies under ~500 m, plate-edge width is the next step instead
  of plateaus.

## Open Questions

- The push's reach and the strength scale are calibrated on the Tian Shan (strong push,
  far) and central Australia (weak push, plate-wide); the Rockies are the test, not a
  calibration target.
- Whether a weak seam should sometimes sag into a basin instead of rising (the Amazon): out
  of scope here, kept open in TODO item 10.
- Block ages come from the craton and accretion order; whether they should also set crust
  age for the resources layer (banded iron, kimberlites) is a later choice.

## Outcome

Implemented as designed. On Earth's real plates (`known_cases`, model m, ETOPO1 in
brackets):

| Check | Before | After | Target |
|---|---|---|---|
| Tian Shan | 1356 | 1504 (1973) | 1500–2500: met, barely |
| Mongolian plateau | 386 | 342 (1620) | 800 or more: missed |
| Rocky Mountains | 113 | 148 (2335) | 500 or more: missed |
| Central Australian ranges | 387 | 394 (527) | 300–900: met |
| West Siberian plain | 924 | 929 (80) | under 300: missed |
| Canadian Shield, Siberian craton, Amazon basin | 155, 511, 279 | 187, 452, 251 | stay under 500, 700, 300: met |
| Land above 1000 m, share of land | 0.092 | 0.101 (0.211) | 0.13 or more: missed |
| Every case that passed | — | still passes | met |

- The West Siberian plain's height was not the suture's: it stands on the interior swell
  (far from every slab, slow over the mantle), which the blocks do not touch.
- Mongolia's real crust is young and weak (the Central Asian belt); the model's blocks
  there are old and strong, since their ages follow distance from the plate edges.
- The Rockies stay under 500 m, so plate-edge width is the next step, before plateaus.
- The province stream still makes the four draws per craton pair the midline sutures made,
  so hotspots, flood basalts and flat slabs keep their places (on Earth's plates 96 ocean
  cells of 259,200 change by more than 50 m).
- Ranges are graded by the push: each block's range is cut into steps of excess (0.02 each,
  a full range at 0.2), and neighbouring basement uplifts round off together, so a range
  falls away from the pushing edge instead of rising whole at one height (first seen on
  generated worlds). It costs the Tian Shan box 130 m (1687 → 1557): its side farther from
  Tibet now stands lower.
- Block edges are drawn in a warped space (each place moved by noise of ~600 km features,
  up to ~400 km), so they wander instead of running straight; a cost-weighted noise had
  bent them only at its own ~1300 km scale. New draws took the Tian Shan to 1504 m and East
  Africa from 786 to 533: on Earth the inland boxes move with the random blocks, which is
  why Earth's real cratons and terranes should become an input of the known case.
- Earth's real blocks are now an input of the known case (coarse outlines of the cratons
  and the young belts), and a collision's plateau is the push's: weak ground squeezed past
  its strength by 0.3 thickens into a plateau, cratons pass the push on (a fifth the loss
  per km) and bound it, and the push bears ahead of its front. Tian Shan 1433 → 1908 m
  (1985); Mongolia 285 → 425 (1620); Tibet's northern edge 35.5 → 36.3°N (37.4).
