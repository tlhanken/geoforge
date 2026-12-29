# Plates

The plate model of a world with plate tectonics.

## Motion

Each plate turns about an Euler pole chosen to reproduce its seed velocity at its centre:
speed and direction exactly. Convergence at a boundary is derived from relative plate
velocity and never stored. Slabs drive plates (Forsyth & Uyeda 1975): a drawn plate keeps
its drawn direction, but its speed is 1.4 cm/yr plus 27 cm/yr for the share of its edge (by
length) where its ocean floor sinks under its neighbour, times the square of the world's
tectonic vigour, at most the drawn maximum: Earth's plates over 5 million km² go so in the
hotspot frame (PB2002 and HS3-NUVEL1A, r = 0.74: the Pacific, 29% of its edge sinking, 10.5
cm/yr; Eurasia, Africa and Antarctica, almost none, 1.5 to 2). At a convergent edge the side
with less continental ground there sinks; continent against continent, neither: the buoyant
crust resists as much as any slab still hanging there pulls, so collisions close at a few
cm/yr (India–Asia ~4, Arabia–Eurasia ~2), and Earth's plates fit better so (r 0.72 on
PB2002's classes, 0.70 with half the edge's pull to each side).

## Boundaries

Boundaries are classed convergent, divergent or transform by relative motion across them,
with rates in cm/yr, for each stretch and for each of its cells (normal convergence falls
where the boundary turns along the motion); their lengths are geodesic.

## Crust

Continents ride inside plates: the largest plate, the smallest, and others until they cover
about 30% of the surface are purely oceanic (Earth's Pacific, Nazca, Cocos, Philippine Sea
and Caribbean plates cover about a quarter), and each other plate carries one continent, a
blob set off its middle, over part of its area, its edge as ragged as Earth's (its ground
above −2 km lies 34% within 300 km of its edge: peninsulas, gulfs, inland seas): off the side away from the plate's
ridges where it has them, as a continent rifted from them would be, so the ocean floor
behind it ages from the ridge to its passive margin (the Atlantic's) and its leading edge
meets the plate's other edges (the Americas' Pacific coasts). Continental crust covers about
40% of the surface, as Earth's does (its ground above −2 km), so a continent fills only part
of its plate and ocean floor lies between it and most of the plate's edges: its passive
margins. Continental crust ages inward from its plate's edges, by area, as Earth's
continents divide: the quarter nearest the edges Phanerozoic (100–540 Ma), the next half
Proterozoic (540–1700 Ma, as most of Earth's terranes are), the innermost quarter the old
cores its cratons hold (to 3500 Ma); on a world of another age, those ages scaled by its
system's age against Earth's 4.57 Gyr.

## Methods

A world's plates come one of two ways, chosen by the layer's `method`: run forward from a
supercontinent (`drift`, the default; proposal 0009), whose end gives the plates, their
motions, which crust is continental and the ocean floor's age; or drawn as today's partition
(`partition`), with continents set on the plates. Both stay: the run makes worlds from a seed,
the partition takes a plate map painted afresh.

Edits to a run's world keep the run. Plates that keep at least half of the run's plate map
(by area, plate for plate) are an edit of it: the run's continents, ocean floor and past
stand, under the edited plates and their motions. Continental crust that shares at least
half its area with the run's continents (as the share of the two together) is an edit of it:
the run's plates and past stand, and the ocean floor keeps the run's ages where the run had
ocean floor. A plate map or continents painted afresh are taken the partition's way: painted
plates are used as given with continents set on them, painted continents get partition
plates, and the run's past, which describes another world, is not kept.

A run stores the past it made (`drift_past`: its rifts, collisions and the supercontinent's
sutures on today's map), which the geology takes for the world's past where none is given.
