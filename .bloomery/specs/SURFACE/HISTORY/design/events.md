# Past events

A world's past, `past_events`: a GeoJSON FeatureCollection.

## Events

Each event is a feature on today's map, longitude and latitude in degrees, its kind and
dates its properties: a craton or a terrane (an area, its age), a collision (a line, its age
and width), subduction (the former trench, the dates it ran from and to, which side was the
upper plate and how far inland its heat reached), a rift (an area or a line with a width,
its age, how far it stretched, whether it failed) and a plume head (a point, its age, its
radius and the crust it added). An area may also be given as points, each covering the
event's radius or half its width round it. Any GIS opens and edits it.

## Outlines

An event given by a point, points or a line has no smooth edge: how far it reaches strays about its
radius or width all round it, by half as much again or more, in lobes of every size. The straying
is the event's own, from its place and age, so every layer that reads it sees one outline. A plume
head is a dome: whole within 0.6 of its reach and fading over three-quarters of it more. An area
drawn as an outline is kept as drawn.

## Thermotectonic age

When each cell's lithosphere was last reworked, Ma: the youngest event that covers it and
rebuilt it (a collision, an accreted terrane, subduction by when it ended, on its upper side
out to its reach, an active rift), and its block's age where none does. A plume head and a
failed rift leave it its age: their heat is gone in ~60 Myr (McKenzie 1978), and young plume
heads stand over plumes still rising (Ethiopia over Afar). What heat a plume head still
gives is its own: `exp(−age / 62.8 Myr)` of full warmth under it, fading over ~200 km past
its reach. A failed rift older than 20 Myr, and the thinned ground ~100 km past it, is a sag
sediment has filled to its outlet, the sea (Earth's intracratonic basins stand on land: the
Congo, the Paraná, West Siberia). Heat fades over ~200 km past an event's edge, a
lithosphere's thickness, rather than stepping. Cratons keep their blocks' age: a craton is
lithosphere that escaped reworking. Ocean floor carries its crust's age.

## Roots and stretching

A collision leaves a root in the continental crust along its line, across its width and
fading over ~100 km beyond (the width over which crust flexes), dated by the collision and
carrying its optional root thickness (`root_km`) when given,
whatever block it sits on: the rock's age sets its base and the collision its root. Where
belts overlap, the one covering a cell most counts, the youngest of equals. A rift stretches
the continental crust it covers by its factor β, fading to 1 over ~100 km beyond its edge;
overlapping rifts multiply. Large `MultiPoint` footprints group their points into internal
spatial caps for fast evaluation while remaining a single event. A plume head adds its `added_km` of crust across its reach
(flood basalts and the magma ponded under the crust), fading over ~100 km beyond;
overlapping heads add up. Lines and rings run straight in longitude and latitude between
their vertices, as a GIS draws them.

## Drawn pasts

A world given no past draws one backward from its present, from its seed. Continents grow
outward at their subduction margins: on each convergent edge where continental crust
overrides ocean floor, the upper plate's continental ground within a drawn reach of the
trench (500 to 1500 km, from an arc's own width to a broad accretionary orogen's) is a
terrane accreted within the present cycle (100 to 250 Ma, as the Cordillera's, the Andes'
and Tibet's were), written as points ~150 km apart. Continental interiors hold what Earth's
do, at Earth's rates for their area (times the world's tectonic vigour: a hotter interior
has more of each), each placed on continental crust: plume heads, one per ~19 million km²
(about ten large igneous provinces reached Earth's ~190 million km² of continent in 300 Myr:
Siberia, Karoo, Paraná, the Deccan, Ethiopia), 0 to 300 Ma, heating 500 to 1000 km round
them (a head flattens to ~2000 km across under a plate: Campbell & Griffiths 1990) and
adding 2 to 6 km of crust there, rising where plumes do, round the mantle's upwellings
(Earth's large igneous provinces erupted over the edges of its two deep hot piles, Burke &
Torsvik 2004; its young domes all stand on the African one): kept with a chance falling off
as a Gaussian 45° wide in the angle to the nearest upwelling, widening by 0.25° a Myr as the
plates carry older heads away; young domes, one per ~47.5 million km² (four heated Earth's
continents in the last 20 Myr, heads spreading under lithosphere thinned to 60–80 km that
erupted little: Mongolia's Hangay, Arabia's harrats, the Kenya dome, the Moroccan hot line),
5 to 20 Ma, heating 500 to 700 km round them, adding no crust, placed as plume heads are;
and failed rifts, one per ~13 million km² (Earth's large
intracratonic basins, most over failed rifts: West Siberia, Dniepr–Donets, Illinois,
Amazonas, Congo), 250 to 550 Ma so their heat is gone and their thinned crust has sagged,
stretched by 1.2 to 1.6 along a line 600 to 1800 km long, each half turning up to 60° off
straight, and 250 to 500 km wide; and the
sutures of oceans closed since the Cambrian, one per ~7.5 million km² (Earth's continents
hold eleven from 60 to 250 Ma: the Sevier and Laramide, Mongol–Okhotsk, Verkhoyansk–Kolyma,
Qinling–Dabie, the Cimmerian, the Cape Fold Belt...; and about as many again per Myr from 250
to 540 Ma: the Variscan, Alleghenian, Uralian, Caledonian, Tien Shan and Lachlan belts...),
60 to 540 Ma, belts 200 to 600 km across along a line 500 to 2500 km long, whose heat and
roots lift the younger ones still. Plume heads
swell an interior and sags floor its basins: the swells between basins split a continent's
drainage as Africa's do. Each drawn event takes its own random stream from the world's seed
and its place from points drawn evenly over the sphere until one falls on continental crust,
so the same seed draws the same past at any resolution (a coast a cell over moves no other
event). The drawn past is stored like a given one, to export, edit and import.

## Drifted pasts

A world whose plates ran forward (the tectonics layer's `drift` method) takes the run's own
past and draws only what the run does not give: the run's rifts (rifted margins and
triple-junction failed rifts), its collisions and the sutures its supercontinent was gathered
along stand in for the drawn sutures; accreted margins, plume heads, young domes and the
failed rifts older than the run (every drawn one, 250 Ma or more) are drawn as for any world
given no past.
