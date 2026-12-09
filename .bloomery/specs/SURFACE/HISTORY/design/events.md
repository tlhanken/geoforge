# Past events

A world's past, `past_events`: a GeoJSON FeatureCollection.

## Events

Each event is a feature on today's map, longitude and latitude in degrees, its kind and
dates its properties: a craton or a terrane (an area, its age), a collision (a line, its age
and width), subduction (the former trench, the dates it ran from and to, which side was the
upper plate and how far inland its heat reached), a rift (an area or a line with a width,
its age, how far it stretched, whether it failed) and a plume head (a point, its age, its
radius and the crust it added). Any GIS opens and edits it.

## Thermotectonic age

When each cell's lithosphere was last heated or reworked, Ma: the youngest event that covers
it (subduction by when it ended, on its upper side out to its reach), and its block's age
where none does. Heat fades over ~200 km past an event's edge, a lithosphere's thickness,
rather than stepping. Cratons keep their blocks' age: a craton is lithosphere that escaped
reworking. Ocean floor carries its crust's age.

## Roots and stretching

A collision leaves a root in the continental crust along its line, across its width and
fading over ~100 km beyond (the width over which crust flexes), dated by the collision,
whatever block it sits on: the rock's age sets its base and the collision its root. Where
belts overlap, the one covering a cell most counts, the youngest of equals. A rift stretches
the continental crust it covers by its factor β, fading to 1 over ~100 km beyond its edge;
overlapping rifts multiply. Lines and rings run straight in longitude and latitude between
their vertices, as a GIS draws them.
