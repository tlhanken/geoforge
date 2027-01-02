# The page

A universe directory seen in a browser.

## Navigation

The page shows the scene at the address in its link (`#at=ADDRESS`, with `&stars=1` for the
stars around a system, `&map=NAME` and `&flat=1` for a body's map), or the home galaxy when
the link has none, and keeps the link in step with what it shows, so the browser's Back and
Forward and shared links work. Breadcrumbs lead from the universe down to the scene shown;
Escape goes up one. An address that cannot be shown is explained in the tip and the scene
stays. While a scene or a map is on its way the page says so.

## Search

Typing lists the matching names, each with its kind and a note; an address typed in is a
match too. Clicking a match or pressing Enter opens it. When nothing matches the list says
so and suggests an address.

## The sky

The universe is its galaxies as points in their colours, the home galaxy and the big ones
labelled, Seyfert nuclei and quasars ringed in violet. A galaxy is clouds of old and young
stars with gold marks on its made systems, its globular clusters, its centre and the nebulae
round its home star. The stars around a system are drawn by kind and brightness: systems
with open water circled, green where temperate and blue elsewhere; systems with a fictional
material marked in its colour; the nearest nebulae listed, each telling its facts until
Back, and standing behind the stars as glows as wide as they look. The nearest systems with open water, any temperate ones first, are listed with how far they are, and a
button, here and in a system, leads on to the first not yet been to. The side panel counts what is shown.

## Picking

Resting the pointer on something drawn names it in the tip; clicking it opens it: a galaxy,
the stars around a made system, a star's system, a body.

## Systems

A system is its stars, each body as a globe in true colour, each orbit as a loop, moons on
rings by their planet and belts as bands. Distances are squeezed (√ of AU). A planet's rings
lie in its equator, in bands as its optical depth makes them; they are drawn in the system
and up close. The focus is marked ★. A system's fictional finds are listed, each leading to
its body.

## Bodies

A body is a turning globe in true colour, made or not, a generated one first facing its
widest land; the globe stops turning when touched, and a button or the space bar turns it
again. A generated body offers each of its maps by a short name, grouped by what is looked for (the
report's menu), an overview first, the arrow keys stepping through them in that order, on the
globe or laid flat as a map (G and M), with the map's key beside it; its coastlines, rivers and lakes,
plate boundaries, states' borders, roads, clouds (lit as the ground is) and a grid of latitude and longitude can be laid over any
map, on globe or map, and stay as maps change; its greatest cities, its forts and holy places and its
giant deposits are pinned and named under the pointer, larger from near by. The names of its seas, lands, mountains,
lakes and great rivers are written over it, waters in slanted letters, the greatest first and none over another, more
of them the nearer it is seen; over a map of cultures, states or faiths the names are of who holds the land. Only what the body has is
offered.

A generated body's past is a list, one for each layer that tells of it, the oldest first; an event
pressed leads to where it was.

A click on the globe or map, though the hand slips a little, picks the place there; so does naming
one in the panel's box, which says so: a latitude and longitude, a city, or a sea, land, mountains, lake or river. The place is pinned and the
panel tells what every layer holds there, the map shown marked; what cannot be read says why, such
as layers not generated yet. The place stays pinned as maps change, until cleared. Fictional deposits are pinned where they are, on globe
and map. A body not made can be made, and a made body generated in the background, the panel
saying so until every layer is offered.

## Animals

Animals have one map and one panel, whatever their number. A drop-down with a search bar lists them in order of name, each with
its sort, and finds them by either. The one chosen is shown by its range, with what it is like below, and the first line goes back to them
all. A place picked, over any map, has such a drop-down of those that live there, each with how common it is. However many animals there
are, the panel shows one line for each list. The arrow keys, Enter and Escape work in it.

## Painting

A generated body can be painted, on its globe or its flat map: kinds of ground, each saying how
it stands and with a slider where a setting shows, and heights raised, lowered, levelled or
smoothed; the tools are grouped by what they are for, and Paint opens with the one for the map
shown. An eraser takes paint off, showing where the world is painted. The brush is a ring
as wide on the ground as it says. A drag paints; with Shift, the right button or the Move tool it
turns the globe.

Plates are painted over their own map, each with an arrow at its middle: dragging one sets
which way and how fast its plate goes, and brushing elsewhere gives ground to the plate first
touched, or to a new one. The arrows are the server's, as the strokes so far leave them; it
says too when the plates are painted so far anew that the world's past no longer fits.

Any map of one number a place is raised, lowered, set, levelled or smoothed over itself, within
its ends. A tool that has a map of its own brings it up, and the one before comes back after.

A map of kinds is brushed with one of its kinds, and winds and currents the way the stroke goes, at a
chosen speed. Rivers are drawn from spring to mouth and roads from town to town, as lines; rivers are
dried up under the brush and a road is taken away by a press.

An animal chosen from the same drop-down is brushed on where it lives or off where it does not, over its range.

The regions of a map (states, faiths, watersheds, lakes, old blocks) are given ground by brushing from
one; a new one is brushed on, with what is said of it in a form, and a press on one brings up what is
said of it to be changed. The server says what may be said, and within what ends.

Peoples are given land from their own by brushing, a new one is brushed on with a name, a naming
style, a living and what it can do, and a press changes one, with all its family if wanted.

Towns, homelands, forts and holy places, and giant deposits are pins: dragged to move them, picked to change or remove them, and new ones
set down with a press. A drag on none turns the globe. The world can be told to draw its homelands
itself again. A world's timelines are records of what its layers did, read and not painted.

Strokes show at once as a tint and are kept, body by body, until they are applied, undone or
discarded. Applying sends them, and the map of the rough heights shows the new ground as soon
as it is made, while climate, rivers and biomes follow. Removing all paint is asked twice.
Escape closes painting.

## What is drawn

The page exposes its three.js scene and state as `window.geoforge`, for its tests and the
browser's console.

## Drawing

A frame is drawn only when something changed: the camera, the scene, a texture arriving, or
something moving on its own. Labels are moved, not rebuilt. A scene left frees what it held on
the graphics card.

## The night sky

From a place on a made body the sky stands over the place's horizon: its stars by brightness
and colour, its constellations named, the galaxy's glow, other galaxies, nebulae and
clusters as faint patches, and the system's stars, planets and moons where they are that
day, the ones up listed. The hour turns the sky about its pole as the world turns, played or
set by hand (space plays, the arrow keys step half an hour), and the date is chosen ([Dates](#dates)); daylight washes the stars out and twilight
brings them back. Dragging looks around and scrolling zooms; the sky leads back to the body.

## Dates

The sky and the weather share one date, chosen in boxes for the year and the day, counted in the
world's own days or in Earth's; a world of the Solar System takes a real date in place of Earth days.
Buttons step it by a day or by thirty, of the days counted in, `[` and `]` by one, and one leads
back to the present. Both ways of telling the date are always shown, and the link carries it.

## The weather

A generated body with a climate shows its weather on a date: the day's weather map over the globe or
the flat map, with its isobars, rain, fronts and storms, the storms named and listed. Picking a place
tells its next ten days: highs and lows, rain or snow, wind and what else they bring; a day picked
in the list becomes the date. The weather and the sky of a place lead to each other, and back to
the body.
