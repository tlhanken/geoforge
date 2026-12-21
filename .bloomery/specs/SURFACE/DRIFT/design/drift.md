# The run

## Start

The run starts a few hundred million years ago on a grid of about 1° fixed by the body,
never by the world's width. Continental crust of the world's share stands as one
supercontinent, gathered from a few continents round its middle, with a wandering edge (its
old sutures long closed, wandering round the continents' promontories), closed round an
ocean it has not yet consumed: an embayment 15° to 35° in radius reaching in from its edge, as
Pangaea closed round the Tethys. Its halves either side of the embayment's axis are two
plates welded at its back, as Laurasia and Gondwana were, and the embayment's floor rides
one of them and sinks under the other's shore. The ocean around is cut into plates, each a
seed's Voronoi cell bent by noise, that close on it, sinking under its margins as
Panthalassa's floor sank under Pangaea's. The ocean floor's age grows with distance from the ocean plates'
edges, as from ridges.

## Steps

Each plate carries its crust in a frame of its own and turns about its Euler pole, so a
continent keeps its shape however far it travels; crust changes only at plate edges. Each
step, every cell takes the crust that turns onto it: continental crust before ocean floor,
so continents never sink; where two plates' floors overlap, the plate whose floor there is
older on average sinks along the whole of their trench; where continents overlap, the one
already there holds and the other shortens, its crust volume (area times thickness) piled onto
the holder's cells weighted by their spherical areas: continental crust thickens to at most
twice its usual (Tibet's ~70 km), and what more comes spreads outward through the continent,
as a plateau grows behind a collision. A gap between parting plates fills with new floor of
the nearer plate, aged by how far it lies from the plate's old edge, except that a continent
rifting stretches before it breaks: the first cell it opens beside a continent of its usual
thickness shares that continent's crust volume across both cells (conserving volume across
latitudes), both thinned to a stretched edge (a rifted margin, or a failed rift's basin), and
floor forms beyond. A gap of a few cells inside a plate or along a converging edge is a cell
the turning skipped: it shows the crust the plates beside it hold nearest its place in their
own frames, but none is made for it, so turning never adds crust; a small gap between parting
plates fills with new floor. Floor under another plate's crust is gone; continent shortens
only where the plates close.

## Motions

Each plate turns toward the motion its edges call for, over about 15 Myr: forces are
integrated along cardinal shared cell boundaries weighted by their true spherical meridian
and parallel lengths. A slab pulls its plate toward its trench and draws the plate above it
there too, more weakly (trench suction); a ridge pushes the plates either side apart;
continents pressing together push their plates apart. The pole follows the net torque, and
the speed the slab-pull fit on Earth's plates for the share of edge sinking, plus a little
for the share above slabs, tapered only when opposing edges cancel out (a supercontinent
ringed by trenches barely moves until it rifts) while allowing asymmetrically pulled plates
to reach their fitted speeds. A fresh rift's extra opening velocity fades smoothly to zero
over its opening span.

## Between steps

Two plates whose continents have pressed together until ~3 million km² of crust has
shortened (about what India has against Asia) join, their accumulated shortening decaying
gradually rather than resetting on a single-step gap: the smaller is written into the larger's
frame, and the two turn as one, weighed by area; the meeting is kept with its date. A
continent of 20 million km² or more rifts now and then, the larger and the higher the world's
tectonic vigour the sooner (Pangaea's ~200 million km² within ~30 Myr at Earth vigour), at
most one a step, leaving each side at least three tenths of it. Following the Wilson cycle, a
rift nucleates at an interior triple junction (preferring old block sutures or collision
seams) and traces three cost-weighted shortest paths ~120° apart to the coast, taking low
cost along old sutures and high cost across craton cores so rifts follow weak seams around
cratons rather than bisecting them. The balanced two-arm pair of lowest cost opens for 50 Myr
about a pole on the rift's line 25° past the continent's end, while the third arm stalls
inland as a failed rift (aulacogen), stretching its belt (β ≈ 1.4) and banking the displaced
crust onto its flanks so continental volume stays conserved. While plates are fewer than wanted, the largest ocean plate splits along the
line, of a dozen bent as a rift's, that passes furthest from any continent it carries; if no
nearly pure ocean plate remains, a mixed plate splits cleanly through its ocean floor without
cutting its continent. A plate is one body: a piece of it apart from its largest, under
~1 million km² (a sliver its turning left behind), goes to the plate it borders most; a plate
under ~1 million km² joins its longest neighbour.

## The end

The last step is today: its plates, their Euler poles, which crust is continental and how
thick, and the ocean floor's age. A world's grid reads them between the run's cells, through
a smooth warp of the sphere of about a cell that never folds: continental where the run's
continental crust, smoothed over a cell, passes a threshold that wanders finely, so a coast
follows the run's shapes without its cells' steps and wanders at the world's own resolution;
of the plate most of the sixteen cells round it hold, weighed by a cubic spline, so a plate's
edge shows neither a cell's step nor a stray cell; a seed gives the same world at any width.
The past's events lie where the world reads the crust they mark.

## The past it leaves

The run writes what it did where its crust lies today, as events of a world's past (as
`past_events` holds them): each rift's stretched crust a rift, its β how far it thinned (a
stretched edge at half its thickness, β 2), its age when it stretched, failed where no ocean
floor lies within two of the run's cells; each collision's piled crust a collision, its age
when it last piled and the crustal root thickness it piled (`root_km`, 10–30 km scaled by
mean thickening above usual crust), wherever its piling ended at least 10 Myr before the end
or its plates have already joined (so no plate edge lies within two cells; collisions still
pressing along a live plate edge are left to today's plate edges, which the geology builds as
it builds any); and the seams between the supercontinent's continents that no rift parted and
no collision piled, the sutures it was gathered along, each pair's drawn 10 to 80 Myr before
the run began (Pangaea's Variscan, Alleghenian and Uralian belts), 300 km across. Each
connected rift, collision or suture is written as one `MultiPoint` event at the run's cells
rather than tiled into overlapping pieces, so a single rift's stretching never multiplies
against itself.
