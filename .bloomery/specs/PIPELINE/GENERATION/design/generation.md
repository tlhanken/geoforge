# Generation

Runs the surface pipeline over a world directory.

## Layer selection

A layer is a slot with implementations in order of preference; the first whose preconditions
hold for the body fills it, and implementations of one layer make the same products. Every
layer has an implementation; names are unique and match their serialised form. Earth gets
plate tectonics and every layer but bands; Mars the rigid-lid generators; a giant bands
alone.

## Applicability

A layer whose preconditions fail does not run and does not error: the plan records why it
does not apply. A pulsar's planet runs end to end, every layer either run or skipped with
its reason.

## Provenance

A product's hash covers the implementation and its version, the root seed, the body, the
grid, the parameters, its sources and edit files, and the provenance of every input. A
stored product whose recorded provenance matches and whose contents are whole is reused;
anything else is rebuilt. A
second run rebuilds nothing; reopening the world gives the same products.

A generator that makes something else of the same inputs carries a new version, so that worlds
already made are made again. What every generator makes of small worlds of each kind is recorded
with its version, and a record that differs under the same version by more than the last digits,
which compilers round otherwise, fails the check.

## Settings

A world keeps the settings it was made with, to be changed by hand. A build with other settings
than the one that made the world still reads them: a part the world does not say is as in this
build, one this build does not have is left out, and generating tells both, and every setting
kept that is not this build's own. A setting that means nothing is refused by its layer's name.

## Edits

Authored products replace the generator's output; patched products are generated, patched
and fed back so the rest of their layer agrees. A layer's edits are made in the order its
products come from each other (its generator says which), the layer rebuilt between them, so
an edited product and one made from it can both be edited. Downstream layers see the edit; a
patch rides on top when the layer under it regenerates.

Every product that others are made from can be painted, and what is made from it changes: a
painted range stands as high as its kind, a painted belt under a painted range keeps both.

## Painting

Brush strokes become the same edits an exported map brings back: they are drawn on the maps as
the world made them with its edits on top, and what differs from the made maps is the edit. So
strokes add to edits whether or not the world was generated with them, erasing gives back the
made ground exactly, and paint all erased is no edit at all. A product reset goes back to
the one the world made at once.

A world shaped by plates offers kinds of ground; every world with maps of numbers offers those.
Plates change hands and are driven as ground is painted, and what is made from them follows:
their edges, and the ranges, trenches and rifts along these. The continents stay where they are.
A world tells which way its plates go with strokes not yet kept, changing nothing.

Painted ground brings its own crust, so land painted at sea neither moves the plates nor
redraws the continents' past, and the rest of the world stays but for the sea finding its
level.

## Determinism

The same seed makes the same products every time, for every kind of world, and the same
world at any resolution: a coarse grid agrees with a fine one averaged down to it. A quick
world's climate, on a coarse grid of its own, is the full one's.

## Worlds and universes

Any body of a system can be a world's focus. Bodies made in one universe directory share its
galaxy; the directory opens at its newest focus.
