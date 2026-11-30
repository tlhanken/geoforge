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
stored product whose recorded provenance matches is reused; anything else is rebuilt. A
second run rebuilds nothing; reopening the world gives the same products.

## Edits

Authored products replace the generator's output; patched products are generated, patched
and fed back so the rest of their layer agrees. Downstream layers see the edit; a patch
rides on top when the layer under it regenerates.

## Determinism

The same seed makes the same products every time, for every kind of world, and the same
world at any resolution: a coarse grid agrees with a fine one averaged down to it.

## Worlds and universes

Any body of a system can be a world's focus. Bodies made in one universe directory share its
galaxy; the directory opens at its newest focus.
