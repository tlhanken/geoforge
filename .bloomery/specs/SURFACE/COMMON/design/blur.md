# Blurs

Spreading a field over a distance.

## Reach

A blur spreads a field over a reach in km: (reach / spacing)² passes of neighbour averaging.
On a grid finer than half the reach the passes run on a latitude–longitude grid of two cells
per reach, over the area-weighted means of the cells in each, and every cell reads the
result back bilinearly; so a blur gives the same field, at the same cost, at any resolution,
and keeps the field's mean.
