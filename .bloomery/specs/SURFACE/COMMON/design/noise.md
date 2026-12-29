# Noise

The seeded noise that terrain is drawn with.

## Lattices

Noise is drawn at any point of the sphere from random values on a lattice, summed over octaves each
about half the size and half the strength of the last; ridged noise has a sharp crest wherever its
values cross zero. Each octave's lattice is turned its own way, and none lines up with the poles, the
meridians or another's, so nothing drawn by noise runs straight or meets at right angles.
