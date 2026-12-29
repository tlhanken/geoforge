# Draws

A draw sequence is a pure function of its seed.

## Sequences

The n-th draw uses the n-th child of the seed. The same seed gives the same sequence;
different seeds differ.

## Distributions

Uniform draws stay in their range, integer draws cover both ends, normal and Poisson draws
keep their means, directions are unit vectors and rotations are orthonormal.
