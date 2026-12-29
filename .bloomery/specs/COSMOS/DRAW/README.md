---
id: DRAW
name: Deterministic Draws
tagline: Each draw a fresh labelled child of a seed.
description: |
  The draw feature gives generators uniform, ranged, integer, normal, Rayleigh
  and Poisson numbers, directions and rotations, each one a child of the seed.
---

# Deterministic Draws

`geoforge-draw` wraps a seed in a counter: every draw takes the next child seed, so the
sequence depends on the seed alone.

Owned by `packages/rust/libs/cosmos/draw`.

## Responsibilities

- Draw the same sequence from the same seed.
- Keep each distribution in its range and at its mean.

## Design documents

- [Draws](design/draws.md)

## Requirement groups

- `DRAWS`
