---
id: DRIFT
name: Drift
tagline: Plates run forward from a supercontinent to a generated world's present.
description: |
  The drift feature runs a world's plates forward from a supercontinent on a
  coarse grid fixed by the body (proposal 0009), and leaves today's plates,
  their motions, their crust and the ocean floor's age, read onto the world's
  grid, with the past it made written where its crust lies today. It is the
  tectonics layer's second method beside the partition.
---

# Drift

A run starts from one supercontinent cut by plates and steps forward a few million years
at a time; whatever stands at the end is today.

Owned by `packages/rust/libs/surface/drift`.

## Responsibilities

- Run the plates forward from a supercontinent.
- Read the end of the run onto a world's grid.
- Write the past the run made (its rifts, collisions and the supercontinent's sutures) on
  today's map.

## Design documents

- [The run](design/drift.md)

## Requirement groups

- `RUN`
- `PAST`
