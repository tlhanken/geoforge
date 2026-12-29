---
id: TECTONICS
name: Plate Tectonics
tagline: Plates, crust, boundaries and plate motion.
description: |
  The tectonics feature partitions the sphere into plates, gives each crust type
  and age and an Euler pole, and derives boundaries and their convergence from
  relative plate motion.
---

# Plate Tectonics

Plate geometry ports geoforge v1; motion, boundaries, crust and areas are corrected and
extended. Velocity is primary; convergence is derived.

Owned by `packages/rust/libs/surface/tectonics`.

## Responsibilities

- Store plate motion as Euler poles that reproduce each plate's seed velocity.
- Classify boundaries and derive their rates.

## Design documents

- [Plates](design/plates.md)

## Requirement groups

- `CRUST`
- `PLATES`
