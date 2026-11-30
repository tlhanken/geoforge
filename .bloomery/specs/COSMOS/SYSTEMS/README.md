---
id: SYSTEMS
name: Solar Systems
tagline: The orbital tree of a system drawn from a galaxy or made habitable, its planets, moons and dynamics.
description: |
  The systems feature builds a system's orbital tree from its stars: planets
  formed and kept, the dynamics that space, scatter and settle them, moons and
  rings, belts, and censuses of a galaxy's systems.
---

# Solar Systems

A system is drawn from a star, living or dead, alone or in a multiple. Its focus is the most
Earth-like solid body, if there is one.

Owned by `packages/rust/libs/cosmos/systems`.

## Responsibilities

- Form planets on a ladder of orbits by star and metallicity.
- Space, scatter, merge and settle planets.
- Give planets moons and rings.
- Light planets by every star of their system.
- Count a galaxy's systems.

## Design documents

- [Planets](design/planets.md)
- [Dynamics](design/dynamics.md)
- [Moons and rings](design/moons.md)
- [Censuses and determinism](design/census.md)

## Requirement groups

- `PLANETS`
- `DYNAMICS`
- `MOONS`
- `SYSTEMS`
