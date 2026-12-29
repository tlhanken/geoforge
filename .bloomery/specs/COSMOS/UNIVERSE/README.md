---
id: UNIVERSE
name: Universes
tagline: Halos and their galaxies, every address resolved from the seed, other galaxies in the sky and fictional materials.
description: |
  The universe feature fills a universe with dark-matter halos and their
  galaxies, resolves any address down to a body, shows other galaxies in a night
  sky, and places a universe's fictional materials.
---

# Universes

A universe is made as it is looked at: a query generates only the cubes it reaches. The real
universe holds the Milky Way and the Sun's system as they are.

Owned by `packages/rust/libs/cosmos/universe`.

## Responsibilities

- Place halos by the mass function, clustered.
- Fill halos with centrals and satellites.
- Resolve every address to its item.
- Choose a default temperate body.
- Show other galaxies in a sky.
- Place fictional materials on their own streams.

## Design documents

- [Universes](design/universe.md)
- [Galaxies in the sky and fictional materials](design/sky.md)

## Requirement groups

- `HALOS`
- `RESOLVE`
- `SKY`
- `EXOTICS`
