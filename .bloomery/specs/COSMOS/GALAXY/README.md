---
id: GALAXY
name: Galaxy Models
tagline: Components, morphologies, presets and the shapes that place stars and gas.
description: |
  The galaxy feature describes a galaxy as components with a mass, a shape, a
  star formation history and a metallicity relation, offers morphologies as
  presets, and places stars and gas by density.
---

# Galaxy Models

A galaxy is a plain document, so a world can carry its own. The Milky Way is the default and
its numbers are Bland-Hawthorn & Gerhard (2016)'s.

Owned by `packages/rust/libs/cosmos/galaxy`.

## Responsibilities

- Describe galaxies as components.
- Offer the Hubble sequence as presets.
- Integrate and draw from component densities.

## Design documents

- [Galaxies](design/galaxies.md)

## Requirement groups

- `MODEL`
- `ARMS`
- `SHAPES`
