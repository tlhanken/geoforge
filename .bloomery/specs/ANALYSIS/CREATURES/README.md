---
id: CREATURES
name: Creatures
tagline: Which animals live where, and how each got there.
description: |
  The creatures feature holds the kinds of animal a world has as data,
  spreads each from where it began, and tells who lives at a place.
---

# Creatures

`geoforge-creatures` reads a world's climate, heights and biomes and makes one stored layer.

Owned by `packages/rust/libs/analysis/creatures`.

## Responsibilities

- Keep Earth's kinds of animal as files, and read those a world adds.
- Spread each kind from where it began, over ground that suits it.
- Tell who lives at a place, how many, and in which season.

## Design documents

- [Kinds](design/kinds.md)
- [Ranges](design/ranges.md)

## Requirement groups

- `KINDS`
- `RANGES`
