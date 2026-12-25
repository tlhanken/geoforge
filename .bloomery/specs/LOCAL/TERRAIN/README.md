---
id: TERRAIN
name: Terrain
tagline: The ground of a local map.
description: |
  The terrain feature draws the ground of a local map from a world's heights, relief,
  rivers and climate, and wears it down by its rain.
---

# Terrain

`geoforge-local-terrain` reads a world as a guide to any point of it, lays a window of cells over a
place, and makes the ground there.

Owned by `packages/rust/libs/local/terrain`.

## Responsibilities

- Lay cells that maps which overlap share.
- Tell the height, relief and nearest river at any point.
- Wear the ground down by its rain, and tell where water runs.
- Read the world's climate off the map's own heights.

## Design documents

- [Terrain](design/terrain.md)

## Requirement groups

- `CLIMATE`
- `GROUND`
- `WATER`
- `WINDOW`
