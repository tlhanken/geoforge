---
id: PAINTING
name: Painting
tagline: Brush strokes on a world's ground, maps, peoples and towns.
description: |
  The painting feature draws brush strokes, given as a tool and a path on the
  globe, on a world's own grid: kinds of ground, any map of one number a place,
  plates, peoples and towns; and keeps them as the world's edits.
---

# Painting

A stroke is a tool, a radius and a path of latitudes and longitudes, never pixels, so it means
the same on a grid of any size and at any latitude.

Owned by `packages/rust/libs/pipeline/strokes`.

## Responsibilities

- Draw strokes on a world's grid.
- Name the kinds of ground there are to paint with.
- Refuse strokes that are not sound.
- Tell what a made world can be painted with, and keep what is painted as its edits.
- Set where its peoples begin.

## Design documents

- [Strokes](design/strokes.md)
- [Worlds](design/worlds.md)

## Requirement groups

- `STROKES`
- `WORLDS`
