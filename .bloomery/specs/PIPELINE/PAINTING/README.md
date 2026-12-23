---
id: PAINTING
name: Painting
tagline: Brush strokes on a world's ground and heights.
description: |
  The painting feature draws brush strokes, given as a tool and a path on the
  globe, on a world's own grid: kinds of ground, and heights raised, levelled,
  smoothed or given back.
---

# Painting

A stroke is a tool, a radius and a path of latitudes and longitudes, never pixels, so it means
the same on a grid of any size and at any latitude.

Owned by `packages/rust/libs/pipeline/strokes`.

## Responsibilities

- Draw strokes on a world's grid.
- Name the kinds of ground there are to paint with.
- Refuse strokes that are not sound.

## Design documents

- [Strokes](design/strokes.md)

## Requirement groups

- `STROKES`
