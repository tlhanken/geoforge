---
id: LITHOLOGY
name: Lithology
tagline: Which rocks lie at the surface, and how old they are.
description: |
  The lithology feature keeps the catalogue of rocks and draws the surface rock
  and its age for each cell from the province it lies in and the crust beneath.
---

# Lithology

Earth's rocks are built in with the mixes each kind of province exposes; a world adds its
own. Erosion reads how hard each rock is.

Owned by `packages/rust/libs/surface/lithology`.

## Responsibilities

- Draw surface rocks and their ages by province.
- Keep the rock catalogue, Earth's and a world's.

## Design documents

- [Rocks](design/lithology.md)

## Requirement groups

- `ROCKS`
