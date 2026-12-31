---
id: MARKS
name: Marks
tagline: Regions, kinds, winds, rivers, roads and places set down by hand.
description: |
  The marks feature sets down by hand what is neither ground nor a number: the
  kinds of a map of kinds, the regions of a map of regions, the way winds and
  currents go, rivers, roads, and the places a map is a list of.
---

# Marks

Each mark changes one product and leaves the rest to follow from it.

Owned by `packages/rust/libs/pipeline/marks`.

## Responsibilities

- Give cells to a kind or a region.
- Tell what may be said of a region or a place, and take only that.
- Turn winds and currents.
- Draw rivers and roads.
- Set down, move, change and remove places.

## Design documents

- [Marks](design/marks.md)

## Requirement groups

- `REGIONS`
- `FLOWS`
- `LINES`
- `PLACES`
