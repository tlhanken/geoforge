---
id: HYDROLOGY
name: Hydrology and Erosion
tagline: Runoff, rivers, lakes and drainage, erosion, and the methane cycle of cold worlds.
description: |
  The hydrology feature turns the climate's water balance into runoff, drains it
  to rivers, lakes and basins, cuts valleys into the rough heightmap, and runs
  the same drainage for methane on cold worlds.
---

# Hydrology and Erosion

Erosion runs after the climate so rivers cut where rain runs off.

Owned by `packages/rust/libs/surface/hydrology`.

## Responsibilities

- Yield runoff by the seasons of rain, snow and soil.
- Cut valleys without raising land or cutting below the sea.
- Hold peaks under the rock-strength limit.
- Rain methane on the coldest ground.
- Map the relief inside each cell.

## Design documents

- [Water on the land](design/water.md)
- [Relief](design/relief.md)

## Requirement groups

- `RELIEF`
- `WATER`
