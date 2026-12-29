---
id: ELEVATION
name: Elevation
tagline: The rough heightmap from provinces, plates and crust age.
description: |
  The elevation feature builds the rough heightmap: ocean floor by crust age,
  continents at freeboard with their provinces' relief, and sea level set by the
  ocean's volume.
---

# Elevation

The erosion layer later cuts valleys into this heightmap.

Owned by `packages/rust/libs/surface/elevation`.

## Responsibilities

- Deepen ocean floor with crust age.
- Set sea level by the ocean's volume.

## Design documents

- [Heights](design/heights.md)

## Requirement groups

- `HEIGHTS`
