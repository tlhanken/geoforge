---
id: RASTER
name: Rasters
tagline: The pixels of an edit view, read and written at any size.
description: |
  The rasters feature reads and writes the pixels of edit views, and makes them
  larger or smaller.
---

# Rasters

Owned by `packages/rust/libs/store/raster`.

## Responsibilities

- Read and write pixels at the depth their view needs.
- Enlarge and shrink them.

## Design documents

- [Pixels](design/pixels.md)

## Requirement groups

- `PIXELS`
