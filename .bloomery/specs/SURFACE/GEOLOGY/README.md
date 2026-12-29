---
id: GEOLOGY
name: Geology
tagline: Geological provinces and lithology from the plates.
description: |
  The geology feature paints geological provinces from plates and boundaries and
  fills each with rocks from a lithology catalogue that a world can extend.
---

# Geology

Provinces port geoforge v1 Stage 2 on geodesic distances. Collisions scale with convergence.

Owned by `packages/rust/libs/surface/geology`.

## Responsibilities

- Size collisions by convergence.
- Draw rocks by province from a catalogue.
- Accept extra rocks from TOML.

## Design documents

- [Provinces and rocks](design/provinces.md)
- [Sutures, the past and inland ranges](design/blocks.md)

## Requirement groups

- `PROVINCES`
- `THICKNESS`
- `PLUMES`
- `BLOCKS`
- `RANGES`
