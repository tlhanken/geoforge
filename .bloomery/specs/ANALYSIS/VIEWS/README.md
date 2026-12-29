---
id: VIEWS
name: Derived Views
tagline: Köppen classes, appearance, dunes, pressure, soils and timber.
description: |
  The views feature computes the derived views of a world from its stored
  products.
---

# Derived Views

`geoforge-analysis` reads the surface layers and stores nothing.

Owned by `packages/rust/libs/analysis/analysis`.

## Responsibilities

- Classify climates by Köppen.
- Colour bodies and stars as seen from space.
- Map dunes by the seasons' winds.
- Recover sea-level pressure from the winds.
- Rate soils, timber and the tree line.

## Design documents

- [Derived views](design/views.md)

## Requirement groups

- `KOPPEN`
- `APPEARANCE`
- `DUNES`
- `PRESSURE`
- `RESOURCES`
