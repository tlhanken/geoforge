---
id: CRUST
name: Crust Thickness
tagline: How thick the crust is, from its blocks, provinces and squeezed edges.
description: |
  The crust feature makes the crust's thickness, which the elevation stands
  continents on, from the geology's blocks and provinces and the push of its
  convergent edges.
---

# Crust Thickness

A column of crust per cell: a base by setting and age, thickened where edges squeeze it,
then levelled by flow and capped where its root founders.

Owned by `packages/rust/libs/surface/crust`.

## Responsibilities

- Thicken crust by age, magma and squeezing.
- Level thick crust by flow.

## Design documents

- [Crust thickness](design/thickness.md)

## Requirement groups

- `THICKNESS`
