---
id: WORLD
name: World Store
tagline: Directories, canonical products, edit views, patches and polar caps.
description: |
  The world feature lays out universe and world directories, stores each product
  losslessly with its provenance, exports edit views and imports edits as
  patches that survive regeneration.
---

# World Store

A universe directory holds what has been looked at or edited; everything else regenerates
from its seed. Each body made there is a world at its address.

Owned by `packages/rust/libs/store/store`.

## Responsibilities

- Store products losslessly with content hashes and provenance.
- Export edit views with world files.
- Import edits as rebasing patches or authored products.
- Paint poles in cap views.
- Read and check a universe's fictional materials.

## Design documents

- [Directories](design/directories.md)
- [Edit views and patches](design/edits.md)

## Requirement groups

- `PRODUCTS`
- `EDITS`
