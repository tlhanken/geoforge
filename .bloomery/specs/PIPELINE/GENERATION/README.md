---
id: GENERATION
name: Generation
tagline: Plans, provenance, edits, layer selection, derived views and known cases.
description: |
  The generation feature picks a generator for each layer of a body, builds what
  is missing or stale, folds edits in, serves derived views and places, and
  holds the known cases that check layers against real bodies.
---

# Generation

Layers run in a fixed order: tectonics, geology, elevation, circulation, climate, erosion,
hydrology, biomes, resources and, for giants, bands.

Owned by `packages/rust/libs/pipeline/pipeline`.

## Responsibilities

- Select the first applicable implementation of each layer, or record why none applies.
- Reuse products whose provenance matches and rebuild the rest.
- Fold authored and patched edits into generation.
- Generate deterministically at any resolution.
- Serve derived views and a place's year.
- Check layers against real bodies.

## Design documents

- [Generation](design/generation.md)
- [Results](design/results.md)

## Requirement groups

- `REGISTRY`
- `RUNS`
- `RESULTS`
- `PLACES`
- `PAINTING`
- `KNOWN_CASES`
