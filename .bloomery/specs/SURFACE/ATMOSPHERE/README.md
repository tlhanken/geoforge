---
id: ATMOSPHERE
name: Atmosphere Model
tagline: The coarse grid, transport, circulation cells and mass-conserving flows.
description: |
  The atmosphere feature holds the model the circulation and climate layers
  share: cells by rotation and size, the ITCZ and monsoons, the flow of locked
  worlds, and mass-conserving flow fields.
---

# Atmosphere Model

The model runs on a coarse latitude-longitude grid.

Owned by `packages/rust/libs/surface/atmosphere`.

## Responsibilities

- Set Hadley cells and jets by rotation and size.
- Pull the ITCZ over heated land.
- Flow locked worlds' air to the substellar point.
- Keep flows mass-conserving and off coasts.

## Design documents

- [General circulation](design/circulation.md)
- [Flows](design/flow.md)

## Requirement groups

- `CELLS`
- `FLOW`
