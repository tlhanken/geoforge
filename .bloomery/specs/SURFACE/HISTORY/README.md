---
id: HISTORY
name: History
tagline: A world's past as events on today's map, and the fields compiled from them.
description: |
  The history feature keeps a world's past as a list of events (cratons,
  terranes, collisions, subduction, rifts, plume heads) on today's map and
  compiles them into the fields the crust and the heights read.
---

# History

Events stay where their ground is now. One pure function compiles them into fields; nothing
downstream reads the events themselves.

Owned by `packages/rust/libs/surface/history`.

## Responsibilities

- Divide continents into old blocks.
- Keep the past as editable events.
- Compile the thermotectonic age.

## Design documents

- [Blocks](design/blocks.md)
- [Past events](design/events.md)

## Requirement groups

- `EVENTS`
- `BLOCKS`
