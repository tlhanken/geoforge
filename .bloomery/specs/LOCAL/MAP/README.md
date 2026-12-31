---
id: MAP
name: Map
tagline: Local maps as a page to look at and files to use.
description: |
  The map feature makes a local map of a generated world and gives it as a page of its own,
  pictures, heights and GeoJSON.
---

# Map

`geoforge-local-map` makes the terrain and country of a place on a stored world and draws them.

Owned by `packages/rust/libs/local/map`.

## Responsibilities

- Make a map of any place on a generated world.
- Draw it, as a picture and as a page.
- Write it as files that other programs can place on the globe.

## Design documents

- [Map](design/map.md)

## Requirement groups

- `CHANGE`
- `FILES`
- `PAGE`
