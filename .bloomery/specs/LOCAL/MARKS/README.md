---
id: MARKS
name: Marks
tagline: What a hand changes on local maps, kept over what is worked out.
description: |
  The marks feature keeps the places, castles, ground and ways a hand sets down on a world's local maps, and
  lays them on the map of any place.
---

# Marks

`geoforge-local-marks` keeps what is changed by where on the globe it lies, checks it, and lays it on a map's
cells for `geoforge-local-country` and `geoforge-local-sites` to build round.

Owned by `packages/rust/libs/local/marks`.

## Responsibilities

- Keep changes to places and castles, painted ground and drawn ways, and take them back.
- Refuse what cannot be.
- Tell which cells of a map each change lies on.

## Design documents

- [Marks](design/marks.md)

## Requirement groups

- `KEPT`
- `LAID`
