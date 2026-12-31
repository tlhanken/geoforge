---
id: COUNTRY
name: Country
tagline: Who lives on a local map, and what they make of it.
description: |
  The country feature settles the ground of a local map: towns, villages, hamlets and camps,
  what their people do, what the land is put to, what is dug, and the ways between.
---

# Country

`geoforge-local-country` reads a world's people, cultures, technology, deposits, towns and roads, and
settles the ground `geoforge-local-terrain` makes.

Owned by `packages/rust/libs/local/country`.

## Responsibilities

- Place and name villages, hamlets, camps and small market towns.
- Put the land to fields, meadow, pasture and woods.
- Tell what each place's people do, what it has and what it sells.
- Put down deposits, and tell which are worked and by whom.
- Lay roads and lanes.
- Stand castles, abbeys, ruins, forts and holy places.

## Design documents

- [Places](design/places.md)
- [Land and work](design/work.md)
- [Castles, abbeys and ruins](design/sites.md)

## Requirement groups

- `LAND`
- `MINES`
- `PLACES`
- `SITES`
- `WAYS`
- `WORK`
