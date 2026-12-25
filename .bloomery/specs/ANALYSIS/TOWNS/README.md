---
id: TOWNS
name: Towns
tagline: Where cities and towns stand, how big they are, what each makes, and how they trade.
description: |
  The towns feature places a world's cities and towns, sizes and names them, tells
  why each stands where it does and what it makes, and joins them by roads.
---

# Towns

`geoforge-towns` reads a finished world's people, waters, ground and deposits and makes two stored
layers: its settlements and the ways between them.

Owned by `packages/rust/libs/analysis/towns`.

## Responsibilities

- Tell what hauling a load costs over any ground.
- Place, size and name towns, and say why each is there.
- Tell what each town's country makes.
- Find the ways trade takes, and what is sold to whom along them.
- Count the villages and hamlets of a country.

## Design documents

- [Haulage](design/haulage.md)
- [Towns](design/towns.md)

## Requirement groups

- `DEALS`
- `HAULAGE`
- `ROADS`
- `TOWNS`
