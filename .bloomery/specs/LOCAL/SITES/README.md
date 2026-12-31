---
id: SITES
name: Sites
tagline: Castles, abbeys and ruins on a local map, each where it has a reason to stand.
description: |
  The sites feature stands castles, abbeys and ruins on a local map, alone and in its towns, and gives the forts
  and great holy places of the world's map their own spots on it.
---

# Sites

`geoforge-local-sites` reads a world's states, faiths and landmarks, and raises what stands by itself in the
country `geoforge-local-country` settles.

Owned by `packages/rust/libs/local/sites`.

## Responsibilities

- Place and name castles, abbeys and ruins, and tell why each stands where it does.
- Tell which towns have a castle or an abbey within them.
- Put the world's forts and holy places on the ground.

## Design documents

- [Castles, abbeys and ruins](design/sites.md)

## Requirement groups

- `ABBEYS`
- `CASTLES`
- `HAND`
- `LANDMARKS`
