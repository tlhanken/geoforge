---
id: FOUNDATION
name: Foundation
tagline: Keys, frozen seeds, addresses, star identities and edits, the sphere and grids.
description: |
  The foundation feature names everything a universe holds and derives every
  random draw from the root seed. It also defines positions on the unit sphere
  and the grids surface data lives on.
---

# Foundation

`geoforge-core` is data only: identities, seeds, addresses, geometry, grids, the five data
shapes and product identities.

Owned by `packages/rust/libs/core/core`.

## Responsibilities

- Derive every sub-seed through one frozen mixing function.
- Give every galaxy, star system and body an address that reads back to itself.
- Keep a world's star edits as one record per star.
- Locate positions on the unit sphere and cells on its grids.

## Design documents

- [Identity and seeds](design/identity.md)
- [The sphere and its grids](design/sphere.md)

## Requirement groups

- `SEEDS`
- `ADDRESSES`
- `IDENTITIES`
- `SPHERE`
