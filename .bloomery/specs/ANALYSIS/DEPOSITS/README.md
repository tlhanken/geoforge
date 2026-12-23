---
id: DEPOSITS
name: Deposits
tagline: Where ores, fuels, salts and stones are likely, and the giant deposits.
description: |
  The deposits feature rates every kind of deposit by the ground it forms in and
  places the giant ones.
---

# Deposits

`geoforge-deposits` reads a world's ground and tells what is likely to lie in it, from flint to
uranium. The catalogue of giant deposits is the one stored product it makes.

Owned by `packages/rust/libs/analysis/deposits`.

## Responsibilities

- Name the kinds of deposit and the settings each forms in.
- Rate each kind at every place.
- Draw the giant deposits.

## Design documents

- [Kinds of deposit](design/kinds.md)

## Requirement groups

- `KINDS`
