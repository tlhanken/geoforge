---
id: STARS
name: Stars
tagline: Stellar evolution, close binaries and the remnants dead stars leave.
description: |
  The stars feature says what a star of a given initial mass and age is now,
  what a pair close enough to touch becomes, and what its remnant does.
---

# Stars

A star alone follows a simple evolution; a close pair lives through binary evolution where
its system is built. Remnants carry their spin, field, horizon and feeding.

Owned by `packages/rust/libs/cosmos/stars`.

## Responsibilities

- Evolve single stars from birth to remnant.
- Evolve close pairs by Roche-lobe overflow.
- Describe neutron stars and black holes.

## Design documents

- [Stellar evolution](design/evolution.md)

## Requirement groups

- `EVOLUTION`
- `BINARIES`
- `REMNANTS`
