---
id: STATES
name: States
tagline: Who rules where and believes what, and the forts and holy places that come of it.
description: |
  The states feature divides a world's towns and their countries into states with
  capitals and borders, spreads faiths among its peoples, and puts forts on the
  borders and holy places among the faithful.
---

# States

`geoforge-states` reads a finished world's towns, roads, people and ground and makes one stored layer.

Owned by `packages/rust/libs/analysis/states`.

## Responsibilities

- Tell which towns rule which, and where the borders settle.
- Tell what kind of rule each state is, and name it.
- Spread faiths from town to town.
- Place forts and holy places.

## Design documents

- [Realms](design/realms.md)
- [Faiths](design/faiths.md)
- [Landmarks](design/landmarks.md)

## Requirement groups

- `REALMS`
- `FAITHS`
- `LANDMARKS`
