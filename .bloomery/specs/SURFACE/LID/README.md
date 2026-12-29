---
id: LID
name: Rigid Lids and Ice Shells
tagline: Tectonics, geology and elevation of rigid-lid and ice-shell worlds.
description: |
  The lid feature fills the tectonics, geology and elevation layers of stagnant,
  episodic and dead lids and of ice shells over oceans, with the same products
  as plate tectonics so later layers work unchanged.
---

# Rigid Lids and Ice Shells

Mars, Mercury, the Moon and Venus are rigid lids; Europa, Ganymede and Titan ice shells.

Owned by `packages/rust/libs/surface/lid`.

## Responsibilities

- Give rigid lids hemispheric crust, provinces and craters by surface age.
- Give ice shells young or old terrain by thickness.
- Match real bodies' relief.

## Design documents

- [Rigid lids](design/lids.md)
- [Ice shells](design/shells.md)

## Requirement groups

- `LIDS`
- `SHELLS`
