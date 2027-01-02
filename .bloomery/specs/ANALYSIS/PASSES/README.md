---
id: PASSES
name: Mountain passes
tagline: Where the mountains can be crossed, what each pass is like, and the high ground between them that is closed.
description: |
  The passes feature finds the lowest ways between the valleys on two sides of
  high ground, tells how high each is, what can be taken over it and when snow
  closes it, and holds the high ground beside them closed.
---

# Mountain passes

`geoforge-passes` reads a world's ground, climate and peoples and makes one stored layer. Roads, forts and
borders follow it. What a pass means to an army, and what is built on it, is left to what reads the world.

Owned by `packages/rust/libs/analysis/passes`.

## Responsibilities

- Find the passes.
- Tell the height, climb, valleys, snow and carriage of each, and name it.
- Say where high ground is closed.

## Design documents

- [Passes](design/passes.md)

## Requirement groups

- `FOUND`
- `WALLS`
