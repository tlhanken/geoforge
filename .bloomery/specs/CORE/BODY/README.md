---
id: BODY
name: Bodies and Systems
tagline: What a body is, its orbit and context, its derived quantities and fictional materials.
description: |
  The body feature defines the orbital tree of stars, bodies, belts and rings,
  the shell stack and atmosphere of a body, the presets, the quantities derived
  from them, and the fictional materials a universe may list.
---

# Bodies and Systems

A parent owns each child's exterior (mass, radius, orbit, luminosity); the child owns its
interior (the shell stack and how its lid behaves). The surface pipeline sees only a
`BodyContext`.

Owned by `packages/rust/libs/core/body`.

## Responsibilities

- Describe bodies as shell stacks of compositions and phases.
- Derive presence flags, pressures and orbital quantities on read.
- Provide archetype presets that match real bodies.
- Check a universe's list of fictional materials.

## Design documents

- [Bodies](design/bodies.md)
- [Systems](design/systems.md)

## Requirement groups

- `MATTER`
- `INTERIOR`
- `PRESETS`
- `DERIVED`
- `SYSTEM`
