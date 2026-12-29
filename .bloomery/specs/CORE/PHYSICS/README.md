---
id: PHYSICS
name: Body Physics
tagline: Gray-atmosphere radiation, latitude energy balance, magnetism, and time and calendars.
description: |
  The physics feature derives a body's radiative balance, its climate by
  latitude before any surface exists, its magnetic field, and the clock and
  calendars its time is told in.
---

# Body Physics

Everything here is a pure function of the body and its orbit, derived and never stored.

Owned by `packages/rust/libs/core/physics`.

## Responsibilities

- Balance absorbed starlight against gray-atmosphere emission.
- Estimate climate by latitude and season.
- Derive dynamo, field strength, magnetopause and auroras.
- Represent time in SI seconds and tell it in calendars.

## Design documents

- [Radiation and energy balance](design/climate.md)
- [Magnetism](design/magnetism.md)
- [Time and calendars](design/time.md)

## Requirement groups

- `RADIATION`
- `BALANCE`
- `EVAPORATION`
- `MAGNETISM`
- `TIME`
