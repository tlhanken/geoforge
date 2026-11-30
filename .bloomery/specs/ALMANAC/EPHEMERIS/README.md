---
id: EPHEMERIS
name: Ephemeris and Sky
tagline: Where everything in a system is at a moment, the sky on a date, eclipses and calendars.
description: |
  The ephemeris feature moves a system's nodes on Kepler orbits, finds eclipses,
  builds a world's sky on a date and keeps the calendars its dates are shown in.
---

# Ephemeris and Sky

Time is counted from the system's present, the focus world's northern spring equinox.
Planets do not perturb each other.

Owned by `packages/rust/libs/almanac/ephemeris`.

## Responsibilities

- Move nodes on Kepler orbits.
- Find eclipses from the world's centre.
- Show the sky on a date with stars, glow, galaxies, planets and moons.
- Keep twelfths, lunar and world calendars.

## Design documents

- [Ephemeris](design/ephemeris.md)
- [The sky on a date](design/sky.md)

## Requirement groups

- `ORBITS`
- `SKY`
