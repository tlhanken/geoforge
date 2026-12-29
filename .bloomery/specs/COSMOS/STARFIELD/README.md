---
id: STARFIELD
name: Starfield and Night Sky
tagline: A galaxy's stars drawn sector by sector, its stellar population, edits and the sky they make.
description: |
  The starfield feature draws a galaxy's stars in cubes by brightness, applies a
  world's edits over every query, draws systems from the galaxy, and builds the
  night sky and glow a system sees.
---

# Starfield and Night Sky

Stars are generated where they are looked at: a query generates only the cubes it reaches,
and every star keeps an identity that regenerates it.

Owned by `packages/rust/libs/cosmos/starfield`.

## Responsibilities

- Generate stars in nested cubes by brightness.
- Dim stars by dust along the line of sight.
- Apply a world's star edits over every query.
- Draw systems from a galaxy.
- Build a system's night sky and glow.

## Design documents

- [Stars in sectors](design/sectors.md)
- [Systems from a galaxy](design/population.md)
- [The night sky](design/sky.md)

## Requirement groups

- `SECTORS`
- `POPULATION`
- `SKY`
