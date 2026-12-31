---
id: TIDES
name: Tides
tagline: How far the tides rise on every coast.
description: |
  The tides feature tells how far a world's seas rise and fall, from its moons
  and star and the shape of its sea floor.
---

# Tides

`geoforge-tides` reads a world's heights and what pulls on it. The `tides` map shows what it finds.

Owned by `packages/rust/libs/analysis/tides`.

## Responsibilities

- Tell how hard moons and a star pull on a sea, and how often.
- Move the sea by it.

## Design documents

- [Spring range](design/range.md)

## Requirement groups

- `RANGE`
