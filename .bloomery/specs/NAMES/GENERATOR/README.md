---
id: GENERATOR
name: Name Generator
tagline: Pronounceable names from a seed, frozen.
description: |
  The generator builds a name of two or three open syllables from a seed. Its
  derivation is frozen because changing it renames everything already generated.
---

# Name Generator

`geoforge-names` exposes `name(seed)`. It has one sound set; per-language sound inventories
are future work.

Owned by `packages/rust/libs/names/names`.

## Responsibilities

- Name a seed the same way on every machine.
- Keep names short, capitalised and pronounceable.

## Design documents

- [Names](design/names.md)

## Requirement groups

- `NAMES`
