---
id: GENERATOR
name: Name Generator
tagline: Pronounceable names from a seed, frozen.
description: |
  The generator builds a name of two or three open syllables from a seed. Its
  derivation is frozen because changing it renames everything already generated.
---

# Name Generator

`geoforge-names` exposes `name(seed)`, the plain namer with one sound set, and `Style`, with sounds
of its own, endings for places, and daughters that sound like it.

Owned by `packages/rust/libs/names/names`.

## Responsibilities

- Name a seed the same way on every machine.
- Keep names short, capitalised and pronounceable.
- Make names that belong together, in styles that come with it, are drawn, or are written by hand.

## Design documents

- [Names](design/names.md)

## Requirement groups

- `NAMES`
- `LANGUAGES`
