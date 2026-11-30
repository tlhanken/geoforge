---
id: COMMON
name: Shared Surface Rules
tagline: Noise, preconditions, gravity-scaled relief and ramps.
description: |
  The common feature holds what surface generators share, above all the
  preconditions that pick which generator fills a layer.
---

# Shared Surface Rules

The rules that choose between implementations of a layer live in one place.

Owned by `packages/rust/libs/surface/common`.

## Responsibilities

- Pick exactly one tectonic model per body.

## Design documents

- [Preconditions](design/preconditions.md)

## Requirement groups

- `PRECONDITIONS`
