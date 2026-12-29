---
id: FILES
name: Files
tagline: Files written whole, one program changing a directory at a time.
description: |
  The files feature writes each file whole or leaves the old one, and lets one
  program at a time change a directory.
---

# Files

Owned by `packages/rust/libs/store/files`.

## Responsibilities

- Put a file in its place whole.
- Keep two programs from changing one directory at once.

## Design documents

- [Writing files](design/writing.md)

## Requirement groups

- `WRITING`
