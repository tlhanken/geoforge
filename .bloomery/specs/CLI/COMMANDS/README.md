---
id: COMMANDS
name: Commands
tagline: The command surface of `geoforge` and its arguments.
description: |
  The commands feature parses the command line and runs each command over the
  libraries.
---

# Commands

`geoforge` is a thin layer over the pipeline, store, almanac and cosmos libraries: it parses
arguments, runs one library call per command and prints the result.

Owned by `packages/rust/bins/geoforge-cli`.

## Responsibilities

- Offer every command under its name.
- Default and check arguments.
- Exit 0 on success, 1 on an error and 2 on a usage error.
- Read and write star lists as CSV.

## Design documents

- [Commands](design/commands.md)

## Requirement groups

- `COMMANDS`
