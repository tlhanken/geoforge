# Directories

A universe directory and its worlds.

## Layout

A universe directory holds `universe.json`, per-galaxy models and star edits and a world per
body made. A world holds its manifest (`world.toml`: seed, grid, focus, address, sources,
provenance), its system, each body's context, canonical products, edits and a cache of
export baselines.

## Canonical products

Fields and partition owners are raw little-endian cell arrays; every product also has an
envelope holding its schema version, kind, provenance, content hash, grid and unit. Reading
back is lossless and keeps the hash; reading on the wrong grid is refused.

## Fictional materials

A new universe gets a commented `exotics.toml` template that lists nothing. Once written it
is read and checked, and a fault is named.
