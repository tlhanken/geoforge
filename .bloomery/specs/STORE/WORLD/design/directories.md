# Directories

A universe directory and its worlds.

## Layout

A universe directory holds `universe.json`, per-galaxy models and star edits and a world per
body made. A world holds its manifest (`world.toml`: seed, grid, focus, address, sources,
provenance, and the hash of the settings it was made with), its system, each body's context, canonical products, edits and a cache of
export baselines.

## Canonical products

Fields and partition owners are raw little-endian cell arrays; every product also has an
envelope holding its schema version, kind, provenance, content hash, grid and unit. Reading
back is lossless and keeps the hash; reading on the wrong grid is refused, and so are contents
that no longer match the hash written with them: a generated product found damaged is made
again, an authored one is named. Files are written whole, and generating, importing and
resetting take the world's lock (the Files feature).

## Fictional materials

A new universe gets a commented `exotics.toml` template that lists nothing. Once written it
is read and checked, and a fault is named.

## Peoples

A new universe gets a folder, `peoples`, of kinds of people beside its humans, likewise: one commented file that lists nothing, and every
`.toml` file in it read, in the order of their names.

## Animals

A new universe gets a folder, `creatures`, holding one commented file with an example, that lists nothing. Every `.toml` file in it
is read, in the order of their names, and a change to any makes the animals stale. Once written they are the user's alone.
