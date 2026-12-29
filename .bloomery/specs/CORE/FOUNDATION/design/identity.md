# Identity and seeds

Every item a universe holds is generated from its seed and its address alone.

## Seeds

A `Seed` is a 64-bit value. Children derive from a parent seed and a label (and an index)
through a frozen SplitMix-style mixing function; a product's seed derives from the world
seed, the product and the owning key. Golden values pin the function: changing it changes
every generated world. Unit draws map a seed to [0, 1).

## Addresses

An address is the path from a universe to a galaxy, a star's system and a body, written with
`/` between levels (`7/h6:0,0,-1:17.0/f12:3,-4,0:5/4`, or `real/milky-way/sun/4` for the
real universe). It parses back to itself as text and as JSON, knows its level and can be cut
to any level above it. Malformed text is refused.

## Star identities

A generated star's identity is its brightness bin, cube and index (`f17:1025,-3,0:4`); an
added star is numbered in sequence. A galaxy's identity is its halo and member. Each
identity seeds the item made at it, and reads back as text and JSON.

## Star edits

A world keeps its star edits beside the generated stars: removals, changes and additions,
one record per star. Changing a star again replaces its change; removing a generated star
drops its change; added stars take the next free number.

## Products

A product has one name, frozen, that names its files and seeds its draws and is how JSON tells it.
