# Rocks

The rock catalogue and the surface rock it draws.

## Mixes

Each province draws rocks from a weighted mix by setting and crust; weights are positive and
a draw covers the whole mix. A smooth noise picks within the mix, so rocks form map-scale
patches, and ages follow each rock's rule: basement as old as its craton, cover younger, arc
volcanics youngest.

An interior basin's rocks lie in rings: salt towards the middle, where the sea stood last,
limestone round it, sand and mud towards the edge, by how far each place lies from the edge
against the basin's deepest, strayed by the same noise. The mix keeps its shares over all
the world's basins, and no rock in a basin is older than the basin.

## Extra rocks

Extra rocks from TOML join only the settings they name; duplicate slugs are refused.
