# Rocks

The rock catalogue and the surface rock it draws.

## Mixes

Each province draws rocks from a weighted mix by setting and crust; weights are positive and
a draw covers the whole mix. A smooth noise picks within the mix, so rocks form map-scale
patches, and ages follow each rock's rule: basement as old as its craton, cover younger, arc
volcanics youngest.

## Extra rocks

Extra rocks from TOML join only the settings they name; duplicate slugs are refused.
