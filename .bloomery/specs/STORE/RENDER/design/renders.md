# Renders

Previews for looking at a world.

## Maps

Stored products, class maps, chance maps and quantity maps render with a legend that states
their units; star charts and weather have their own renders.

## Globes

A globe wraps an equirectangular map on a sphere seen from the asked longitude and latitude,
lit from one side, its corners background.

## Overlays

A world's coastlines (the land's edge, at twice the grid's width, traced on the heights
smoothed between cells so it does not step), its rivers and lakes (rivers from the second
order up, stronger as they grow), its plate boundaries and its states' borders (one pixel a cell) and
the ways between its towns (at twice the grid's width, the busier the stronger) are drawn as
transparent pictures to lay over any of its maps. So are its clouds, as they might lie on a day: the
share of the sky they cover follows the year's rain, more over sea than land, in streaks and swirls.
