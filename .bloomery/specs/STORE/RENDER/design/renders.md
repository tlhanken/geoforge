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
order up, stronger as they grow) and its plate boundaries (one pixel a cell) are drawn as
transparent pictures to lay over any of its maps.
