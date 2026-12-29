# The sphere and its grids

Simulation works on the unit sphere; latitude and longitude exist for files and display.

## Positions

A `UnitVec3` has z at the north pole and x at longitude 0. Conversions to and from latitude
and longitude round-trip, and match geoforge v1 bit for bit. Angles, rotations, local east
and north and travel along a bearing are exact to rounding.

## Grids

Surface algorithms ask a grid for a cell's position, area and neighbours and never touch
pixel coordinates. The equirectangular grid's cell areas sum to the sphere; neighbours wrap
across the seam and over the poles; locating a cell's centre returns the cell.

## Distance fields

A distance field grows from source cells over the grid's neighbours and gives geodesic
distance, never less than the true great-circle distance and within a few percent of it.
