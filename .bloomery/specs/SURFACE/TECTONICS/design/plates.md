# Plates

The plate model of a world with plate tectonics.

## Motion

Each plate turns about an Euler pole chosen to reproduce its seed velocity at its centre:
speed and direction exactly. Convergence at a boundary is derived from relative plate
velocity and never stored.

## Boundaries

Boundaries are classed convergent, divergent or transform by relative motion across them,
with rates in cm/yr, for each stretch and for each of its cells (normal convergence falls
where the boundary turns along the motion); their lengths are geodesic.
