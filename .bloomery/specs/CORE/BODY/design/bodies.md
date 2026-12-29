# Bodies

A body is its exterior, as its parent sees it, and its interior shell stack.

## Matter

A composition lists species with mass fractions that sum to one, each species once. Mass and
mole fractions convert through molar masses.

## Interior

The shell stack, from core to air, sets what a body has: a solid surface, a lithosphere, an
atmosphere, surface liquid water, and the depth of ocean spread over the globe. Partial
pressures follow from the air's mole fractions and surface pressure.

## Presets

Archetypes (Earth, Mars, Venus, the Moon, Titan, Europa, giants and others) carry real
values: shells that fill the radius, real surface gravity. Archetype names parse back from
their slugs, case and separator insensitive. A body context round-trips through JSON.

## Derived quantities

Orbital period, surface gravity, equilibrium temperature, stellar flux and the habitable
zone are pure functions of primary data, computed on read and never stored.
