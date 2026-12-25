# General circulation

Cells and jets by rotation and size.

## Cells and jets

The Hadley cell narrows as rotation quickens (Earth 30°, slow worlds past 60°). Eddy-driven
jets are spaced by the Rhines scale: Earth one per hemisphere and three cells, a world four
times faster three jets, Venus and Titan none. Trades blow from the east.

The Hadley cell's subtropical edges shift by only ~0.35× the ITCZ's swing with the seasons, and not
at all with its yearly mean, so
summer subtropics stay westerly. Following Lindzen & Hou (1988), the winter cross-equatorial
Hadley cell drives stronger meridional flow than the weak summer cell, while both Ferrel and
polar cells keep weak zonal-mean meridional drifts matching observed 850 hPa divergence.

## Stationary planetary circulation

Seasonal land–sea heating contrasts create planetary thermal pressure anomalies $P^*$ (summer
continental heat lows amplified by elevated plateaus, winter continental highs, compensating
subtropical ocean anticyclones intensified over cooler eastern water, and winter subpolar ocean
lows). Each latitude row removes its zonal mean so stationary waves vanish on an aquaplanet.

$P^*$ is converted into a strictly non-divergent streamfunction $\psi$ through
`flow::from_streamfunction`, keeping eddy divergence much smaller than eddy vorticity and
avoiding equatorial beta-divergence blowup. A small cross-isobaric Ekman component is damped
over shallow dry summer subtropical lowlands, and a broad-scale smooth continental drag slows
wind over land without creating sharp coastline convergence spikes.

## Walker circulation

On wet, non-locked worlds, equatorial zonal heating contrasts—warm ocean anomalies and
lowland tropical continents minus cold equatorial tongues and high equatorial plateaus—drive
a Gill (1980) zonal overturning circulation. Air flows along the equator from cooling/highland
regions toward warm pools/lowlands, strengthening eastern equatorial trades, converging over
warm pools, and diverging over cold tongues and high equatorial plateaus.

## Monsoons

Land heats most in summer in the subtropics, and high ground more, since it heats the air
higher up. Spread over a few hundred kilometres, that heating reaches over the seas beside a
large land (the Arabian Sea, the Bay of Bengal) but not over open ocean. Each column's ITCZ
moves toward the latitude of its strongest summer heating, all the way when the heating is a
large land's, and the trades that cross the equator to reach it blow from the west.

The rain belt follows heating from high ground (deep heating, which feeds moist convection, as
over Tibet) to the ITCZ, and stays on the equatorward side of a lowland heat low's trough by
most of its pull (West Africa's rain lies far south of the Saharan heat low).

The further a column's rain belt is pulled from the equator, the stronger its cross-equatorial
cell: over open water its flow crosses the equator faster and turns into stronger monsoon
westerlies (the Somali jet, the Arabian Sea's westerlies); friction holds it to the zonal
strength over land, and the westerlies die away over the land they cross from the sea to the
west (West Africa's, which come off the Atlantic, but not India's, fresh off the Arabian Sea).

West of each monsoon the Rossby wave its heating sends out brings air down, poleward of its
rain belt, fading over a few thousand kilometres (Rodwell & Hoskins 1996): the Sahara, Arabia
and the Mediterranean in July, west of the Asian monsoon; the eastern Pacific off California,
west of the Mexican one.

## Locked worlds

A locked world's surface air converges on the substellar point and is calm at the
antistellar point.
