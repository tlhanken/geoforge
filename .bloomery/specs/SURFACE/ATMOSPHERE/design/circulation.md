# General circulation

Cells and jets by rotation and size.

## Cells and jets

The Hadley cell narrows as rotation quickens (Earth 30°, slow worlds past 60°). Eddy-driven
jets are spaced by the Rhines scale: Earth one per hemisphere and three cells, a world four
times faster three jets, Venus and Titan none. Trades blow from the east.

The Hadley cell's subtropical edges shift by only ~0.35× the ITCZ shift with the seasons, so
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

Large heated land pulls the ITCZ over it in summer and the trades that cross the equator to
reach it blow from the west.

## Locked worlds

A locked world's surface air converges on the substellar point and is calm at the
antistellar point.
