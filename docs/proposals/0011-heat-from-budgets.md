# Temperature from the year's heat budget

- Proposal #: 0011
- Start Date: 2026-12-22
- Status: implemented
- Origin: review of the temperature layer after rain (0010) and winds

## Summary

Replace the climate layer's rules for seasons (how far sea air reaches inland, interior and
winter-high cold, desert summers, plateau warming) with a budget of heat stepped through the
year in the air, the ground and the sea.

## Motivation

Against ERA-Interim over land the old rules left 6.4 °C of error in the warmest month and 5.8 in
the coldest, nearly the same on observed winds: Antarctica's seasons swung 24 °C too far,
eastern Asia's and eastern Canada's winters were over 10 °C too mild, and the southern
subtropics' summers too hot and winters too cold.

## Design

`geoforge-heat` (`SURFACE/HEAT`): departures from the annual balance by latitude, two layers, on
a 2° grid, implicit in both directions, until a year repeats. Temperature needs to know how wet
the land is and rain needs the temperature, so a first rain on the 2° grid settles the wetness.
Painted rain takes its place.

Thin and thick air, dry worlds, other years and tidally locked worlds follow from the air
column's mass, the body's own radiation and sunlight, and its surface water. Two old rules had
hidden faults on dry worlds: a flat 5 °C for arid tropics had given Titan its warm equator.
Transport by a dry world's air now grows with the sunlight it absorbs (to the 7/16, Golitsyn
1970), which leaves Titan's equator 1.2 °C warmer than its poles (observed 2–3), and the methane
cycle reads the air at one height, so lakes gather at the poles and not on hills. Worlds with
oceans keep their annual balance as it was.

## Overfitting

Thirty-odd constants were fitted on alternate 30° sectors of longitude and scored on the others,
then the other way round. Mean land and sea error in the annual mean and the warmest and coldest
months, °C, own winds:

| | sectors A | sectors B |
|---|---|---|
| old rules | 4.03 | 4.10 |
| fitted on A | 3.29 | **3.16** |
| fitted on B | **3.33** | 3.04 |

(Bold: sectors the constants had not seen.) The constants kept are a third fit on all sectors,
with three later changes made by hand (no carrying of the annual gradient near the equator, warm
currents that keep seas open, the heat of melting ice). The form of the model was chosen with
the whole globe in view. A first split into 60° sectors was dropped because it left eastern
Canada and most of eastern Asia out of the fit.

## Tried and dropped

- Snow by winter rain alone, high ground tied to its latitude's free air: they moved Tibet's
  error from one season to the other.
- Still air over cold water: worse over all.

## Open

- The south-western United States (5 °C cold), the Norwegian Sea
  (8 °C cold in winter), and the winters of eastern Canada and Manchuria (8–9 °C mild).
- Closed on 24 December 2026: Tibet's cold, and plateaus of heavy worlds that froze over
  (`docs/V2_REALISM.md`). Refit the constants with a made world in the loss, never on Earth alone.
- Later on 24 December 2026: a moist annual balance with the overturning's heat in it, a snowpack that
  melts by the degree-day, and mountains upwind. With winds, seas and rain all observed the budget still misses the
  year by 2.0 °C and the coldest month by 3.2, and no constant or added term tried brings that down on land it was
  not fitted to. The next step is another form (a second layer of air), not another fit.
- Summer ice round Antarctica: the rule reads the air, and warm water melts it from below.
