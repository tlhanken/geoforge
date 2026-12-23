# Population

- Proposal #: 0013
- Start Date: 2026-12-23
- Status: draft
- Origin: TODO item 7; the review of 22 December 2026

## Summary

Two new stored maps, made after the biomes and deposits: how many people live on each square
kilometre, and the settlements they live in, each with a place, a size, a name and the reason it
stands there. Both follow from the climate, soils, water and relief a world already has, for an
era the person picks; both can be painted, and settlements follow a painted density.

## Motivation

A game master, a writer or a game needs to know where people are before anything else about them.
Everything that decides it is already made (length of the warm season, rain, soil and its
fertility, timber, rivers and lakes, relief, coasts, deposits, hazards) and nothing uses it yet.
Local maps (TODO item 8) need the settlements.

## Design

### Layer and products

A layer `people`, a generator like any other, on worlds with air to breathe, open water and
plants; elsewhere it does not apply and says so.

| Product | Shape | Holds |
|---|---|---|
| `population` | field, people per km² | everyone, in and out of towns |
| `settlements` | features | place, people, rank, name, and why there: harbour, river mouth, confluence, ford, pass, mine, farmland |

### How many

1. **What the land feeds.** For each way of living, the people a square kilometre feeds: foraging
   (what grows wild, and the shore's fish), herding (grass too dry or cold to plough), rain-fed
   farming (warm months with rain, fertility, slope from the relief map), farming by a river
   (floodplain and dry land beside a large one). A cell takes the best it can.
2. **The era** says which ways are known and how much each yields. Three to begin with: foragers,
   farmers, and traders (much as Earth stood about 1500).
3. **How full it is.** People spread from one or a few homelands, over land and along coasts by how
   hard the way is; ground reached late is emptier. Off, every place is as full as it can be.

### Where they gather

4. **Reach.** The cost of travel from cell to cell: slope, forest, marsh and desert slow it, rivers
   and coasts speed it.
5. **Sites** score by the farmland within a day's reach and by what stands there: a harbour, the
   mouth of a large river, two rivers meeting, a pass, a deposit.
6. **Towns** are taken best first, each claiming the country round it, so they space themselves out.
   The era sets the share of people in towns and the smallest town kept; sizes fall with rank, each
   no larger than its country feeds, or, on water, than it can ship in.
7. The town's people come out of its country's, so the density map always adds up.

Rivers and passes narrower than a cell are known from the rivers' own paths and the relief map.

### Painting

A painted density stands, and towns are placed for it. A settlement moved, added or renamed
stands, and the others make room. In the viewer density takes the same brush as heights, with
stage 3 of proposal 0012; settlements are pins to drag.

### Checked against Earth

On Earth's own climate, rivers and relief, with the traders' era:

- **Cities.** Reba, Reitsma and Seto's geolocated cities (after Chandler and Modelski): how many of
  the largest about 1500 lie in the most crowded tenth of the map, against chance and against
  farmland alone. It lists only large cities, patchily.
- **Totals by region** from HYDE. Only totals: HYDE spreads people within a region by its own
  weights for soil, climate and rivers, so scoring cell by cell would test one model by another.
- **Foragers** against the finding that density follows plant growth, and that temperate and
  subtropical forests, not the wettest tropics, hold most (Tallavaara, Eronen and Luoto 2018).

What geography can be expected to explain has a ceiling: 24 physical attributes account for 47%
of the variation in night lights today (Henderson, Squires, Storeygard and Weil 2018). Rome and
Tenochtitlan are not in the soil, and constants are not to be bent until they are.

### Stages, each useful alone

1. `population` for the three eras, on the maps, in the report and on the Earth A/B page.
2. `settlements`, named, in the viewer as pins.
3. Homelands and spread; painting settlements in the viewer.

## Alternatives Considered

- **Fit a regression to today's population.** It would learn Earth's history (Europe, the Ganges)
  as if it were geography, and say nothing of another era or a world with other seasons.
- **Simulate peoples, states and wars.** What a history generator does. It could be built on this;
  it needs the density and the reach first.
- **Settlements only.** Simpler, but painting density is the natural way to say "crowded here".

## Open Questions

1. **Eras**: are foragers, farmers and traders the right three? An industrial era needs coal, ore
   and rail, and could come later.
2. **How full**: should a new world begin full, or with homelands and a frontier still empty?
3. **Beyond numbers**: peoples, languages and borders are left out here. Are they wanted next, or
   does the map stop at towns?

## Sources

- Reba, Reitsma, Seto 2016, *Scientific Data*, doi:10.1038/sdata.2016.34; data doi:10.7927/H4ZG6QBX.
- Klein Goldewijk and others 2017 (HYDE 3.2), doi:10.5194/essd-9-927-2017; HYDE 3.3
  doi:10.24416/UU01-67UHB4.
- Tallavaara, Eronen, Luoto 2018, *PNAS*, doi:10.1073/pnas.1715638115.
- Henderson, Squires, Storeygard, Weil 2018, *Quarterly Journal of Economics*, doi:10.1093/qje/qjx030.
