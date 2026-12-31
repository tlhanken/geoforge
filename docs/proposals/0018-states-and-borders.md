# States and borders

- Proposal #: 0018
- Start Date: 2026-12-31
- Status: draft
- Origin: item 1 of `docs/TODO.md`; the open question of proposal 0013

![States on Earth's modelled towns of 1500 and on seed 42, in a trial](../images/0018-states.png)

## Summary

A world gets states, each with a capital, whole countries of towns under it and borders. Forts stand where roads cross
the borders, and each family of peoples has a holy place. People, towns and roads stay where they are.

## Motivation

Peoples, towns and roads are there, but nobody rules them. Cultures are not states: the great states of 1500 ruled
many peoples, and many peoples had many states.

## Design

1. **Countries.** Every town of 2,000 and more has the ground nearest to it by road, 250 km of level road at most.
   A country has one ruler, so borders run between countries, along the hills and wastes that part them.
2. **Reach.** A town's rule reaches as far as the root of its people: 1,200 km of level road, or what costs as much,
   for a town of 50,000. Luck moves it by a third or so: rulers differ. Hills, crossing water and
   the border of a people cost extra.
3. **Capitals.** A town within a stronger one's reach is its subject; one within nobody's rules itself. The strongest
   claim holds each country, and a claim passes only through countries already held, so states hang together.
4. **No state.** Land without towns, where hunters, herders and scattered farmers live, has none. A tribal
   world has no towns, and so no states.
5. **Forts** stand where a road crosses a border, the busiest and the hilliest first.
6. **Holy places**, one to a family of peoples, by its hearth: a town there, or a height or a spring.
7. **Products.** `States` (whose each cell is, and each state's name, colour and capital) in a layer after `Towns`,
   painted and edited like `Cultures`; forts and holy places as a table. Names in the capital's own style.

## Measured in a trial

Steps 1 to 4 were run on the towns Geoforge makes, outside Geoforge. Reach and its power were fitted to the first three rows.

| | Trial, Earth | Real, about 1500 |
|---|---|---|
| Greatest state, share of people | 14% | 24% (Ming) |
| Ten greatest | 54% | about 63% |
| Thirty greatest | 75% | about 81% |
| States | 270 to 290 | not counted |

Means of six draws of luck. The real shares are added up from Wikipedia's *List of countries by population in 1500*,
whose numbers are rough. Seeds 42, 7 and 1066 get 197, 310 and 274 states, the ten greatest with 62, 61 and 67% of people.

- **Which states** are not foretold, only their sizes. In the trial one state holds eastern Europe, Anatolia and
  Egypt's coast, as the model's greatest city stands at the Danube's mouth.
- **Forts and holy places** were not tried.

## Alternatives Considered

- **Every cell to the strongest claim.** States ran along coasts in strips a cell wide, as the sea is cheap.
- **By a country's people, not its capital's size.** The greatest states held 2 to 5% of people.
- **Growing states through history**, with wars and falls. More to tell, and far more to build; it could start from this.

## Open Questions

- Nomads who share land with towns: a cell has one people today. Left for its own proposal.
- Vassals and leagues, such as the Holy Roman Empire. Left out: a country has one ruler.
