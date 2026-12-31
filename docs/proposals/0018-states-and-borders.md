# States and borders

- Proposal #: 0018
- Start Date: 2026-12-31
- Status: implemented (accepted by Trevor, 30 December 2026)
- Origin: item 1 of `docs/TODO.md`; the open question of proposal 0013

![States, faiths, forts and holy places on Earth's modelled towns of 1500 and on seed 42](../images/0018-states.png)

## Summary

A world gets states, each with a capital, whole countries of towns under it and borders that settle on rivers and
heights. Faiths spread among its peoples. Forts stand where roads cross the borders, and every faith has as many great
holy places as its people call for. People, towns and roads stay where they are.

## Motivation

Peoples, towns and roads are there, but nobody rules them. Cultures are not states: the great states of 1500 ruled
many peoples, and many peoples had many states.

## Design

1. **Countries.** Every town of 2,000 and more has the ground nearest to it by land, 250 km of level road at most.
2. **Reach.** A town's rule reaches as far as the root of its people: 1,200 km of level road, or what costs as much,
   for a town of 50,000. Luck moves it by a third or so: rulers differ. Hills, crossing water and
   the border of a people cost extra.
3. **Capitals.** The strongest claim holds each country, and a claim passes only through countries already held, so
   states hang together. A town within nobody's reach rules itself.
4. **Natural borders.** Land within 100 km of a border goes to whichever side comes to it more easily, and crossing a
   great river then costs up to 600 km of road. So borders come to rest on rivers and heights near them.
5. **No state.** Land without towns, where hunters, herders and scattered farmers live, has none.
6. **Kinds of rule**: chiefdom, khanate, empire, republic, city-state, lordship, duchy or kingdom, by a state's size, its
   peoples, its living and what it can do. A rule of thumb, not a measured one.
7. **Faiths.** Every family of cultures has its old ways. In lands of cities one faith to some 110 million people goes
   out from a town, likelier in a great state, and passes from country to country along the ways between them.
8. **Forts** stand where a road crosses a border, the busiest and hilliest and those at river crossings first, one to half
   a million of a state's people.
9. **Holy places**: one great one to each million of a faith's people, at mountains, springs and towns, and the holiest
   where a faith that spread began.
10. **Products.** `states`, `faiths` and `landmarks` in a layer after `towns`, edited like cultures and settlements.

## What was taken from Azgaar's Fantasy Map Generator

States with forms and capitals, religions both of a people and spreading, and marked places on the map are there too. Its
states grow cell by cell from capitals drawn at random; here they follow from the size of towns and what roads cost. Its
relations between states, vassals, provinces and arms are not taken up yet.

## Measured

| Earth, mean of four draws | Geoforge | Real |
|---|---|---|
| Greatest state, share of people | 15% | 24% (Ming, 1500) |
| Ten greatest | 55% | about 63% |
| Thirty greatest | 74% | about 81% |
| Borders on rivers of 300 m³/s, against ruled land | 1.15 times | 1.05 (today's) |
| Borders among heights of 600 m, against ruled land | 1.22 times | 1.27 (today's) |
| Share who hold a faith that spread | 55% | not checked |

The states of 1500 are added up from Wikipedia's *List of countries by population in 1500*, whose numbers are rough, and
reach and its power were fitted to them. Today's borders are Natural Earth's, counted by the same cells on the model's own
rivers. Before borders settled, they fell on such rivers 0.9 times as often as other land. How many people hold each faith
was not fitted to counts of 1500.

| Seed, 512 cells wide | States | Ten greatest, share of people | Forts | Holy places |
|---|---|---|---|---|
| 42 | 160 | 62% | 753 | 701 |
| 7 | 293 | 68% | 559 | 597 |
| 1066 | 269 | 67% | 285 | 216 |

Seed 42 at 2048 cells has 306 states, the ten greatest with 46% of its people, and takes 4 seconds.

- **Which states** are not foretold, only their sizes. On Earth one state holds Europe from the Atlantic to the
  Kazakh steppe, as the model's greatest city stands at the Danube's mouth.
- **How many states** depends on the size of the map: a finer one has more small towns, and each has a country.

## Alternatives Considered

- **Every cell to the strongest claim.** States ran along coasts in strips a cell wide, as the sea is cheap.
- **By a country's people, not its capital's size.** The greatest states held 2 to 5% of people.
- **Dearer rivers when countries are drawn.** Borders followed rivers hardly more; letting them settle does.
- **Growing states through history**, with wars and falls. More to tell, and far more to build; it could start from this.

## Open Questions

- Nomads who share land with towns: a cell has one people today. Left for its own proposal.
- Vassals and leagues, such as the Holy Roman Empire. Left out: a country has one ruler.
