# Population

- Proposal #: 0013
- Start Date: 2026-12-23
- Status: implemented (stages 1 to 3, and painting, December 2026; open: fitting each step of technology to its own date)
- Origin: TODO item 7; the review of 22 December 2026

## Summary

Two new stored maps, made after the biomes and deposits: how many people live on each square
kilometre, and the towns they live in, each with a place, a size, a name and the reason it stands
there. Both follow from the climate, soils, water and relief a world already has and from what
its people know how to do, which is a dial and not a date: tribal, ancient, medieval, industrial,
modern or beyond, the same for a whole world or painted region by region. Both maps can be
painted, and towns follow a painted density.

## Motivation

A game master, a writer or a game needs to know where people are before anything else about them.
Everything that decides it is already made (length of the warm season, rain, soil and its
fertility, timber, rivers and lakes, relief, coasts, deposits, hazards) and nothing uses it yet.
Local maps (TODO item 8) need the settlements.

## Design

### Technology is a dial

One number a place, from 1 to 6, with a name at each whole step. What lies between two steps lies
between their values. A world starts with the same number everywhere (3, about Europe in the
1300s) and the map can be painted, so a medieval kingdom may border a tribal steppe.

The code knows no eras, only what people can do, as a table with a column a step that a person can
change:

| What it sets | 1 tribal | 2 ancient | 3 medieval | 4 industrial | 5 modern | 6 beyond |
|---|---|---|---|---|---|---|
| Livings | forage, fish, herd, garden plots | + plough, irrigate | + heavy plough on clay | + machines | + irrigation from deep wells | food without land |
| People the best land feeds, per km² of country and crop | 3 | 16 | 30 | 94 | 270 | 1000 |
| How much poor soil matters | fully | fully | fully | less (fertiliser) | little | not at all |
| Moving a load: land against river against sea | carried | carts dear, boats cheap | the same, a little better | rail | road, air | no matter |
| Share of people in towns | none | few | about one in ten | a third or more | most | most |
| How deep mines go | the surface | tens of metres | about 100 m | 1 km | 3 km and under the sea | any |
| Cold, heat, fever | keep people out | the same | the same | less | little | domes |

Column 3 is fitted to the countries of 1500; the fields of 2, 4 and 5 to the Old World's totals in 1 CE,
1900 and 2000 (HYDE). Columns 1 and 6 are guesses. Hauling, towns and mines come with stage 2.

**What the ground holds never changes; what people can use of it does.** The deposit maps stay as
they are, and a place's report marks the kinds its people do not know. How deep they can dig
comes with towns, which is when a mine matters.

| Known from | Kinds |
|---|---|
| tribal | flint, chert and obsidian; salt; gold; gemstones |
| ancient | copper, tin, iron, lead, zinc and silver |
| medieval | coal and peat for heat, sulfur, saltpeter, diamonds |
| industrial | oil and gas, phosphate, potash, nickel, chromium and platinum |
| modern | aluminium, uranium, lithium, rare earths, oil under the sea |
| beyond | whatever `exotics.toml` holds |

**Magic**, when wanted, is more rows of the same table (fields that feed more, loads that weigh
less, sickness cured) and the exotic materials a world already can hold. Nothing else changes.

### Layer and products

A layer `people`, a generator like any other, on worlds with air to breathe, open water and
plants; elsewhere it applies from step 6 alone.

| Product | Shape | Holds |
|---|---|---|
| `technology` | field, 1 to 6 | what the people of each place can do |
| `population` | field, people per km² | everyone, in and out of towns |
| `settlements` | features | place, people, rank, name, and why there: harbour, river mouth, confluence, ford, pass, mine, farmland |

### How many

1. **What the land feeds**: for each living a place's people know, the people a square kilometre
   feeds, from the months warm and wet enough, the soil's fertility, the slope and the water
   beside it. A cell takes the best it can.
2. **Its own luck.** Neighbouring lands as good as each other differ by a factor of two or three
   for reasons no map holds. A smooth noise, seeded, as wide as on Domesday's map (below).
3. **How full it is.** Against what they could feed, the Old World's countries of 1500 stood at half,
   spread by a factor of 2.6 either way and none much over 1.6 times. A new world is settled as
   they were. Later, people may spread from homelands (below), ground reached late being emptier.

### Homelands and cultures (done)

Trevor, 23 December 2026: "a population/cultural start point, and a length of time it's been
around. Based on that, it will spread and settle, faster through similar biomes." Archaeology
agrees. Bantu farmers kept to savannah corridors and lost some 300 years going into rainforest
(Grollemund and others 2015); farming went about 1 km a year inland the world over, a tenth of that
in the Alps and some eight times faster by sea round the western Mediterranean (Fort 2026). As built:
`ANALYSIS/PEOPLE/design/cultures.md`; how it does on Earth: `V2_REALISM.md`, People.

What it was drawn from, and what is left of it:

From *Worldbuilder's Log* 49 and 50, where people arrive on a world rather than arise on it:

- A people begins at a place: forgiving, habitable ground, off ice, desert and live volcanoes,
  best with a barrier at its back and a coast ahead. Set by hand, or drawn from the best ground.
- It spreads in waves, each with a step of technology. A later wave takes the best land; the
  earlier people are left in scattered pockets, on hills, islands and poor ground, less advanced
  and speaking something older. That is a map of peoples and of technology at once, and what
  cultures and languages would be hung on.
- Iron needs fuel: a mine works where wood or coal is within reach. A check for towns.
- **Food decides.** On a world with life of its own little of it may be edible, or only after
  work (fermented, or passed through a tame beast). `wild` and `herds` in the table of steps already
  say how much; a map of it waits for native life (`docs/ideas/native-life.md`).

He leaves numbers of people unsaid, so that errors do not compound; here the density is the
place where they are kept in step.

### Where they gather (done)

As built: `ANALYSIS/TOWNS/design/`. It differs from the plan below in that sizes come from tiers of
towns sharing the people they serve, and the density keeps the townspeople in it: it is all who live in a
country, in town or out.

4. **Villages are too many to store** (England had 13,000 in 1086). The density says how many a
   place has and how large; local maps draw them, seeded by place, as they draw small deposits.
5. **Towns** are stored. A place's country is what lies within reach by the cost of travel:
   slope, forest, marsh and desert slow it, rivers and coasts speed it. Sites score by the food
   that reaches them and by what stands there (harbour, river mouth, two rivers meeting, pass,
   deposit), and are taken best first, each claiming its country, so towns space themselves out.
6. Sizes fall with rank, none larger than its country feeds, or, on water, than it can ship in.
   The town's people come out of its country's, so the density map always adds up.

### Painting

A painted density or technology stands, and towns are placed for it. A settlement moved, added or
renamed stands, and the others make room. In the viewer both maps take the same brush as heights
(stage 3 of proposal 0012); settlements are pins to drag.

### What Domesday measures

Counted from the Hull project's Domesday data (1086; CC BY-NC-SA, read here and not stored in the
repository), by the 13,301 places it locates, five people to a household:

| Measure | England, 1086 |
|---|---|
| Rural households | 264,873 |
| Households in a place | median 15; one place in ten under 3, one in ten over 48 |
| To the nearest other place | median 1.4 km |
| Places on 100 km² | median 10; 2 to 17 between the emptiest and fullest tenths |
| People on a km², by squares of 10 km | median 10; 1.4 to 22.6 between the same tenths |
| People to a plough team | 16, the closest tie of all (correlation 0.95) |
| By height | 14.9 per km² at 30–60 m, 7.8 at 150–250 m, 2.3 above 250 m |
| Coast against inland, below 150 m and south of 53° | 11.2 against 14.6 |
| Twice the people | 1.4 times as many places, each 1.4 times as large |
| Left unexplained by height, latitude and coast | a factor of 2.6, alike over some 40 km |

So ploughland decides, and a coast by itself draws nobody in the country: harbours belong to
towns. England went from about 1.7 million people in 1086 to 4.75 million in 1290 (Broadberry),
13 and 36 per km², which brackets step 3.

### What others do

- **Azgaar's Fantasy Map Generator** (MIT) scores each cell by hand-set points (biome, large river
  +25 and up, safe harbour +20, estuary +15, height, goods nearby), takes the score as the people,
  and places towns best first with a least spacing. The placing is sound and much as here; the
  numbers are not people per km², and one scale serves every age.
- **Medieval Demographics Made Easy** (S. John Ross) and the calculator built on it, *The Domesday
  Book* (RPG Library, Brandon Blackmoor). Not places on a map but a realm's totals: its people at
  30 to 120 a square mile, its largest city at 15 times the square root of them, the second half
  that, each next a quarter smaller, nine towns to a city. Its middle values for England:

  | | Calculator | Counted or estimated |
  |---|---|---|
  | Villages, 1086 | 9,200 of 175 people | 13,300 of 100 |
  | People fed by a km² of ploughland | 69.5 | 33 to 40, at 100 to 120 acres a team |
  | Largest city, 1290 | 33,000 | London, 45,000 in 1300 (Chandler) |
  | Share in towns, 1290 | 3.4% | – |

  The right size throughout, and a quick check on every realm we make: the largest city within a
  factor of two of its rule. Its densities run high: France's peak is taken as usual, where
  England had half and Scotland and Norway a tenth. Its table of trades (a shoemaker for every 150
  people, a blacksmith for 1,500, an inn for 2,000) is what a town's page in local maps wants.
- **Worldbuilder's Log** (Artifexian) 49 and 50, *Humans*: where people come from and in what
  order, not how many; see Homelands.

### Checked against Earth

On Earth's own climate, rivers and relief, at step 3:

- **England** in 1086 and 1290, and the measures above on local maps when there are any.
- **Cities.** Reba, Reitsma and Seto's geolocated cities (after Chandler and Modelski): how many of
  the 172 they list for 1300 lie in the most crowded tenth of the map, against chance and against
  farmland alone. It lists only large cities, patchily.
- **Totals by region** from HYDE. Only totals: HYDE spreads people within a region by its own
  weights for soil, climate and rivers, so scoring cell by cell would test one model by another.
- **Foragers** against the finding that density follows plant growth, and that temperate and
  subtropical forests, not the wettest tropics, hold most (Tallavaara, Eronen and Luoto 2018).

What geography can be expected to explain has a ceiling: 24 physical attributes account for 47%
of the variation in night lights today (Henderson, Squires, Storeygard and Weil 2018). Rome and
Tenochtitlan are not in the soil, and constants are not to be bent until they are.

### Stages, each useful alone

1. Done: `technology` and `population`, step 3 fitted and the others roughed in, on the maps, in the
   report and on the Earth A/B page; deposits marked as known or not.
2. Done: homelands, spread and cultures.
3. Done: `settlements` and `roads`, named in their culture's language, in the viewer as pins; herders,
   hunters and wilderness; younger peoples lag.
4. The other steps fitted, each to its own date. Painting settlements and homelands.

## Alternatives Considered

- **Fit a regression to today's population.** It would learn Earth's history (Europe, the Ganges)
  as if it were geography, and say nothing of another era or a world with other seasons.
- **Simulate peoples, states and wars.** What a history generator does. It could be built on this;
  it needs the density and the reach first.
- **Settlements only.** Simpler, but painting density is the natural way to say "crowded here".

## Decided

1. No fixed eras: a world or a culture is set anywhere from tribal to science fiction; the
   default is about the 1300s; no magic to begin with (Trevor, 23 December 2026).

2. Hunters and herders are cultures whose borders meet the farmers', and true wilderness exists
   (Trevor, 23 December 2026).
3. Later peoples lag, simply for now (Trevor, 23 December 2026).
4. Cities and towns are world layers; villages and hamlets belong to local maps (Trevor, 23 December
   2026).

## Open Questions

1. **States.** Should there be borders of rule, and capitals, which grew many of the greatest cities?

## Sources

- Hull Domesday Project (J. J. N. Palmer, N. Hodgson, F. and C. Thorn, University of Hull), as open
  data by domesday1086.com, github.com/mattyboomboom/domesday1086-data.
- Broadberry, Campbell and van Leeuwen, *English medieval population*, working paper.
- Azgaar, Fantasy Map Generator, `population-generator.ts` and `burgs-generator.ts`.
- Brandon Blackmoor, *The Domesday Book*, rpglibrary.org/utils/meddemog and
  github.com/bblackmoor/DomesdayBook.
- S. John Ross, *Medieval Demographics Made Easy*; Lyman Stone's *Notes on Medieval Population
  Geography* for how high it runs.
- Reba, Reitsma, Seto 2016, *Scientific Data*, doi:10.1038/sdata.2016.34; data doi:10.7927/H4ZG6QBX.
- Klein Goldewijk and others 2017 (HYDE 3.2), doi:10.5194/essd-9-927-2017; HYDE 3.3
  doi:10.24416/UU01-67UHB4.
- Grollemund and others 2015, *PNAS*, doi:10.1073/pnas.1503793112.
- Fort 2026, *Journal of Archaeological Research*: twenty measured rates of spread.
- Isern, Zilhão, Fort and Ammerman 2017, *PNAS*, doi:10.1073/pnas.1613413114.
- Bellwood 2005, *First Farmers*: dates of farming's homelands and arrivals.
- de Vries 1984, *European Urbanization 1500–1800*: cities of 10,000 and more.
- Bosker and Buringh 2017, *Journal of Urban Economics*: what a place needs to seed a city.
- Britnell in *The Cambridge Urban History of Britain* I: England's towns about 1300.
- Tallavaara, Eronen, Luoto 2018, *PNAS*, doi:10.1073/pnas.1715638115.
- Henderson, Squires, Storeygard, Weil 2018, *Quarterly Journal of Economics*, doi:10.1093/qje/qjx030.
