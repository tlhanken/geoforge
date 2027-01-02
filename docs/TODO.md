# What comes next, in order

The working queue. What was done, and the measurements behind it, is in `DONE.md`; detail in
`V2_ROADMAP.md`; scorecards in `V2_REALISM.md`. Reviewed as a whole on 22 December 2026, put in order again on the 29th: the
aim is worlds that are believable, generated or painted, so painting and what is weakest come
before more tuning on Earth. Take one item at a time; Earth's A/B page and error map go with
every change to a layer.

## The queue

Done since the review, with their measurements in `DONE.md`: painted provinces, safety, rivers,
relief, a faster climate, painting ground, heights and plates in the viewer, resources, the
technology dial and density, cultures, towns, naming styles, painting any map, peoples, homelands
and towns, plateaus that froze over, the climate as far as its form goes, local maps and trade, heights
and their noise, dates, weather and places in the viewer, the gate on GitHub, states and faiths, every layer edited
and shown in the viewer, castles and abbeys, names for rivers, seas and ranges, worlds for a quick look,
animals and their ranges.

1. **Speed**: a whole world at 2048×1024 takes 3 min 23 s on four cores, 40 s of it the climate; a quick look (`new --quick`) under half a minute.

Geoforge places towns and the roads between them; how a town or a village is laid out is left to what
reads the world (Trevor, 29 December 2026).

Each is specified in `.bloomery/specs` when it is taken up, with a proposal first where it changes how a
layer works.

## Later, by component

Wanted, not scheduled. Each is described in `DONE.md` or `V2_ROADMAP.md`.

- **Names**: a great river's name in each country it runs through.
- **Deposits**: sulfur made from gypsum; tin and gold no better than chance on the second list
  (`earth_deposits_aside.csv`): granites that rose in no belt (Jos, Rondonia), arcs on small islands.
- **Earth's own blocks**: southern England, Belgium, Missouri and northern Alaska are drawn as
  bare 3.5 billion year old shield (generated worlds are not: their shields are all older than
  2.4 billion years), which hides their chalk, lead and flint.
- **Magic**: none to begin with, perhaps later (Trevor, 23 December 2026). Not yet described anywhere: what
  it changes (resources, what people can do, the land itself) comes first.
- **Myths from the land** (`ideas/geologic-cartography-as-narrative-memory.md`): the stories a people would
  tell of its volcanoes, faults and floods.
- **Animals**: a past of them (what died out where people came); fantastic kinds as a set to add.
- **Native life** (`ideas/native-life.md`): a biosphere of a world's own, and how much of it people
  can eat.
- **Heights and plates**: trenches not just where Earth's lie; land in active settings is short on generated worlds
  (16.9%, Earth 32.3%), and so are drowned blocks (sea of 200–1000 m, 1.2% of seed 42 against 3.2%); ground at 2–3 km two thirds as rough as Earth's; on Earth's plates the Sunda shelf at the
  sea's level, not under it; the Altiplano,
  Mongolia, the Tarim, plateaus over hot mantle and the width of plate edges (the Rockies).
- **Soils**: peat in small bogs, a share of each cell (Karelia, Ireland), and in the middle Congo; silt in Mesopotamia, on the Indus and the North China plain, whose rivers are too
  small for want of rain (`earth_rivers`). The Ukrainian steppe's forest is the climate's: twice its rain.
- **Climate**, once something new can be brought to it (`V2_REALISM.md`, "What limits the rest"): a jet that stands where it should, which the
  winter winds of eastern Asia, the Great Plains and the North Atlantic wait on; July's wind off the Gulf of Mexico;
  deserts' summers 3–5 °C cool; Eurasia's inside mild and its western shore cold in winter; western Europe half
  again too wet, the eastern United States at half its rain, Tibet (167 mm, 490) dry, the Ganges plain at a fifth of its rain though its winds are about right (the monsoon rains out over Burma and the Deccan; thirteen settings of the rain tried, `V2_REALISM.md`), Nairobi wet;
  the Arctic's summer ice 1.2 million km² (6).
- **Oceans**: upwelling that comes and goes with the season (Somalia, Oman); the Canary
  Current 2 °C too cold. Tides are the twice-daily ones alone, on a
  sea of one degree: seas fed by narrow straits and with once-daily tides (the Red Sea, Singapore) come out low.
- **Earth A/B**: observed biomes, currents, sea ice, hazards and rivers as layers to compare.
- **Other worlds**: giants' storms that drift by date; Titan's dunes and seasons; Mars's relief;
  dunes on Mars and Venus.
- **Weather and almanac**: far teleconnections; SPI-6 and -12; weather, storms and sky taking
  `Instant`.
- **Universe and viewer**: proper motions.
- **Names**: constellations named by the
  people who look at them.
- **Peoples**: each step of technology fitted to its own date (proposal 0013); farmers take steppe and good land that herders and hunters held (Kazakhstan, Mongolia, eastern
  Australia, the pampas), as the modelled steppe is too wet and farmers cross to Australia; technology that lags with loneliness and not only youth.
- **Herders**: steppe that feeds as many as it did (some 0.05 to 0.2 a km² in seed 42's cold country, where Mongolia had some 0.4); hunters who move with the seasons.
- **Animals**: cold seas of the far south have kinds of their own on Earth; ones no cold-water kind began in have next to nothing (seed 42's south-east).
- **States**: nomads who share land with towns; vassals and leagues; wars and falls over time.
- **Towns**: half as many in England as it had, on coarse grids; few at passes in made worlds, whose mountains are mostly empty country; a pass is known only to a cell of 20 km, and local maps do not show it yet.
- **Local maps** (proposal 0014):
  what industry and later steps do to the land; rivers' courses cross where world cells crowd them, and long straight ones have ruled gullies; standing (free, bound) by culture; prices, and years of dearth.
- **How much water a world has**, set for a made world: land painted at sea raises the sea a
  little, and stays so (Trevor, 23 December 2026); less water, or more, is how to move the
  coast. `surface_ocean_gel_km` already sets the sea's level.
- **Structure**: only `geoforge-store` should read or write files (the pipeline, the ephemeris's
  charts, the viewer and the CLI still do).
