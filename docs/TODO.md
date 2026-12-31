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
and shown in the viewer, castles and abbeys, names for rivers, seas and ranges.

1. **Local maps** (proposal 0014): editing one and keeping the edits; lanes that turn more freely than by
   eighths; overlapping maps that agree. Their warmth is the climate's own, for the rough heights, where biomes and
   rivers take it on the final ones (`climate::on_ground`), and their lapse is Earth's on every world.
2. **Speed**: erosion and geology on more cores; later a fast way of generating, tested against the full
   one (Trevor, 23 December 2026). A whole world at 2048×1024 takes 3 min 17 s on two cores.

Geoforge places towns and the roads between them; how a town or a village is laid out is left to what
reads the world (Trevor, 29 December 2026).

Each is specified in `.bloomery/specs` when it is taken up, with a proposal first where it changes how a
layer works.

## Later, by component

Wanted, not scheduled. Each is described in `DONE.md` or `V2_ROADMAP.md`.

- **Names**: gulfs open to an ocean, such as Bengal's, and deserts, plains and forests; towns that say which river or
  sea they stand by; a great river's name in each country it runs through.
- **Deposits**: sulfur made from gypsum; tin and gold no better than chance on the second list
  (`earth_deposits_aside.csv`): granites that rose in no belt (Jos, Rondonia), arcs on small islands.
- **Earth's own blocks**: southern England, Belgium, Missouri and northern Alaska are drawn as
  bare 3.5 billion year old shield (generated worlds are not: their shields are all older than
  2.4 billion years), which hides their chalk, lead and flint.
- **Magic**: none to begin with, perhaps later (Trevor, 23 December 2026). Not yet described anywhere: what
  it changes (resources, what people can do, the land itself) comes first.
- **Myths from the land** (`ideas/geologic-cartography-as-narrative-memory.md`): the stories a people would
  tell of its volcanoes, faults and floods.
- **Native life** (`ideas/native-life.md`): a biosphere of a world's own, and how much of it people
  can eat.
- **Heights and plates**: trenches 900 m too shallow, and not just where Earth's lie;
  islands and land in active settings are short on generated worlds
  (17.8% of land, Earth 32.3%); ground under 200 m half as rough as Earth's; on Earth's plates the Sunda shelf at the
  sea's level, not under it; the Altiplano,
  Mongolia, the Tarim, plateaus over hot mantle and the width of plate edges (the Rockies).
- **Soils**: peat, 0.2% of land; silt in Mesopotamia, on the Indus and the North China plain, whose rivers are too
  small for want of rain (`earth_rivers`). The Ukrainian steppe's forest is the climate's: twice its rain.
- **Climate**, once something new can be brought to it (`V2_REALISM.md`, "What limits the rest"): a jet that stands where it should, which the
  winter winds of eastern Asia, the Great Plains and the North Atlantic wait on; July's wind off the Gulf of Mexico;
  deserts' summers 3–5 °C cool; Eurasia's inside mild and its western shore cold in winter; western Europe half
  again too wet, the eastern United States at half its rain, Tibet (167 mm, 490) dry, the Ganges plain at a fifth of its rain though its winds are about right (the monsoon rains out over Burma and the Deccan), Nairobi wet;
  the Arctic's summer ice 1.2 million km² (6).
- **Oceans**: the Indonesian Throughflow, Leeuwin Current, seasonal upwelling; a tidal range map.
- **Earth A/B**: observed biomes, currents, sea ice, hazards and rivers as layers to compare.
- **Other worlds**: giants' storms that drift by date; Titan's dunes and seasons; Mars's relief;
  dunes on Mars and Venus.
- **Weather and almanac**: far teleconnections; SPI-6 and -12; weather, storms and sky taking
  `Instant`; eclipses and meteor showers in the almanac.
- **Universe and viewer**: a "next habitable system" jump; a body told as icy, ocean or rocky;
  nebulae on the star view's backdrop; clouds over true colour; proper motions.
- **Names**: constellations named by the
  people who look at them; cultures' names on their map.
- **Peoples**: each step of technology fitted to its own date (proposal 0013); farmers take steppe and good land that herders and hunters held (Kazakhstan, Mongolia, eastern
  Australia, the pampas), as the modelled steppe is too wet and farmers cross to Australia; technology that lags with loneliness and not only youth.
- **States**: nomads who share land with towns; vassals and leagues; wars and falls over time.
- **Towns**: half as many in England as it had, on coarse grids; few at passes in made worlds, whose people keep to gentle ground.
- **Local maps** (proposal 0014): seas and lakes named;
  what industry and later steps do to the land; rivers' courses cross where world cells crowd them, and long straight ones have ruled gullies; standing (free, bound) by culture; prices, and years of dearth.
- **How much water a world has**, set for a made world: land painted at sea raises the sea a
  little, and stays so (Trevor, 23 December 2026); less water, or more, is how to move the
  coast. `surface_ocean_gel_km` already sets the sea's level.
- **Structure**: only `geoforge-store` should read or write files (the pipeline, the ephemeris's
  charts, the viewer and the CLI still do).
