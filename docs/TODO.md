# What comes next, in order

The working queue. What was done, and the measurements behind it, is in `DONE.md`; detail in
`V2_ROADMAP.md`; scorecards in `V2_REALISM.md`. Reviewed as a whole on 22 December 2026: the
aim is worlds that are believable, generated or painted, so painting and what is weakest come
before more tuning on Earth. Take one item at a time; Earth's A/B page and error map go with
every change to a layer.

## The queue

Done since the review, with their measurements in `DONE.md`: painted provinces, safety, rivers,
relief, a faster climate, painting ground, heights and plates in the viewer, resources, the
technology dial and density, cultures, towns, naming styles, painting any map, peoples, homelands
and towns, plateaus that froze over.

1. **The winds that bring the rain.** What is left of the climate's worst faults is theirs: July's
   wind off the Gulf of Mexico is a quarter of the real one, so the southern Great Plains get
   half their rain; the middle Congo is dry on the modelled winds and wet on real ones; the Sahel's rain lies too far east.
   Then the south-western United States, 5 °C cold on real winds too.
2. **Local maps.** A proposal first: a region at a kilometre or finer that agrees with the world
   it lies in: its heights from the world's and its relief, its rivers in at the edge, its deposits
   and towns where the world has them, and its villages and hamlets, as many as the world counts.
3. **Heights**: ground above 3 km twice as rough as Earth's for want of flat plateaus, zigzag
   ridges on plains, small round islands.
4. **`bloomery check` in full** on a machine with Nix and the network (its Nix half has never run),
   then in the push checks.
5. **Speed**: erosion and geology on more cores; later a fast way of generating, tested against the
   full one (Trevor, 23 December 2026).

## Later, by component

Wanted, not scheduled. Each is described in `DONE.md` or `V2_ROADMAP.md`.

- **Earth's own blocks**: southern England, Belgium, Missouri and northern Alaska are drawn as
  bare 3.5 billion year old shield (generated worlds are not: their shields are all older than
  2.4 billion years), which hides their chalk, lead and flint.
- **Soils**: all flat ground within 100 km of a great river counts as its silt, so the Amazon is
  80% silt (Earth about a sixth); the Ukrainian steppe is given forest and forest soil.
- **Native life** (`ideas/native-life.md`): a biosphere of a world's own, and how much of it people
  can eat.
- **Basins inside continents** (West Siberia, Permian, Michigan) are seldom made, on Earth's plates
  or generated ones, so oil lies almost only along margins and in front of ranges.
- **Heights and plates**: islands and land in active settings are short on generated worlds
  (19.9% of land, Earth 32.3%); round domes and plume heads; on Earth's plates the Altiplano,
  Mongolia, the Tarim, plateaus over hot mantle and the width of plate edges (the Rockies).
- **Climate**: the south-western United States 5 °C cold, Beijing 5 °C warm, the
  Norwegian Sea 8 °C cold in winter; Chicago dry (435 mm, observed 950), Tibet dry (140, 490), the middle Congo dry (1016, 1798),
  Nairobi wet (2450, 870),
  the eastern Sahara wet; Antarctic summer ice 13.4 million km² (3); steppe a little wide.
- **Oceans**: the Indonesian Throughflow, Leeuwin Current, seasonal upwelling; a tidal range map.
- **Earth A/B**: observed biomes, currents, sea ice, hazards and rivers as layers to compare.
- **Other worlds**: giants' storms that drift by date; Titan's dunes and seasons; Mars's relief;
  dunes on Mars and Venus.
- **Weather and almanac**: far teleconnections; SPI-6 and -12; weather, storms and sky taking
  `Instant`; eclipses and meteor showers in the almanac.
- **Universe and viewer**: a "next habitable system" jump; a body told as icy, ocean or rocky;
  nebulae on the star view's backdrop; clouds over true colour; proper motions.
- **Names**: rivers, seas, ranges and continents named by the peoples beside them; constellations by the
  people who look at them; cultures' names on their map.
- **Peoples**: farmers take steppe and outback that herders and hunters held (Australia, the Great Plains,
  Kazakhstan); states and their borders; nomads and townspeople sharing one land; technology that lags with loneliness and not only youth.
- **Towns**: the greatest stand by great rivers too often; capitals, holy places and forts; passes; what is traded for what.
- **How much water a world has**, set for a made world: land painted at sea raises the sea a
  little, and stays so (Trevor, 23 December 2026); less water, or more, is how to move the
  coast. `surface_ocean_gel_km` already sets the sea's level.
- **Speed**: a whole world at 2048×1024 takes 3 min 17 s on two cores.
- **Structure**: only `geoforge-store` should read or write files (the pipeline, the ephemeris's
  charts, the viewer and the CLI still do); the geology crate is the largest and wants splitting.
- **Docs**: old plans and reviews still tracked (`docs/CODE_REVIEW_STAGE2.md`,
  `docs/STAGE_1_COMPLETE.md`, `docs/temp_subduction_zone_colors.md`, `docs/new_plan`,
  `.claude/plan`) describe v1; `V2_ROADMAP.md`'s sections are out of order.
