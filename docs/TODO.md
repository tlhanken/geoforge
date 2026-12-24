# What comes next, in order

The working queue. What was done, and the measurements behind it, is in `DONE.md`; detail in
`V2_ROADMAP.md`; scorecards in `V2_REALISM.md`. Reviewed as a whole on 22 December 2026: the
aim is worlds that are believable, generated or painted, so painting and what is weakest come
before more tuning on Earth. Take one item at a time; Earth's A/B page and error map go with
every change to a layer.

## The queue

1. **Painted provinces shape the heights** — done (22 December 2026). The crust has two routes:
   the world's past where the geology drew the provinces, the painted kind of ground where a
   person did (`SURFACE/GEOLOGY/design/provinces.md`, Painted ground). Every paintable product
   was tried; what is made from it changes.
2. **Safety** — done (23 December 2026, `DONE.md`). Left: `bloomery check` in full on a machine
   with Nix and the network (its Nix half has never run), then in the push checks.
3. **Rivers and drainage** — done (23 December 2026, `DONE.md`): 18.3% of generated land drains
   inland (Earth 24.0%); the rest waits on hollows in the rough heights.
4. **A relief map** — done (23 December 2026, `DONE.md`): metres from valley floor to peak within
   20 km, paintable; 74% of Earth's land within a factor of two. Local maps (item 8) are drawn
   from it.
5. **A faster climate** — done (23 December 2026, `DONE.md`): 44 → 31 s on two cores, the same
   climates. At 2048×1024 erosion (58 s) and geology (47 s) are now the longest waits, both
   mostly on one core.
6. **Painting in the viewer** (proposal 0012). Ground, heights, plates and their
   directions are done (23 December 2026, `DONE.md`). Left: any map with one number a place
   (relief, rain, temperature, crust thickness, technology, people).
7. **Population** (proposal 0013). People on a km² and towns, from what the land feeds and what its
   people can do: a technology dial from tribal to science fiction, about 1300 by default,
   paintable. Stage 1, the dial and the density, is done (23 December 2026, `DONE.md`). Next is
   stage 2: towns, named, with why each stands where it does.
8. **Local maps.** A proposal first: a region at a kilometre or finer that agrees with the world
   it lies in: its heights from the world's and its relief, its rivers in at the edge, its deposits
   and settlements where the world has them.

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
- **Heights and plates**: ground above 3 km is twice as rough as Earth's, for want of flat plateaus;
  islands and land in active settings are short on generated worlds
  (19.9% of land, Earth 32.3%); round domes, plume heads and small round islands; zigzag ridges on
  plains (the relief map shows them); on Earth's plates the Altiplano,
  Mongolia, the Tarim, plateaus over hot mantle and the width of plate edges (the Rockies).
- **Climate**: Tibet's winters 17 °C cold, the south-western United States 6 °C cold, the
  Norwegian Sea 8 °C cold in winter; Chicago dry (267 mm, observed 950), the middle Congo dry (1290 mm, observed 1900),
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
- **Names**: languages and cultures.
- **A fast way of generating**, once the full one is good: tested against it (Trevor, 23 December
  2026).
- **How much water a world has**, set for a made world: land painted at sea raises the sea a
  little, and stays so (Trevor, 23 December 2026); less water, or more, is how to move the
  coast. `surface_ocean_gel_km` already sets the sea's level.
- **Speed**: erosion and geology on more than one core; a whole world at 2048×1024 takes 3 min
  17 s on two.
- **Structure**: only `geoforge-store` should read or write files (the pipeline, the ephemeris's
  charts, the viewer and the CLI still do); the geology crate is the largest and wants splitting.
- **Docs**: old plans and reviews still tracked (`docs/CODE_REVIEW_STAGE2.md`,
  `docs/STAGE_1_COMPLETE.md`, `docs/temp_subduction_zone_colors.md`, `docs/new_plan`,
  `.claude/plan`) describe v1; `V2_ROADMAP.md`'s sections are out of order.
