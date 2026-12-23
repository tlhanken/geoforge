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
2. **Safety.**
   - stored products are checked against their hash when read, so damage shows;
   - files are written whole or not at all, and one program at a time writes to a world;
   - the viewer refuses requests from other sites, limits what a request may cost, and runs one
     generation at a time;
   - `serde_json` and `crossbeam-epoch` past their advisories; no arithmetic overflow in a
     debug build (`universe/halos.rs`);
   - an 8-bit image brought in for a 16-bit field is reported;
   - checks run on every push, and `bloomery check` in full (its Nix half has never run).
3. **Rivers and drainage.** Breach the lowest pass instead of filling; land draining inland is
   15.7% on generated worlds (Earth 23.8%); the Great Basin drains to the sea; on Earth's own
   map gorges block the Congo and the Yangtze and the Nile dies inland; every big-river cell is
   a wetland.
4. **A relief map.** How many metres of height lie within each cell, peak to valley floor: at
   20 km a cell a high plateau and a range of the same mean height look alike. A stored, paintable
   product from the kind of ground, how thick and squeezed its crust is, its age, its rock and how
   deeply rivers and ice have cut it, checked against the relief inside Earth's cells. Local maps
   (item 8) are drawn from it. After rivers, whose cutting it reads.
5. **A faster climate.** 30 s and more whatever the map's size, the longest wait after an edit:
   the heat and rain budgets run on their own grid until they settle.
6. **Painting in the viewer.** Plates, provinces and heights first: brush, import, regenerate,
   without leaving the page. A proposal first.
7. **Population, first version.** A proposal first: carrying capacity from climate, soil, fresh
   water and coast; density; settlements by rank and spacing, set by a technology era; a stored
   product, so it can be painted.
8. **Local maps.** A proposal first: a region at a kilometre or finer that agrees with the world
   it lies in: its heights from the world's and its relief, its rivers in at the edge, its deposits
   and settlements where the world has them.

## Later, by component

Wanted, not scheduled. Each is described in `DONE.md` or `V2_ROADMAP.md`.

- **Heights and plates**: islands and land in active settings are short on generated worlds
  (19.9% of land, Earth 32.3%); round domes and plume heads; on Earth's plates the Altiplano,
  Mongolia, the Tarim, plateaus over hot mantle and the width of plate edges (the Rockies).
- **Climate**: Tibet's winters 17 °C cold, the south-western United States 6 °C cold, the
  Norwegian Sea 8 °C cold in winter; Chicago dry (267 mm, observed 950), Nairobi wet (2450, 870),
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
- **Structure**: only `geoforge-store` should read or write files (the pipeline, the ephemeris's
  charts, the viewer and the CLI still do); the geology crate is the largest and wants splitting.
- **Docs**: old plans and reviews still tracked (`docs/CODE_REVIEW_STAGE2.md`,
  `docs/STAGE_1_COMPLETE.md`, `docs/temp_subduction_zone_colors.md`, `docs/new_plan`,
  `.claude/plan`) describe v1; `V2_ROADMAP.md`'s sections are out of order.
