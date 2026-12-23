---
id: SURFACE
name: Surface Area
tagline: The layers that build a world's surface, from plates to biomes and giants' cloud bands.
description: |
  The surface area holds the generators of a body's surface layers: tectonics,
  geology, elevation, the atmosphere model, circulation and climate, hydrology
  and erosion, biomes, the cloud bands of giants, and the rigid-lid and
  ice-shell models of other worlds.
---

# Surface Area

Each layer is filled by a generator chosen by the body's preconditions, so later layers work
unchanged whichever model filled an earlier one. Generators read only their declared inputs
and the world seed.

## Features

- [Shared Surface Rules](COMMON/README.md): Noise, preconditions, gravity-scaled relief, ramps and blurs.
- [Plate Tectonics](TECTONICS/README.md): Plates, crust, boundaries and plate motion.
- [History](HISTORY/README.md): A world's past as events on today's map, and the fields compiled from them.
- [Crust Thickness](CRUST/README.md): How thick the crust is, from its blocks, provinces and squeezed edges.
- [Lithology](LITHOLOGY/README.md): Which rocks lie at the surface, and how old they are.
- [Geology](GEOLOGY/README.md): Geological provinces and lithology from the plates.
- [Elevation](ELEVATION/README.md): The rough heightmap from provinces, plates and crust age.
- [Atmosphere Model](ATMOSPHERE/README.md): The coarse grid, transport, circulation cells and mass-conserving flows.
- [Circulation and Climate](CLIMATE/README.md): Winds, ocean currents and the climate layer: temperature and rain.
- [Heat](HEAT/README.md): The year's temperatures as a budget of heat.
- [Rain](RAIN/README.md): The air's water as a closed budget through the year.
- [Hydrology and Erosion](HYDROLOGY/README.md): Runoff, rivers, lakes and drainage, erosion, and the methane cycle of cold worlds.
- [Biomes](BIOMES/README.md): The biome of each cell from its climate and terrain.
- [Giant Bands](BANDS/README.md): The cloud bands, zonal jets, storms and polar patterns of gas and ice giants.
- [Rigid Lids and Ice Shells](LID/README.md): Tectonics, geology and elevation of rigid-lid and ice-shell worlds.
