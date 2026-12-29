# Local maps

- Proposal #: 0014
- Start Date: 2026-12-25
- Status: implemented, stages 1 to 3 (Trevor, 25 December 2026: "Go to local")
- Origin: TODO item 1; proposal 0013, "Where they gather"

## Summary

A map of any place on a made world, some 80 km across at 200 m to a cell, drawn from what the world
already holds there: its heights, rivers and lakes, climate, deposits, towns, roads, peoples and how
many of them there are. It adds what a world map cannot show: streams and valleys, fields and woods,
villages and hamlets with their names and what their people do, mines, mills, markets and lanes. It
is worked out whenever asked and never stored, so painting the world changes it.

## Motivation

A world map's cell is some 40 km across. That is a week's play, and it holds a few hundred
villages. A game master needs the map a party walks over; a program that builds a finer world needs
the same in files.

## Design

### Two promises

1. **It agrees with the world.** Averaged back, its heights, warmth, rain and people are the world's.
   Rivers come in where the world has them, as full. Its towns are the world's towns.
2. **It agrees with itself.** A village is the same village, of the same name, size and place, whichever
   map it is seen on. So whatever names or places something is drawn from the world cell it lies in
   and never from the map's edges. Erosion does see the map's edges, so it runs over a wider country
   than is shown; streams may differ a little between two maps that overlap, places do not.

### The ground

1. **The lie of the land**: the world's heights through a smooth surface, bent a little by noise so the
   world's cells do not show.
2. **Roughness**: noise as strong as the world's relief says (`relief`: metres between valley floor and
   peak within 20 km), so a high plateau stays flat and a range does not.
3. **Rivers**: each of the world's rivers gets a course through its cells and a bed that only falls.
   Its valley is cut along that course, wide on plains and narrow in hills.
4. **Rain wears it down**: water runs down the surface, gathers, and cuts by the usual law (faster
   with more water and slope), so valleys branch as real ones do. The world's rivers bring their
   whole flow in from beyond the map.
5. **Coast and lakes** follow from the heights.

### Climate, and what grows

The world's warmth, cooler with height above the cell's own; its rain, more on high ground. The
world's own rules for biomes, run on those, give tree lines and dry valleys. Flat ground by water is
marsh or meadow.

### What lies under it

A place's report already draws how many deposits of each of 21 kinds a country holds. The map puts
those same ones down, ten small ones to each (a few pits), and the giants where the world has them. A deposit is worked if people live by
who know it and can dig that deep; others show as known or as not yet understood.

### Villages, hamlets and small towns

The world says how many people a cell has. **Domesday** (1086; proposal 0013 has the measures) says how they
are spread: ten places on 100 km² where ten people live on each, and twice the people make 1.4 times as many
places, each 1.4 times as large. Sizes differ a lot: one place in ten under 3 households, half under
15, one in ten over 48. Places lie on dry, level ground by water, with good land about them. Hills scatter
people. Some 5% live in market towns too small for the world map.

Herders' and hunters' lands follow the same law with far fewer people: camps, days apart. Where the
world has nobody, neither has the map.

### Fields, pasture and woods

England farmed about a hectare for each person in 1300, a third of it fallow. Each place takes that much
of the best land nearest to it, by the cost of getting there and the slope; meadow by the water;
then grazing; and the woods keep what is furthest and steepest, 15% of the land at Domesday's
density and 10% at 1300's, nearly all of it where few live.

### What people do

Counted from Domesday (12,099 places) and the later tax rolls:

| What | Measured | Used |
|---|---|---|
| Households with land of their own | 40% villagers, 13% free | half of all |
| Cottagers, who work for others | 32%, and 10% enslaved | the rest, less the trades below |
| A mill | one to 45–50 households, at any size of place | one to 60, on a stream; windmills where there is none |
| A church | 28% of places of 10–15 households, 48% of 20–30, 65% of 50–80, 86% over 130 | 1 − e^(−households/40) |
| Fishery; salt-pans | 1 to 19%; 0 to 16%, more in larger places | by water; by a flat shore |
| Work in 1381, towns and all | 57% farming, 19% crafts, 24% services | in villages 12% crafts and 15% services |

A place also works what lies about it: miners by a worked deposit, woodcutters and charcoal burners by
woods, shepherds by pasture, fishers by water, innkeepers and ferrymen on roads. Other steps of
technology shift the shares: hardly a craft among the tribal, machines and shops from the industrial
on. Nothing here names a year.

### Ways

The world's roads find their way over the local ground: round hills, by fords and bridges. Each
village's lane goes the cheapest way to its market town, and lanes that run together become one, so
they branch like streams.

### Trade

Trade is modelled, in two halves, simply:

- **Local**: every place belongs to a market. What it makes beyond its own needs goes there: grain, wool,
  timber, fish, ore.
- **Between towns** (world): a town sells what its country makes more of than it uses and buys what it
  lacks from the nearest that has it, by the haulage costs there already are. Grain goes far
  only by water; salt and iron go overland; cloth, gems and gold go anywhere. The roads then carry something
  and not only an amount.

No prices, merchants or years of dearth: those are a game's to play out. The flows tell it where a blocked
pass or a lost harbour would hurt.

### API

```rust
// geoforge-local-terrain
Window::new((lat, lon): (f64, f64), km: f64, cell_km: f64, radius_km: f64) -> Result<Window, Error>
Guide::read(products: &Products, grid: &AnyGrid, body: &BodyContext, seed: Seed) -> Result<Guide, Error>
Terrain::make(guide: &Guide, window: Window) -> Terrain   // heights, water, warmth, rain, cover
// geoforge-local-country
Here::read(products: &Products, grid: &AnyGrid, body: &BodyContext, seed: Seed) -> Result<Here, Error>
Country::settle(here: &Here, guide: &Guide, terrain: &Terrain) -> Country   // places, fields, mines, ways
// geoforge-local-map
make(world: &World, lat, lon, Options) -> Result<LocalMap>
LocalMap::page() -> Result<String>
LocalMap::write(dir)   // map.html, map.png, height.png, places.geojson, ways.geojson, …
```

`geoforge local DIR --lat D --lon D [--km 80] [--cell 0.2] [--to DIR]`, and in the viewer "Map this
place" on a pin.

### Files

A page that opens anywhere (pan, zoom, pick a place to read about it), the map as a picture, heights as a 16-bit
image with its scale, land cover, and GeoJSON for places, ways, waters and deposits, all with their
place on the globe, for QGIS, Blender or a game.

## Checked against Earth

On Earth's real heights, southern England: places on 100 km², the nearest neighbour's distance, the spread
of sizes, households to a mill, and churches by size, each against Domesday; field and wood shares against
1300. Relief and how streams branch against real ground.

## Alternatives Considered

- **Raise the whole world's resolution.** 200 m is 25,000 times as many cells.
- **Fixed sheets with matched edges.** Two maps would agree to the metre, but seams show as
  straight ridges. Drawing places from the world's cells gives the agreement that matters.
- **Store local maps.** Then painting the world would not change them. Editing a local map by hand
  is worth having later, kept as patches over what is worked out.
- **A full market model with prices.** Much more to set and explain, for little a map shows.

## Stages

1. The ground: heights, water, climate, cover.
2. The country: places, fields, mines, ways, what people do. The page and files; the command; the viewer.
3. Trade between towns.
4. Later: editing a local map; streets of a town; more for the industrial and later steps.

## Open Questions

1. Should standing (free, bound, enslaved) differ by culture? Domesday's shares are England's under one
   conquest. For now places tell only what people do.

## Sources

- Hull Domesday Project, as in proposal 0013: households, mills, churches, fisheries, salt-pans.
- Broadberry, Campbell and van Leeuwen 2013, *Explorations in Economic History* 50: work in 1381.
- Broadberry and others 2010, *English economic growth 1270–1700*: 11.5 million acres of arable in 1300.
- Langdon 2004, *Mills in the Medieval Economy*: some 10,000 mills in England in 1300.
- Rackham, *Ancient Woodland*: woods over 15% of England in 1086.
- Braun and Willett 2013, *Geomorphology* 180–181: solving river erosion downstream to up.
