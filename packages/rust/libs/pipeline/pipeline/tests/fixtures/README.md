# Known-case fixtures

Real-world inputs for the known-case tests (`tests/known_*.rs`). Built by
`scripts/known-cases/make_fixtures.py`, for Earth's blocks
`scripts/known-cases/make_blocks.py`, and for its crust `scripts/known-cases/make_crust.py`; all grids are equirectangular with pixel-centred
cells, row 0 at the north pole.

| File | What | Source |
|---|---|---|
| `earth_etopo1_360x180.png` | Earth's topography, one-degree block means, 16-bit, metres + 12000 | ETOPO1 (NOAA NCEI, Amante & Eakins 2009) at 10′, Fatiando a Terra mirror; public domain |
| `earth_homelands.csv`, `earth_farmers.csv` | Where and when farming, herding and hunting peoples began to spread, and when farmers came to 36 places, years before 1500, to the nearest few centuries | dates as commonly given: Bellwood 2005, *First Farmers*; Fort 2026, *Journal of Archaeological Research*; set down by hand |
| `earth_etopo1_720x360.png` | The same at half a degree (3×3 samples a cell), the reference the Earth heights are checked against | as above |
| `earth_relief_720x360.png` | Earth's relief: metres from the lowest to the highest land within a square 20 km across, averaged geometrically over each half-degree cell, as round(28 ln m) in 8 bits; 0 at sea (`make_relief.py`) | ETOPO1 (NOAA NCEI, Amante & Eakins 2009) at 1′, a GeoTIFF mirrored at github.com/AdianKozlica/world-heightmap-files; public domain |
| `pb2002_plates_720x360.png` | Plate index per half-degree cell, 8-bit, row order of `pb2002_plates.csv` | PB2002 (Bird 2003), GeoJSON by Hugo Ahlenius (github.com/fraxen/tectonicplates); ODC-By 1.0 |
| `pb2002_plates.csv` | Plate code, name, Euler pole relative to the Pacific (°N, °E, °/Myr) | PB2002 |
| `pb2002_steps.csv` | Boundary steps: midpoint, PB2002 class (SUB, OSR, OTF, …), plate pair, length | PB2002 |
| `earth_blocks_720x360.png` | Earth's old blocks, index per half-degree cell, 8-bit (0: none), row order of `earth_blocks.csv` | Coarse outlines (a few hundred km) of the Precambrian cratons and the young orogenic belts, drawn by hand in `make_blocks.py` from textbook maps; the Wyoming province and the Yavapai-Mazatzal crust after Whitmeyer & Karlstrom (2007), *Geosphere* 3 |
| `earth_blocks.csv` | Block index, name, kind (craton, terrane or belt), age (Ma); the old Precambrian crust the Cordillera reworked (the Wyoming province, the Yavapai-Mazatzal) are terranes of their rock's age; the belts (the Appalachians, the Urals, the Mongol-Okhotsk belt, the Altai-Sayan) are bands about their crests, drawn over the blocks they cross | as above |
| `earth_past_events.json` | Earth's past (`past_events`, GeoJSON): the Farallon slab under western North America (80–20 Ma, its heat reaching ~1500 km inland to the Rocky Mountain front) Mongolia's Cenozoic volcanism (from ~30 Ma to the Holocene, most of it since the Miocene, dated ~10 Ma for the heat it still leaves, over ~500 km round the Hangay), the Laramide orogeny (a collision ~60 Ma along the Rockies, 400 km wide), the Sevier orogeny (~80 Ma, the Nevadaplano's thickened crust from the Sierra Nevada arc to the Sevier front, 600 km) and the Basin and Range's extension (a rift since ~17 Ma, stretched by ~1.5); the continental large igneous provinces of the last 300 Myr as plume heads (the Columbia River, Ethiopia, the Deccan, Rajmahal, Paraná–Etendeka, Karoo, Siberia, Emeishan: their ages, centres and extents, each adding ~4 km of crust, its lavas and the magma ponded under it, its heat fading since; the Central Atlantic province, scattered dykes on four continents, is left out) and the large intracratonic basins over failed rifts as rifts, dated by their rifting (West Siberia, the North Sea, Dniepr–Donets, the Reelfoot rift under the Illinois basin, the Paris basin's grabens, the Congo, Amazonas–Solimões, Parnaíba, Paraná, the Central African rifts, Canning; and those with no plain rift under them, given as failed rifts of small stretching along their long axis and dated by when they began to sink: Williston, Michigan, the Permian basin's Tobosa sag, Hudson Bay, the North Caspian, Taoudeni, Chad, Eromanga with Cooper, and Chaco-Paraná); and the continents' collisions of the last 250 Myr before today's edges (Mongol–Okhotsk, Qinling–Dabie, Song Ma, Verkhoyansk–Kolyma, the Brooks Range, the Cimmerian suture of Iran and Turan, Bangong–Nujiang, the Omineca belt, the Cape Fold Belt), dated by when the ocean between closed | Humphreys (2009), *GSA Memoir* 204; Artemieva (2006), *Tectonophysics* 416 (the Cordillera's Cenozoic thermotectonic age); Barry et al. (2003), *J. Petrology* 44; DeCelles (2004), *Am. J. Sci.* 304 (the Sevier and the Nevadaplano); Wernicke (1992), *GSA DNAG* G-3 (the Basin and Range's extension); Ernst (2014), *Large Igneous Provinces*, CUP (the provinces); Allen & Armitage (2012), in *Tectonics of Sedimentary Basins*, Wiley (the intracratonic basins and their rifts); Heine, the ICONS atlas of intracontinental basins, EarthByte (how far the basins' crust is stretched against their rims'), and Dyman, Litinsky & Ulmishek (1999), USGS Open-File Report 99-381 (the North Caspian); Şengör & Natal'in (1996), in *The Tectonic Evolution of Asia*, CUP, and Metcalfe (2013), *J. Asian Earth Sci.* 66 (Asia's sutures); Monger & Price (2002), *Can. J. Earth Sci.* 39 (the Omineca belt); Moore et al. (1994), *GSA DNAG* G-1 (the Brooks Range); Tankard et al. (2009), *Mar. Pet. Geol.* 26 (the Cape Fold Belt) |
| `earth_deposits.csv` | Deposit kind, name, latitude, longitude (°) of 151 great deposits, to about a tenth of a degree | Common knowledge, typed in |
| `earth_deposits_aside.csv` | The same of 71 more deposits of coal, tin, gold, uranium and sulfur, to half a degree or so, that no rate was fitted to | Common knowledge, typed in; all but Pitinga, Beverley and Yeelirrie checked against GeoNames (CC BY 4.0) by the town each is known by |
| `earth_mountains_2048x1024.png` | Earth's ground as finely as a world's, 60°S–70°N: above, the mean height of land cells (35 m steps, one more; 0 at sea), and below it the relief within 20 km as in `earth_relief_720x360.png`, what is under 150 m as 36 (`make_mountains.py`) | Terrain Tiles on AWS (Mapzen; `elevation-tiles-prod`, zoom 6), from SRTM, GMTED2010 (USGS) and ETOPO1 (NOAA) among others; terms in `THIRD_PARTY.md` |
| `earth_ways.csv` | 122 peoples of about 1500: a place in their land, their living and their way of life; `set` are those the rule's limits were set on, `aside` those written down after | Common knowledge |
| `earth_passes.csv` | 47 mountain passes: latitude, longitude, height (m), about how many months snow closed them before ploughs, and whether carts or only pack beasts were taken over before the 19th century's roads | Common knowledge, typed in |
| `earth_plumes.csv` | Hotspot name, latitude, longitude (°): the 54 rows with coordinates | Wikipedia's *List of volcanic hotspots* (after Morgan & Morgan 2007, *GSA Special Paper* 430), typed in |
| `earth_upwellings.csv` | Upwelling name, latitude, longitude (°): the centres of the African and South Pacific superswells | Nyblade & Robinson (1994), *Geophys. Res. Lett.* 21, 765; McNutt (1998), *Rev. Geophys.* 36, 211; the African one over the African LLSVP |
| `earth_edge_ages.csv` | Plate pair (PB2002 codes), how long the edge between them has run as it runs today (Ma), what it is: India's and Arabia's collisions, the Alps, the Andes' shortening, Taiwan, Timor, the Southern Alps, California's Big Bend | Textbook onsets (India–Asia ~50 Ma, Arabia–Eurasia ~25 Ma, the Alps ~35 Ma, the Andes' Incaic phase ~45 Ma, Taiwan ~6 Ma, the Transverse Ranges ~5 Ma: Atwater & Stock 1998) |
| `earth_crust_thickness_360x180.png` | Earth's crust thickness, sediments and crystalline crust, one-degree cells, 16-bit, units of 10 m | CRUST1.0 (Laske, Ma, Masters & Pasyanos 2013), from the `crust1.bnds` model file; terms in `THIRD_PARTY.md` |

## How the topography is conditioned

- **Block means** of a 6×6 sample of each one-degree cell.
- **Big rivers are burned in**: a block that a river draining ≥ 500 000 km² crosses takes the
  river's level, where that is lower than the block mean. Without this, block means dam
  valleys narrower than a cell. The Nile below Aswan, for one, would end in a closed basin.
- **Cut-off seas are raised**: below-sea land the ocean does not reach is raised to +1 m,
  unless it is a sea of 100 000 km² or more, like the Caspian.

The 10′ source still dams the Congo where it cuts the Crystal Mountains. The cuvette fills
as a lake, so no test asks whether the Congo reaches the sea.

## Attribution

Laske, G., Masters, G., Ma, Z. & Pasyanos, M. (2013), Update on CRUST1.0: a 1-degree global
model of Earth's crust, *Geophys. Res. Abstracts* 15, EGU2013-2658. Bird, P. (2003), An updated digital model of plate boundaries, *Geochem. Geophys. Geosyst.*
4(3), 1027, doi:10.1029/2001GC000252. Amante, C. & Eakins, B. W. (2009), ETOPO1 1 Arc-Minute
Global Relief Model, NOAA Technical Memorandum NESDIS NGDC-24.
