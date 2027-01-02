# Geoforge realism check

## Scorecard: plates run forward (19 December 2026)

The same 32 seeds with `METHOD=drift` (proposal 0009, branch `plates-forward`: the plates
run forward 250 Myr from a supercontinent round a Tethys-like embayment, and the run's
rifts, collisions and sutures are the world's past), against the partition (above):

| Measure | Earth | Partition | Drift | Earth's percentile among drift worlds |
|---|---|---|---|---|
| Land 60°S–60°N under 200 m, % | 28.3 | 25.9 | 32.3 | 38 |
| Land at 1–2 km, % | 15.0 | 12.6 | 13.2 | 69 |
| Land above 4 km, % | 2.1 | 2.0 | 0.6 | 94 |
| Mean land height, m | 687 | 662 | 553 | 91 |
| Rugged land, % | 27.3 | 20.5 | 17.5 | 97 |
| Plateau land, % | 8.7 | 7.4 | 4.5 | 91 |
| Islands | 26 | 15.0 | 14.3 | 97 |
| Land in active settings, % | 32.3 | 21.2 | 16.4 | 100 |
| Largest drainage basin, Mkm² | 5.8 | 11.5 | 8.7 | 22 |
| Rivers to the sea over 10 000 m³/s | 19 | 26.2 | 26.4 | 11 |
| Land rain 60°S–75°N, mm | 863 | 1101 | 1117 | 0 |

Earth falls outside the drift worlds' 10th–90th percentile on 10 of 28 measures (the
partition's 13): the drainage basins come into range (continents big and compact, not
blobs), the climate stays as wet, and the high ground falls short. Why, measured on six
seeds before erosion and on Earth's plates:

- On Earth's plates the model builds its plateaus well (Tibet 4560 m against 4660, on 65.6
  km of crust against CRUST1.0's 66.8). Its regional misses are elsewhere: the Altiplano
  (2640 m against 3155; 52 km against 60), Mongolia (1120 against 1620; 39 against 48),
  the Tarim (475 against 1390: a basin filled high between ranges), Mexico, Anatolia.
- A drift world ends with ~3,000 km of continent-against-continent collision front closing
  at ~2.9 cm/yr (12 seeds at 1°, unstretched crust; with the Tethys-like start ~4,500 km),
  against roughly 8,000 km on Earth; the geology builds collision belts on most of it. Its plates
  move at 4.0 cm/yr (rms), continents at 3.0; a partition world's at 6.5 and 5.6, with
  ~10,000 km of collision front at 6.5 cm/yr. Drift worlds hold a third of the partition's
  orogenic plateaus and inland uplifts.
- Slowing the partition's plates (top speed 10 → 6 cm/yr) raises its land (662 → 744 m,
  lowlands 26 → 16%): slower spreading leaves older, deeper ocean floor and a lower sea.
  A world's plate speeds act on its heights mostly through its sea's level.

Tried and not kept: slivers of continent drawn off margins by slabs (the Cimmerian blocks,
India: 1–6 a run; no more collision front at the end, more broken continents); continents
joining only when their collision stalls (no more front); convergent edges cut where
continents meet (changes partition worlds, not drift's); the slab's push reaching 700 km
inland, not 500 (the Altiplano lower, two known cases lost).

### Follow-up: what rivers carry (31 December 2026)

Runoff was fitted on 31 basins whose size on the half-degree grid is within a factor of 1.5 of the real one, twice over: on GPCP's rain with
ERA-Interim's warmth, and on the model's climate with each basin's rain scaled to the real total. Error is the RMS of log10 yield.

| Runoff | observed climate | model's, rain scaled |
|---|---|---|
| Budyko, the year's totals | 0.265 | 0.263 |
| By the month: 250 mm of soil, power 1.5, 0.85 of the demand | 0.243 | 0.197 |
| … 1.0 of the demand | 0.220 | 0.212 |
| … 1.15 | 0.229 | 0.257 |
| 150 mm of soil, 1.0 | 0.246 | 0.289 |

Kept: 250 mm, 1.5, 0.95. All 31 were used to fit, none held out.

### Follow-up: drift soundness, past events, oceanic peaks, and Wilson-cycle rifting (20 December 2026)

12-seed paired check at 512×256 (`METHOD=drift`, seeds 1–12) comparing the original `plates-forward`
baseline (`drift`), the default partition (`crust`), and the updated run (`drift_final`):

| Measure | Earth | Partition (`crust`) | Drift (before) | Drift (after) | Earth pct (after) |
|---|---|---|---|---|---|
| Land share of surface | 0.295 | 0.307 | 0.302 | 0.291 | 50 |
| Land 60°S–60°N at 0–200 m, % | 28.3 | 22.4 | 33.4 | 32.7 | 25 |
| Land 60°S–60°N at 2000–4000 m, % | 4.0 | 3.8 | 2.7 | 4.8 | 33 |
| Land 60°S–60°N above 4000 m, % | 2.1 | 2.4 | 0.8 | 2.3 | 42 |
| Height bands, L1 from Earth | 0.0 | 28.1 | 23.6 | 18.7 | — |
| Mean land height 60°S–60°N, m | 687 | 727 | 567 | 698 | 42 |
| Rugged land, % | 27.3 | 22.2 | 18.5 | 24.1 | 75 |
| Plateau land, % | 8.7 | 8.9 | 5.3 | 9.7 | 33 |
| Plateaus (>1500 m, 0.25 Mkm²) | 7.0 | 6.2 | 5.2 | 9.8 | 21 |
| Islands (25k km²–2.5 Mkm²) | 26.0 | 14.9 | 14.2 | 18.8 | 92 |
| Land in active settings, % | 32.3 | 21.3 | 17.3 | 19.9 | 100 |
| Drainage basin #1 / #2, Mkm² | 5.8 / 3.9 | 12.4 / 7.7 | 8.7 / 5.4 | 7.4 / 5.6 | 25 / 17 |
| Land rain 60°S–75°N, mm | 863 | 1148 | 1120 | 1199 | 0 |

Earth falls outside the 10th–90th percentile on **7 of 28** measures (down from 11 in `drift` and
13 in `crust`): mean land height (+131 ± 41 m), >2 km (+2.1 ± 0.6%), >4 km (+1.5 ± 0.4%),
rugged land (+5.6 ± 1.6%), plateau land (+4.4 ± 1.2%), and islands (+4.7 ± 2.1) all moved toward
Earth by >2 SE, and drainage basin #2 came into range.

What changed (all specified and tied in Bloomery; `Tectonics::VERSION` 13 → 14, `Geology::VERSION`
39 → 40, `Elevation::VERSION` 30 → 31):
- `geoforge-drift`: exact cardinal spherical meridian/parallel edge lengths in `forces.rs` and
  `COHERENT_FULL = 2/π` speed coherence scaling; exact area-weighted continental volume
  conservation across `step`, `thicken`, `stretch`, `give`, and `join`; linear `parting` fade,
  gradual `pressing` decay, and floor-filling of divergent small inter-plate gaps; vigour-scaled
  continental rifting and mixed-plate ocean-only splitting (`proc7`, 1.28 g / vigour ~3.5, stays
  at 12 plates instead of collapsing to 5); Wilson-cycle suture-guided triple-junction rifting
  with volume-conserving failed arms (`drift/src/rift.rs`).
- Past events and crust: single connected `MultiPoint` events (with 2-hop rift coastal bridging
  and internal spatial sub-caps in `geoforge-history`) eliminate the 15° tile overlap explosion
  (seed 1 `beta` max 2,453,790 → 7.88; 12-seed median max 7.94, mean p99 3.83; `past_events`
  639 → 192 on seed 1); already-joined collisions keep their piled `root_km` (10–30 km,
  defaulting to 10 km when absent); `geoforge-crust` stops double-thinning rifted margins
  (`eff_beta = (beta * taper).max(1.0)`); `history::drifted()` retires drawn failed rifts
  alongside drawn sutures.
- `geoforge-elevation`: restored oceanic volcanic-arc cones and hotspot seamount ridges under
  isostasy (`drift_final-1` oceanic `VolcanicArc` rough max 214 → 4,504 m, 360 emergent cells;
  `OceanicHotspotTrack` rough max −900 → +851 m). Earth-plates regional check unchanged within
  noise (`ab-drift` → new: land per-cell MAE 335.6 → 337.1 m, regional 220.1 → 221.2 m, bias
  −29.7 → −26.9 m; sea per-cell 587.5 → 586.8 m, regional 371.5 → 370.7 m).

### Follow-up: heights (25 December 2026)

What changed is in `DONE.md`. How far heights differ between neighbouring cells of 20 km (the spread over three by
three), at the middle of each band, m:

| Ground at | Earth (ETOPO1) | before | now |
|---|---|---|---|
| 0–200 m | 24 | 15 | 14 |
| 200–500 m | 46 | 46 | 36 |
| 500–1000 m | 103 | 82 | 70 |
| 1–2 km | 170 | 141 | 141 |
| 2–3 km | 318 | 563 | 323 |
| over 3 km | 236 | 492 | 308 |

Twenty worlds at 512, seeds 1–20, against Earth (`scorecard.sh`):

| Measure | Earth | before | now |
|---|---|---|---|
| Land 60°S–60°N under 200 m, % | 28.3 | 31.5 | 24.2 ± 2.1 |
| Land above 4 km, % | 2.1 | 2.2 | 2.0 ± 0.4 |
| Mean land height, m | 687 | 689 | 744 ± 45 |
| Plateau land, % | 8.7 | 9.3 | 10.0 ± 1.3 |
| Rugged land, % | 27.3 | 22.8 | 20.6 ± 1.8 |
| Islands | 26 | 18.9 | 19.5 ± 1.4 |
| Land draining inland, % | 24.0 | 17.1 | 21.3 ± 1.9 |
| Land in active settings, % | 32.3 | 19.1 | 17.8 ± 1.4 |
| Steppe, % of land | 10.9 | 16.0 | 16.6 ± 0.7 |

Earth lies outside the worlds' 10th–90th percentile on the last two alone, of 28. Still open: ground below 1 km is
a quarter to two fifths smoother than Earth's, and the bands of height sit further from Earth's (26 points of 100, from 20).

### Follow-up: low ground as rough as Earth's (31 December 2026)

Hills a cell across started lower than wide ones, and rivers then wore them most; and on low ground none could rise or
sink past 45% of its height. Hills of every size now start as high, and may reach 80%. The spread of heights over 3×3 cells
(about 50 km), middle value of each band, m, Earth's from a 10-minute grid:

| Height | Earth | seed 42 before | now |
|---|---|---|---|
| under 200 m | 13 | 8 | 13 |
| 200–500 m | 25 | 18 | 31 |
| 500–1000 m | 58 | 44 | 64 |
| 1–2 km | 103 | 68 | 102 |
| 2–3 km | 201 | 92 | 131 |
| over 3 km | 159 | 277 | 285 |

Eight worlds at 512, before and after on the same seeds: land draining inland 13.6 → 15.5% (Earth 24.0), the largest basin
8.3 → 7.3 million km² (5.8), rugged land 23.0 → 24.0% (27.3), land at 0.5–1 km 25.0 → 23.9% (20.3); the shares of land and
sea, mean height and climates hold. On Earth's plates, land under 500 m has 115 m of relief between neighbouring half-degree
cells (Earth's 142), and the overlap of land above 1 km with Earth's falls from 0.46 to 0.45, now a recorded gap: hills as
high as Earth's, but in places of their own, blur a broad swell's edge.

### Follow-up: islands off hilly coasts (31 December 2026)

A shelf was planed whatever its rock, so almost no island stood on one. Its hills are now those of ground 250 m up, cut down 40 m by the waves, and
stand out where they pass the sea. Islands by size at 2048×1024 (corners joined), Earth's heights on the same grid:

| Islands, km² | Earth | seed 42 before | now |
|---|---|---|---|
| 2,000–10,000 | 108 | 45 | 99 |
| 10,000–25,000 | 17 | 25 | 33 |
| 25,000–2.5 million | 37 | 15 | 18 |

Eight worlds at 512, before and after on the same seeds: islands over 25,000 km² 20.1 → 22.8 (Earth 26), land under 200 m
24.7 → 25.8% (28.3), mean height 801 → 791 m (687), land's share 0.285 → 0.288 (0.295). On Earth's plates no case is lost.
Tried and not kept: volcanoes further apart or higher on ocean arcs (as many islands as before), and hills
on shallow seas past the shelf (no change).

### Follow-up: moist air, an overturning that pays its way, and mountains upwind (24 December 2026)

Trevor: "Keep going till you get climate right before we go local". What changed, each a general rule:

- **The annual balance is a moist one** (`geoforge-physics`): what moves between latitudes is the
  air's warmth and the heat in its vapour (Flannery 1984; Hwang & Frierson 2010). Earth's tropics come
  out as even as they are, and a warmer world has less of a contrast. Clouds turn away more of a low sun.
- **Snow is a pack** that builds, melts by the degree-day and leaves an ice sheet where it lasts; dry
  soil lags the season's rain, so dry seasons are hot; ground that averages under −20 °C starts under
  old snow (without it Antarctica's driest middle melted bare on observed winds).
- **The overturning only moves heat.** Its warmth had come from nowhere. Now the rest of the sea
  pays for it, and the balance by latitude has it: 0.45 PW on Earth, near the 0.5 PW measured across 47°N.
  Nothing else in the model tells north from south, and Earth's sea-level north is 2.3 °C the warmer.
- **The rain belt leans** to the warmer side (Bischoff & Schneider 2014).
- **Mountains upwind hold warmth back** as far as 2,200 km: southerlies had warmed the Kazakh steppe
  as though Iran and the Hindu Kush were not there.

| Earth, 1024 × 512 | own winds, before | now | observed winds, before | now |
|---|---|---|---|---|
| land, annual mean, RMSE °C | 3.02 | 2.86 | 2.84 | 2.42 |
| land, warmest month | 3.51 | 3.01 | 3.48 | 2.84 |
| land, coldest month | 4.10 | 4.01 | 3.74 | 3.40 |
| land log10-rain RMSE (pattern) | 0.30 (0.80) | 0.30 (0.79) | 0.25 (0.86) | 0.25 (0.85) |
| Köppen: the five groups | 0.786 | 0.792 | 0.780 | 0.789 |
| Köppen: all 30 classes (Earth fills 27) | 0.521 | 0.547 | 0.553 | 0.576 |
| north less south, sea level (Earth 2.3) | 1.3 | 2.0 | | |
| rain on the sea 5–15°S, mm (Earth 1094) | 1533 | 1360 | | |

"Observed winds, before" also had observed seas; "now" has the model's own, driven by those winds.

Six made worlds: BW 13.9 → 15.5% of land, BS 14.0 → 15.5%, mean 13.9 → 14.4 °C. Heavy worlds stay
thawed. `known_cases::earth_climate` 190 → 196 of 253: fourteen gaps closed (Tehran, Astana, Chicago's
and Riyadh's rain, the Congo, the outback, the Norwegian Sea and Baltic among them), eight cases lost
(the Arctic's summer ice, Yakutsk and Arctic Alaska a little mild, central Europe a little cold).

**What limits the rest.** The heat budget's constants were refitted by Gauss–Newton on alternate 30° sectors
and scored on the others, on three Earths: own winds, observed winds, and everything observed. The last
says what the budget itself gets wrong: 2.0 °C in the year and 3.2 in the coldest month, however it is tuned.
Refitting the rain all over again raised the fitted half and lowered the other, so only
two fifths of that step was taken. The worst left: deserts' summers 3–5 °C cool, the inside of
Eurasia 5 °C mild in winter and its western shore as much too cold, western Europe half again
too wet, the eastern United States at half its rain. Observed rain in place of the model's would
raise 0.55 to 0.66 of the full Köppen map, observed temperature to 0.71, better winds only to 0.58.

**Tried and dropped** for not helping land the constants had not seen: evaporation held to the sunlight,
the wet season's clouds, heat released where rain falls, still ground stirred by the wind (in all air, and in mild air alone),
a gentler lapse in cold air, exchange by local gradient; and, for the winds, waves driven by rain and by heat in
one layer and two, pressure read from temperature, waves off mountains (right under the real jet, wrong
under ours, which stands 15° too far poleward), and stronger winter highs (better winds, worse climate).

### Follow-up: plateaus that froze over (24 December 2026)

On seed 11 (1.58 g, tilted 8.5°) a flat plateau at 2,070 m and 33° S averaged −47 °C beside a
warm sea. Height explained 21 °C of it (10.2 °C/km under that gravity). The rest was a runaway in
the heat budget: the first snow took away the warmth high ground gives its thin air and
whitened it, and once below −20 °C it counted as a sheet whiter than any on Earth; some 200 W/m²
between bare and frozen ground. The same fault made Tibet 9 °C too cold. Now:

- high ground keeps its warmth under snow and loses it only under an ice sheet;
- snow and a sheet together reflect what Antarctica shows from space (0.68 with the open
  planet's 0.3; it had been 0.75);
- a sheet lies where it is bitterly cold, and all year where the warmest month stays below −14 °C;
- water crosses latitudes with all of the wind beyond the tropical cells (the return flow aloft that takes a
  third of it back belongs to the cells).

The heat budget's constants were fitted again on alternate 30° sectors, held near their old
values, with a cool, heavy world's 2.5 km plain in the loss beside Earth. That guard matters: a refit on Earth alone scored
as well there and froze 6–14% of the low-latitude land of three made worlds. On the sectors it had not seen the
prototype's error fell from 3.14 to 2.98 °C on own winds and 2.83 to 2.60 on observed ones.

| Earth, 1024 × 512 | own winds, before | now | observed winds, before | now |
|---|---|---|---|---|
| land, annual mean, RMSE °C | 3.19 | 3.02 | 3.04 | 2.84 |
| land, warmest month | 3.10 | 3.51 | 3.39 | 3.48 |
| land, coldest month | 4.75 | 4.10 | 4.13 | 3.74 |
| land, annual range | 4.85 | 4.68 | 4.49 | 4.45 |
| land above 1500 m, annual mean (bias) | 5.90 (−4.8) | 4.16 (−2.0) | 5.93 (−4.6) | 4.29 (−2.6) |
| land log10-rain RMSE (pattern) | 0.29 (0.82) | 0.30 (0.80) | 0.27 (0.85) | 0.25 (0.86) |
| 35–65° | 0.24 (0.54) | 0.21 (0.67) | 0.25 (0.55) | 0.22 (0.65) |
| 12–35° | 0.34 (0.84) | 0.36 (0.79) | 0.30 (0.87) | 0.30 (0.86) |
| Köppen cell agreement | 0.758 | 0.758 | 0.748 | 0.750 |

The warmest month is worse for Antarctica's sake (its summers 3.9 °C warm, were 1.7).

| Low-latitude land (within 55°) | before | now |
|---|---|---|
| seed 11, 512 wide: over 12 °C colder than its height allows / the worst place | 16% / 46 °C | 0.1% / 13 °C |
| seed 10, a cold heavy world: the same | 5.9% / 35 °C | 6.7% / 28 °C |

On seed 11 plains at 1.5–2.5 km now run 6–10 °C warmer than height alone would have them; Earth's
own run 6–8. On seed 10 ice lies where height alone averages −12 °C. Six worlds with Earth's body change
little: BW 16.1 → 13.9%, BS 13.1 → 14.0%.

`known_cases::earth_climate`: 193 → 190 of 253. Six gaps closed (Lhasa's and Utqiagvik's means, the Great
Basin, California, Los Angeles's dry summers, the central Arctic's summer ice); nine cases were
lost, recorded as gaps, five of them by a hair (London's range, Tehran, Yakutsk's and Lhasa's rain,
the Australian high; the others are Beijing 4.6 °C warm, Buenos Aires's rain, the outback and
the Sea of Okhotsk).
Downstream four more are recorded: the Ganges plain feeds 15 people a km² (want 30; its rain is a third of the
real), the Sahara's edge 0.8 (0.5), and Europe is one city short at 20,000 and at 40,000.

Rain where it was worst, mm (observed; own winds before → now; observed winds before → now): northern Great Plains (697)
397 → 560, 169 → 323; Kazakh steppe (428) 893 → 799, 454 → 431; middle Congo (1798) 1005 →
1016, 2548 → 2535; Tibet (490) 300 → 140, 622 → 529.

**What limits the rest.** The southern Plains stay at half their rain: July's modelled wind off
the Gulf of Mexico is 1.1 m/s, observed 4.0. The middle Congo is dry on own winds and wet on
observed ones. Both are the winds' faults, not the rain's. The south-western
United States stays 5 °C cold on either.

**Tried and dropped.** Still air stirred by sunlight (Antarctica 6 °C warm, the ice unmoved); sheets
judged by the summer alone (Siberia 4 °C warm); storms mixing by the local gradient; snow's whiteness hidden by moist
air; a rain threshold that follows the latitude's mean warmth outside the tropics.

### What was tried for the Ganges and winter's winds (31 December 2026)

**The Ganges plain's rain** (562 mm, observed 1,285) was looked for in the rain layer and not found. Thirteen settings of six rules were
run on Earth against observed rain (correlation over land 0.773 as it stands): eddies along the monsoon's trough, more
rising there, easterlies north of it, and mixing over hot land, in the tropics and outside. All but one lower the
Ganges' rain; that one, rain falling sooner over hot land, brings 663 mm and wets the Sahara (159 mm for 38) and the
Deccan more. None raises the correlation.

**Winter's winds** were set against observed ones: January's wind is from the south over China (+2.6 m/s, observed
−2.2) and the Great Plains (+2.8, −1.7), and the Chaco's summer wind from the north is missing (+1.0, −2.5). A
wave in the lee of mountains (Charney and Eliassen) made the fit worse at every strength tried, and highs and lows
over land and over high ground, summer and winter, with the mean drift, fitted together, take away under 4% of the
error.

### Follow-up: temperature from a heat budget (22 December 2026)

Seasons come from a budget of heat stepped through the year (`geoforge-heat`, proposal 0011, with
the held-out scores) instead of rules for continentality. Against ERA-Interim, 1024 × 512:

| | own winds, before | now | observed winds, before | now |
|---|---|---|---|---|
| land, annual mean, RMSE °C | 3.55 | 3.19 | 3.52 | 3.04 |
| land, warmest month | 6.43 | 3.10 | 6.37 | 3.40 |
| land, coldest month | 5.79 | 4.75 | 5.68 | 4.13 |
| land, annual range | 9.95 | 4.85 | 9.80 | 4.49 |
| sea, annual mean | 2.49 | 2.31 | 1.94 | 1.78 |
| land log10-rain RMSE (pattern) | 0.30 (0.80) | 0.29 (0.82) | | 0.27 (0.85) |
| Köppen cell agreement | 0.736 | 0.758 | | 0.748 |

Rain at 35–65° places a little worse (pattern 0.64 → 0.54). Six generated worlds: BW 15.8 →
17.2%, BS 16.5 → 14.0% (Earth 16.2, 11.0), land draining inland 18.2 → 15.7% (Earth 23.8).

Sea ice lasts the year where the warmest month stays under 1 °C (was −6, set to the old model's
cold polar summers): 5.8 million km² in the Arctic on ERA-Interim's temperatures, about 6
observed.

`known_cases::earth_climate`: 192 → 193 of 253; eighteen gaps closed and seventeen cases lost,
recorded as gaps (rain at Astana, Chicago and Riyadh; Lhasa's and Phoenix's means; Antarctic
summer ice). Mars's polar-winter gap closed too.

### Follow-up: winds turned by high ground (22 December 2026)

Swapping observed winds into the rain model one ingredient at a time put all the rain that
Geoforge's own winds cost in the east–west pattern of the winds within 22° of the equator, most
of it over the western Indian Ocean: the July winds blew straight into East Africa where the
Somali jet runs along it. The layer near the ground now answers high ground as a linear layer
on a turning world does (`geoforge_atmosphere::terrain`), in place of a projection that sent the
wind evenly round both sides. Its five constants were fitted on alternate 60° sectors; in the
prototype, tropical wind error (squared, relative) on the others fell from 0.75 to 0.63. The rain's
constants were not touched.

| Earth, own winds (1024) | before | now | observed |
|---|---|---|---|
| land log10-rain RMSE (pattern) | 0.31 (0.77) | 0.30 (0.80) | |
| 0–12° | 0.30 (0.25) | 0.29 (0.30) | |
| 12–35° | 0.38 (0.76) | 0.36 (0.80) | |
| 35–65° | 0.22 (0.60) | 0.21 (0.64) | |
| wind error 0–25°, January / July, m/s | 2.80 / 3.75 | 2.57 / 3.50 | |
| off Somalia in July (east, north), m/s | 4.5, 3.9 | 4.9, 6.1 | 12.7, 10.5 |
| Köppen cell agreement | 0.732 | 0.736 | |
| annual temperature RMSE, °C | 3.33 | 3.24 | |
| SST departure correlation (60°S–60°N) | 0.52 | 0.52 | |
| six generated worlds: BW / BS, % | 11.0 / 14.3 | 15.8 / 16.5 | 16.2 / 11.0 |
| six generated worlds: land draining inland, % | 11.1 | 18.2 | 23.8 |

**Known cases fell**: `earth_climate` 201 → 192 of 253. Four gaps closed (Buenos Aires's and
Chicago's rain, Tibet, Ulaanbaatar) and thirteen cases were lost, recorded as gaps; five
of those miss by under a tenth of their limit. The worst are Cape Town (6 °C warm), Perth's,
Vancouver's and Lhasa's rain, and the Nile dying inland.

**Tried and rejected.** Tropical winds driven by the rain's own heating (Matsuno–Gill, with and
without mountains). Given observed rain it beat today's pattern, but fed Geoforge's rain in a
closed loop it left the rain error where it was, and a joint fit turned the heating off. A refit
of the rain's constants on the new winds gained nothing and narrowed generated deserts.

### Follow-up: rain as a closed water budget (22 December 2026)

Rain is a crate of its own (`geoforge-rain`, proposal 0010 stage 2). The air's water is stepped
through a full year in flux form, so none is lost on the way and no total is imposed; the old
transport lost 6–15% of it and a rescaling hid that. Storms mix vapour along and across
latitudes with no stability cap, broad uplands lift the moist layer with them (a 3.7 km scale
height over ground, 2.2 km in still air), and rain falling through dry air evaporates.

Land rain against GPCP, 1024 × 512: RMSE of log10 rain, pattern correlation in brackets
(`scripts/real-earth/rain_score.py`):

| | all | 0–12° | 12–35° | 35–65° | warm half | cold half |
|---|---|---|---|---|---|---|
| each latitude's observed mean | 0.43 (0.53) | 0.22 (0.39) | 0.59 (0.37) | 0.27 (0.28) | 0.42 (0.70) | 0.41 (0.68) |
| own winds, before | 0.43 (0.65) | 0.32 (0.16) | 0.58 (0.58) | 0.26 (0.58) | 0.50 (0.68) | 0.59 (0.67) |
| own winds, now | 0.31 (0.77) | 0.30 (0.25) | 0.38 (0.76) | 0.22 (0.60) | 0.36 (0.80) | 0.38 (0.75) |
| observed winds, before | 0.44 (0.74) | 0.34 (0.33) | 0.50 (0.76) | 0.41 (0.51) | 0.48 (0.80) | 0.74 (0.65) |
| observed winds, now | 0.25 (0.86) | 0.21 (0.64) | 0.27 (0.89) | 0.25 (0.54) | 0.31 (0.86) | 0.29 (0.86) |

**Overfitting.** The constants were first fitted on alternate 60° sectors of longitude and
scored on the others. On the sectors it had not seen, the loss fell from 0.655 to 0.557 on own
winds and from 0.682 to 0.421 on observed winds. The constants kept are a second fit on all
sectors, so the table above is not a held-out score; and the form of the model was chosen with the
whole globe in view.

Köppen agreement 0.704 → 0.732, annual temperature RMSE 3.45 → 3.33 °C.
`known_cases::earth_climate`: 199 → 201 of 253; twelve recorded gaps closed (the Eastern US,
the Kazakh steppe, California, Riyadh, Mumbai, Lhasa, Los Angeles, Astana, Summit, the Nile,
Beijing's and Cape Town's means) and ten cases lost, recorded as gaps.

Six generated worlds: BW 13.6 → 11.0%, BS 14.5 → 14.3% (Earth 16.2, 11.0), land draining inland
8.8 → 11.1%; deserts lie on the western sides of the subtropics and grade into wet east coasts.

Still open: East Africa too wet (Nairobi 2450 mm, observed 870), and near the equator own winds
place rain much worse than observed ones (0.25 against 0.64), so the tropical winds are now the
limit there; the central United States gets half its rain on either; the north-eastern Sahara
gets some 200 mm; deserts on generated worlds are too small.

### Follow-up: monsoons, round 2 (21 December 2026)

Between the equator and the ITCZ a monsoon's westerlies die away over the land they cross
from the sea to the west (600 km e-folding), so West Africa's monsoon blows from the Gulf
of Guinea, not off the Atlantic; the summer monsoon's poleward winds upwell cold water along
low-latitude western shores (Somalia, Oman).

| Earth, model winds (1024) | round 1 | round 2 | observed |
|---|---|---|---|
| Köppen cell agreement (A/B) | 0.659 | 0.663 | |
| station log-rain RMSE (A/B) | 1.19 | 1.01 | |
| land log10-rain RMSE | 0.452 | 0.426 | |
| West Africa / Sudan–Chad log10-rain RMSE | 0.95 / 0.88 | 0.77 / 0.86 | |
| Timbuktu / Niamey / Kano, mm | 3 / 20 / 310 | 37 / 436 / 693 | 219 / 539 / 820 |
| Khartoum, mm | 695 | 586 | 170 |
| SST departure correlation (sea, 60°S–60°N) | 0.512 | 0.516 | |
| BW share of land, A/B classes, % | 15.0 | 13.9 | 17.4 |

`known_cases::earth_climate`: 197 → 199 of 253 (Timbuktu's rain and the Sahel's savanna).
The southern Sahara and Sudan stay too wet and East Africa too wet even on observed winds;
six generated worlds: BW 14.2 → 13.6%, BS 14.4 → 14.5%.

### Follow-up: monsoons, round 1 (21 December 2026)

The summer ITCZ now follows the strongest summer heating of the land near each column, the
rain belt follows deep (high-ground) heating, a pulled rain belt strengthens its
cross-equatorial cell over open water, and air comes down west of each monsoon (Rodwell &
Hoskins). Over land, poleward flow counts as rising air, and dry columns rain a little.

| Earth, model winds (1024) | before | round 1 | observed |
|---|---|---|---|
| Köppen cell agreement (A/B) | 0.635 | 0.659 | |
| temperature / range RMSE, °C | 3.89 / 6.60 | 3.83 / 6.35 | |
| land log10-rain RMSE | 0.557 | 0.452 | |
| July wind, northern Indian Ocean, m/s | (5.6, 0.8) | (12.7, 3.8) | (12.6, 2.9) |
| BW / BS share of land, % | 18.2 / 12.2 | 16.5 / 11.7 | 16.2 / 11.0 |
| Mumbai / Delhi / Dhaka, mm | 211 / 0 / 0 | 2031 / 377 / 1015 | 1217 / 707 / 2411 (GPCP) |
| Wuhan / Beijing, mm | 255 / 313 | 590 / 452 | 1247 / 509 |
| Timbuktu / Niamey, mm | 361 / 307 | 3 / 20 | 219 / 539 |
| Tamanrasset / Khartoum, mm | 476 / 675 | 201 / 695 | 60 / 170 |

`known_cases::earth_climate`: 193 → 197 of 253 (Alice Springs, Beijing, Tehran rain,
Timbuktu and Buenos Aires temperature, stations in their Köppen group now pass); Nairobi
(2000 mm, observed 870) and the Mediterranean woodland share (just over 0.04) become gaps.
Six generated worlds: BW 16.9 → 14.2%, BS 13.8 → 14.4%.

### Follow-up: stationary circulation, Walker cell, and moisture flux convergence (20 December 2026)

Upgraded `geoforge-atmosphere` (`stationary.rs`, Lindzen–Hou Hadley asymmetry, weak Ferrel/polar
drifts, `flow::from_streamfunction` non-divergent rotational waves, damped Ekman inflow, Gill
(1980) equatorial Walker cell, smooth quadratic land drag) and `geoforge-climate`
(`Circulation::VERSION` 14, `Climate::VERSION` 16, two-pass Bjerknes SST feedback, unit-depth
smoothed moisture flux convergence tapered above 500–2000 m, `rainout = 0.054`, Sverdrup eddy
subsidence from flat-ground winds).

- **Earth A/B (`ab-drift` → `ab-clim`, 1024×512):**
  - Winds vs ERA 850 hPa (60°S–60°N): Jan sea dir 83.8 → 88.4%, low land 80.2 → 81.0%,
    `u_r` 0.788 → 0.850, `v_r` 0.405 → 0.567, speed L/S 0.97 → 0.82 (obs 0.70), 3° div RMS
    2.09× → 0.86×; Jul sea dir 83.8 → 89.6%, low land 76.7 → 83.4%, `u_r` 0.733 → 0.877,
    `v_r` 0.511 → 0.559, speed L/S 0.99 → 0.64 (obs 0.61), 3° div RMS 1.83× → 0.71×.
  - Rain vs GPCP (obs global/land/sea/eq 977/799/1051/1655 mm):
    - `chain`: mean 1034/918/1082/1833 → 1034/803/1130/2221 mm (land bias +119.3 → +3.7 mm,
      RMSE 836.6 → 663.7 mm); linear `r` global 0.525 → 0.562, land 0.607 → 0.644, sea
      0.474 → 0.511, equatorial ocean −0.011 → +0.257; log `r` land 0.703 → 0.622.
    - `air`: mean 1034/841/1114/2099 → 1034/681/1181/2049 mm (land bias +41.9 → −118.0 mm,
      RMSE 852.3 → 596.3 mm); linear `r` global 0.531 → 0.632, land 0.593 → 0.700, sea
      0.484 → 0.596, equatorial ocean +0.171 → +0.473; log `r` land 0.709 → 0.744.
  - Temperature / SST / Köppen: `chain` T land RMSE 3.84 → 3.75 °C (`r` 0.979 → 0.979), SST
    RMSE 1.66 → 1.59 °C (bias +0.013 → +0.005 °C); `air` seasonal range land RMSE
    10.00 → 9.92 °C (`r` 0.809 → 0.816); Köppen full/group `chain` 0.424/0.687 → 0.409/0.656,
    `air` 0.428/0.667 → 0.417/0.635.
- **`known_cases::earth_climate` (1° ETOPO1):** **193 of 253** pass (**67 → 60** known gaps;
  **19** previously known gaps closed — Canary SST, Riyadh/In Salah/Phoenix T, Moscow range,
  London/Phoenix/Dodge City/Ulaanbaatar/Nairobi/Utqiagvik/land mean rain, savanna share,
  Cerrado/Great Plains/Greece, South Atlantic cyclones, Jan Siberian high, Jul Antarctic trough —
  and **12** remaining model-wind gaps documented). `earth_tectonics`, `earth_crust`, and
  `planets` unchanged (all pass).
- **12-seed `METHOD=drift` scorecard (`drift_final` → `drift_clim`, 512×256):**

| Measure | Earth | `drift_final` | `drift_clim` | Change | Earth pct (`drift_clim`) |
|---|---|---|---|---|---|
| Rivers to the sea over 10 000 m³/s | 19.0 | 26.4 | 17.7 | −8.8 ± 1.2 + | 58 |
| Land rain 60°S–75°N, mm | 863 | 1199 | 1016 | −183 ± 14 + | 0 |
| Land rain 35–55°, mm | 651 | 1050 | 855 | −195 ± 15 + | 0 |
| Rain >1000 km inland / coast (20–55°) | 0.48 | 0.38 | 0.58 | +0.20 ± 0.05 + | 17 |
| Desert (BW), % of land | 16.4 | 14.2 | 16.7 | +2.5 ± 0.8 + | 50 |
| Steppe (BS), % of land | 10.9 | 10.6 | 13.5 | +2.9 ± 0.4 − | 0 |
| Land draining inland, % | 23.8 | 7.0 | 8.7 | +1.8 ± 0.9 + | 100 |

  Earth still falls outside the 10th–90th percentile on **7 of 28** measures: large rivers moved
  into range (58th pct), while steppe (BS, 13.5% vs 10.9%) became an outlier.

## Scorecard (18 December 2026)

`scripts/earthlike/scorecard.sh BIN LABEL` measures 32 Earth-archetype worlds at 512 and
Earth the same way (`earth_scorecard.json`: ETOPO1 with the observed climate through the
model's hydrology; active settings from the model on Earth's plates) and gives Earth's
percentile among the worlds. Earth is one draw, not the target mean: a measure where it
falls outside the worlds' 10th–90th percentile is a bias. Climate 15 (storms fade inland):

| Measure | Earth | Worlds (mean ± se) | 10th–90th | Earth's percentile |
|---|---|---|---|---|
| Land 60°S–60°N under 200 m, % | 28.3 | 25.9 ± 1.7 | 14.8–40.2 | 62 |
| Land at 1–2 km, % | 15.0 | 12.6 ± 0.7 | 9.4–15.7 | 84 |
| Land above 1 km, % | 21.2 | 17.8 ± 0.9 | 12.7–25.0 | 84 |
| Rugged land (1500 m within ~400 km), % | 27.3 | 20.5 ± 0.7 | 16.0–26.3 | 94 |
| Plateaus (over 1500 m, 0.25 Mkm²) | 7 | 6.0 ± 0.4 | 3–9 | 64 |
| Islands (25 000 km² to 2.5 Mkm²) | 26 | 15.0 ± 0.8 | 9–20 | 98 |
| Land in active settings, % | 32.3 | 21.2 ± 0.9 | 15.7–27.6 | 97 |
| Land draining inland, % | 23.8 | 10.3 ± 1.0 | 4.3–16.5 | 94 |
| Largest drainage basin, Mkm² | 5.8 | 11.5 ± 0.8 | 6.2–15.9 | 6 |
| Rivers to the sea over 10 000 m³/s | 19 | 26.2 ± 0.8 | 20–31 | 8 |
| Land rain 60°S–75°N, mm | 863 | 1101 ± 17 | 981–1237 | 0 |
| Land rain 35–55°, mm | 651 | 1020 ± 13 | 940–1117 | 0 |
| Rain >1000 km inland against the coast's (20–55°) | 0.48 | 0.51 ± 0.04 | 0.23–0.84 | 50 |
| Desert (BW), % of land | 16.4 | 15.0 ± 0.7 | 10.8–19.6 | 69 |
| Desert draining inland, % | 76 | 40 ± 3 | 21–58 | 100 |

Earth's heights fall inside the worlds' spread in every band (percentiles 31–84); the
worlds' L1 from Earth, 24 ± 1.7, is mostly their variety. Earth falls outside on 13 of 28
measures, in three groups: the climate (every world's land is wetter than Earth's, though
it dries inland as Earth's does), the tectonic settings (active settings, rugged land,
islands) and the drainage that follows from both. A look (`scorecard.py sheet`): generated
mountain belts run in short strokes inside continents where Earth's run for thousands of
kilometres along its margins and across Eurasia; island arcs and archipelagos are few;
plates show as round outlines in the oceans.

## Earth-like worlds (November 2026)

Six worlds at 2048×1024 (about 18 km cells at the equator), generated with
`geoforge new … && geoforge generate … && geoforge stats …`:

| World | Body |
|---|---|
| `earth42` | `--archetype earth`, seed 42 |
| `s2837` | Tevo IV: 5799 km, 0.89× Earth's starlight, 0.72 bar, day 30.5 h, obliquity 20.6° |
| `s42` | Kibedo IV: 5592 km, 0.88×, 0.84 bar, day 28.7 h, obliquity 18.4° |
| `s7` | Lisano IV: 6308 km, 0.93×, 0.74 bar, day 22.8 h, obliquity 23.3° |
| `s1234` | Vivi IV: 6278 km, 1.02×, 1.19 bar, day 36.8 h, obliquity 28.9° |
| `s99` | Shulor III: 6344 km, 0.91×, 1.46 bar, day 20.5 h, obliquity 29.1° |

A world takes about 37 s with the `iter` build (tectonics 7 s, geology 7 s, elevation with
erosion 17 s, circulation 1 s, climate 5 s, hydrology 2 s, biomes <0.1 s).

| Quantity | earth42 | s2837 | s42 | s7 | s1234 | s99 | Earth |
|---|---|---|---|---|---|---|---|
| Largest plate, of surface | 0.25 | 0.22 | 0.18 | 0.24 | 0.25 | 0.24 | 0.20 |
| Seven largest plates | 0.81 | 0.81 | 0.82 | 0.85 | 0.83 | 0.81 | 0.81 |
| Land fraction | 0.31 | 0.23 | 0.28 | 0.29 | 0.30 | 0.31 | 0.29 |
| Mean land elevation, m | 804 | 1482 | 754 | 1137 | 795 | 954 | 840 |
| Land above 1000 m | 0.29 | 0.76 | 0.15 | 0.65 | 0.15 | 0.23 | 0.27 |
| Highest point, m | 8171 | 10682 | 9549 | 9629 | 10472 | 10501 | 8849 |
| Mean ocean depth, m | 3773 | 3465 | 3811 | 3357 | 3684 | 4010 | 3680 |
| Surface rock: Cenozoic / Precambrian | 0.24 / 0.38 | 0.28 / 0.34 | 0.23 / 0.38 | 0.25 / 0.36 | 0.27 / 0.39 | 0.29 / 0.38 | 0.28 / 0.32 |
| Global mean temperature, °C | 14.8 | 9.2 | 10.0 | 10.9 | 16.8 | 13.5 | 14.5 |
| Equator (5°S–5°N), °C | 26.0 | 21.8 | 22.0 | 22.2 | 25.3 | 21.9 | 26.5 |
| 40–50°N, °C | 10.2 | 6.7 | 5.8 | 7.5 | 12.4 | 10.5 | 10 |
| 55–65°N, °C | −1.8 | −8.0 | −10.3 | −9.0 | 6.0 | 3.6 | 0.5 |
| Annual range, land 40–60°, °C | 30.3 | 34.9 | 23.8 | 32.2 | 34.7 | 18.8 | ~28 |
| Annual range, ocean 40–60°, °C | 5.8 | 5.6 | 5.0 | 6.9 | 6.6 | 3.5 | ~7 |
| Global precipitation, mm/yr | 1024 | 927 | 897 | 929 | 1089 | 980 | 1000 |
| Land precipitation, mm/yr | 851 | 743 | 628 | 896 | 1066 | 631 | 780 |
| Land drier than 250 mm/yr | 0.39 | 0.49 | 0.50 | 0.36 | 0.33 | 0.45 | ~0.2 |
| Precipitation 5°S–10°N, mm/yr | 2264 | 2321 | 2607 | 1749 | 2241 | 975 | ~2000 |
| Precipitation 40–55°N, mm/yr | 1023 | 943 | 722 | 1181 | 670 | 1644 | ~1000 |
| River discharge to the sea, km³/yr | 54 473 | 40 074 | 30 901 | 62 961 | 63 756 | 41 064 | 37 000 |
| Rivers over 10 000 m³/s | 24 | 20 | 17 | 31 | 24 | 26 | 8 |
| Lakes over 10 000 km² | 5 | 4 | 5 | 3 | 6 | 16 | 16 |
| Endorheic land | 0.08 | 0.01 | 0.06 | 0.03 | 0.01 | 0.14 | 0.18 |
| Mediterranean biome, of land | 0.046 | 0.022 | 0.041 | 0.039 | 0.028 | 0.055 | 0.02 |
| Hot desert, of land | 0.20 | 0.05 | 0.17 | 0.16 | 0.20 | 0.34 | 0.14 |
| Temperate grassland, of land | 0.14 | 0.15 | 0.11 | 0.12 | 0.11 | 0.13 | 0.08 |

Figures are for the code as of the real-Earth check below (climate v3, circulation v3,
biomes v3), and for systems as they were drawn before galaxy-sectors (November 2026): the
galaxy recipe now draws a system from every component by mass, so these seeds now make
other systems.

The generated worlds are not Earth: most get 0.88–0.93× Earth's starlight and differ in
size, air pressure, day length and tilt. The carbonate–silicate thermostat (set in the solar
system step) puts CO₂ where the world weathers as fast as Earth with Earth's outgassing
(Walker, Hays & Kasting 1981: rate ∝ pCO₂^0.3·e^(ΔT/13.7 K)), so dim worlds build up CO₂
and run a few degrees cooler, bright ones draw it down and run warmer. At Earth's spin:
0.8× Earth's light, 7300 ppm and a 5 °C mean; 0.88×, 2800 ppm and 8 °C; 1.1×, 50 ppm and
24 °C. It balances weathering, which runs on warm unfrozen ground, not the mean
temperature, using the same latitude-band energy balance as the climate (heat transport ∝
day^(2/3), Kaspi & Showman 2015): a 6-hour day keeps about Earth's CO₂ (350 ppm) but runs
8 °C colder with poles at −39 °C; a tidally locked Earth, weathering only by day (Edson et
al. 2012), builds up ~2700 ppm with 32 °C under the star. Where weathering jumps at the
ice-albedo tipping point the thermostat settles on the warm side. (Until this check it
cancelled a fixed 75% of the weathering difference from Earth, which fails across the
tipping point: seed 42's world, at 0.88× Earth's light, sat on it and froze over, a −41 °C
snowball; it now runs at 7 °C. The balance it solves also used 10° bands, which hold partly
frozen states that the climate's finer bands do not; it now uses 5°.) Thick air damps the seasons (s99,
1.46 bar: 20 °C land range at 40–60°); thin air widens them.

Drainage networks: on the Earth-like world at 1024×512, the exponent of the drainage-area
distribution (P(A ≥ a) ∝ a^−β) went from 0.66 without erosion to 0.54 with it; Earth's
networks give about 0.43–0.45.

### Terrain and drainage (November 2026)

Seven worlds at 1024×512 — the Earth archetype (seed 42) and the default bodies of seeds
2837, 42, 7, 1234, 99 and 12345 (other systems than the table above's) — before and after
basins and swells, a peak limit and dying desert rivers. Means of the seven; basin shares are
of each world's land, the largest scaled to Earth's 149 Mkm² of land:

| Quantity | Before | After | Earth |
|---|---|---|---|
| Mean land elevation, m | 947 | 881 | 840 (ice included) |
| Land above 1000 m | 0.249 | 0.221 | 0.27 (ice included) |
| Highest point, m | 9868 (7330–11 767) | 8904 (6095–10 801) | 8849 |
| Five largest basins, of land | 0.276 | 0.193 | 0.14 |
| Largest basin, Earth-scaled, Mkm² | 14.8 | 8.4 | 6.9 (the Amazon) |
| Land draining to no sea | 0.073 | 0.165 | 0.18 |
| Lakes over 10 000 km² | 12.3 | 16.6 | 16 |
| Rivers over 10 000 m³/s to the sea | 28.4 | 29.7 | 16 |

- **Basins and swells.** Old stable crust (cratons, platforms, old orogens) carries broad
  sags and rises ±~400 m, ~1200 km across (Africa's mosaic of the Congo, Chad, Taoudeni and
  Kalahari basins between its swells), at 40% within 1000 km of an active margin, where a
  sinking slab drags the interior down, and in full beyond 3500 km; forelands and rifts keep
  their own shapes. The dynamic-topography lift far from margins is 1200 m, not 1800. Before,
  flat interiors drained to one river: the largest basin was 2–6× the Amazon's share. (Swells
  everywhere split the basins further, to 0.15 of land in the five largest, but put one over
  Mesopotamia and the Amazon on Earth's real plates.) On Earth's plates the Amazon basin now
  stands at 289 m (ETOPO1 74; the check allows 300) and Mesopotamia at 189. Run on
  Earth's own one-degree map, the same hydrology gives the Amazon 6.2 Mkm², the Congo 3.8,
  the Nile 3.6: the basin sizes come from the terrain, not the drainage code.
- **Peaks held.** Ranges that rise while they erode stood 10–11.8 km high at Earth's
  gravity; heights above three-quarters of 9 km (scaled by 1/g) now bend toward it. The two
  worlds still over 10 km have 0.85× Earth's gravity.
- **Dying desert rivers.** A basin of 20 000 km² or more whose land yields under 10 mm/yr
  has no river to the sea (Lake Eyre's basin yields ~3 mm/yr; the Orange, at ~11, still
  reaches it), so deserts drain to no sea as the Sahara's and Arabia's do. Before, two-thirds
  or more of land drier than 250 mm drained to the sea by its slope. (Cutting each dry flow
  line where its catchment reached 20 000 km² closed more land, 13%, but striped flat deserts
  into parallel basins; whole basins are closed instead.)
- **Branching.** Measured the same way over 3×10⁴–3×10⁶ km² of catchment, Earth's real
  one-degree map gives β = 0.85 and the worlds 0.73–0.82 (one with small continents 1.36):
  the 0.54-against-0.44 gap below compared a whole-land measure with the exponent inside a
  single network, and does not stand.
- **Still off.** Rivers over 10 000 m³/s are twice Earth's: the generated worlds run wet
  (the Earth archetype's land gets 990 mm against 780, and its rivers carry ~60 000 km³ to the
  sea against 37 000; most of the seven are warmer than Earth). The five largest basins are
  still 1.4× Earth's share. Some worlds keep 42% of land above 1000 m (seed 1234, at 0.85 g),
  others 8%.

## Other worlds

Presets (`--archetype`, real sizes, orbits and air) at 2048×1024, seed 42. Elevation is
relative to the mean radius.

| Quantity | Mars | Venus | Moon | Mercury |
|---|---|---|---|---|
| Generators | lid ×3, circulation, climate | lid ×3, circulation, climate | lid ×3 | lid ×3 |
| Lowest / highest, km | −9.4 / +20.1 | −3.6 / +12.0 | −10.2 / +5.4 | −7.6 / +5.5 |
| Real, km | −8.2 / +21.2 | about −3 / +11 | 19.9 km range | −5.4 / +4.5 |
| Surface within 1 km of the mean | 0.13 | 0.80 (real: over 0.80) | 0.27 | 0.17 |
| Lowland (thin crust) share | 0.35 | 0.80 | 0.18 (maria ≈ 0.17) | 0.27 |
| Global mean temperature, °C | −65 (real ≈ −63) | 466 (real 464) | — | — |
| Equator / north pole, °C | −48 / −115 | 467 / 459 | — | — |
| Seasonal range, 40–60°, °C | 71 | 2 | — | — |

The climate model's greenhouse is fitted to Earth, Mars, Venus and Titan presets
(`cargo run -p geoforge-core --example radiation_check`, and
`-p geoforge-climate --example zonal_check` for zonal profiles).

Generated systems also give Venus-like inner worlds (runaway greenhouse, 35–360 bar CO₂),
cold super-Earths with thin CO₂, ice-shell ocean moons around giants, frozen cratered moons
and belt members; `geoforge show` lists each body with its regime, air and water.

## Real Earth

`scripts/real-earth/run.sh` puts Earth's actual topography (ETOPO1, as authored elevation)
under an `--archetype earth` world. It generates circulation, climate, hydrology and biomes,
then compares each layer with the observed Earth: ERA-Interim winds, ERSST v5 sea
temperatures, the Köppen–Geiger map and 31 station normals (see the script's README). With
the same land and sea as Earth, any difference comes from the model, not from the map.

The first run answered the grassland question. On Earth's own map the model gave 2% hot
desert and 20% temperate grassland. The cause was the climate, not where the land lay: the
Sahara, Arabia, Australia and the US Southwest came out wet, and the Indian monsoon was
missing. The changes since:

- **The ITCZ moves with the continents.** It follows the sun over the oceans but moves into
  the summer hemisphere over large heated land. The trades that cross the equator turn into
  monsoon westerlies. Rain falls on the equatorward side of that trough.
- **Monsoons flow into subtropical heat lows**, turned by the Coriolis force and stopped by
  high ranges (the Andes keep the Amazon from pulling the Pacific ashore at Peru).
- **Sinking air dries:**
  - a broad Hadley sinking belt, strongest in the winter hemisphere;
  - Sverdrup balance on the flanks of the subtropical highs: air turned equatorward sinks,
    and that sinking reaches inland with the wind;
  - northerlies on the poleward side of a heat low;
  - stable air off cold water.
- **Rain needs more humid air where it sinks** (30% to 70% of saturation).
- **Summer land under sinking air is hotter** (up to 8 °C in the moisture model).
- **Other moisture and heat fixes:**
  - air over colder ground condenses gradually instead of all at once (this had dumped the
    Pacific on Southern California);
  - storm-track eddies carry vapour deeper inland;
  - land recycling scales with the season's warmth, but land gives back little more than open
    water would evaporate into the same air (wet regions had fed on their own rain);
  - lifting over terrain wrings out the vapour within a scale height or two (~1.5 km), so a
    4 km plateau rim rains about twice what a 1 km rise does, not four times;
  - broad plateaus warm the air above them (about 2 °C per km);
  - maritime air reaches about 2500 km inland instead of 1200;
  - deserts get +5 °C mean and +7 °C range instead of +3.5 and +5.
- **Ocean:** the western boundary current crosses its basin where the gyres meet and runs up
  the far shore (a North Atlantic Drift), but only in a basin of a gyre's width and only up a
  coast that runs north–south. The SST anomaly remembers for months, and upwelling is
  stronger. Only flow that differs from its latitude's mean makes an anomaly, the gradient it
  crosses stops at the freezing point of seawater, and the zonal mean taken off is smoothed
  over 10° of latitude (each had drawn warm and cold bands round the globe).
- **Biomes:** ground that never thaws is ice sheet, not alpine, even on a high plateau.

| Real Earth, 2048×1024 | Before | After | Observed |
|---|---|---|---|
| Köppen major group, cell agreement | 0.49 | 0.58 | — |
| Desert (BW), of land | 0.09 | 0.21 | 0.18 |
| Hot desert (BWh), of land | 0.02 | 0.16 | 0.14 |
| Steppe (BS), of land | 0.18 | 0.12 | 0.12 |
| Temperate (C) / continental (D), of land | 0.25 / 0.13 | 0.17 / 0.14 | 0.15 / 0.22 |
| Hot desert biome / temperate grassland | 0.02 / 0.20 | 0.16 / 0.09 | 0.14 / 0.08 |
| Ice sheet / alpine biome | 0.04 / 0.07 | 0.10 / 0.01 | 0.10 / — |
| Station RMSE: mean temperature, °C | 5.4 | 4.3 | — |
| Station RMSE: log precipitation | 1.89 | 1.45 | — |
| Wind direction vs ERA-Interim, Jan / Jul | 0.75 / 0.70 | 0.77 / 0.65 | — |
| July wind, northern Indian Ocean (u, v), m/s | (−3.8, 3.3) | (4.2, 4.4) | (12.6, 2.9) |
| SST departure from zonal mean, correlation | 0.27 | 0.38 | — |
| NE Atlantic SST departure, °C | +0.1 | +1.2 | +4.4 |
| Zonal temperature 25–35°N, °C | 17.1 | 18.4 | 20 |

### Rain (November 2026)

The moisture model's own state was checked against NCEP's June column water as well as
GPCP's rain, and its misses traced one at a time (`climate::moisture`):

- **Land evaporates its soil water.** Land gave back only the rain that fell on it the
  step before, so a dry summer interior stayed dry whatever its winter snow or the year's
  rain: West Siberia's July air held 6 mm of water (NCEP 20). Now each place evaporates what
  the Budyko curve (Fu, ω 2.6) gives for its year's rain and evaporative demand, spread
  over the seasons by that demand; the seasons are run again on the rain they made (from a
  wet start, then twice more from their vapour).
- **The sea evaporates by the bulk formula**, E = C_E |U| (q_sat − q) with C_E 1.3 × 10⁻³
  on the column (vapour scale height 2.2 km, gusts 4 m/s), not by relaxing to 85% of
  saturation within hours: narrow seas no longer load every passing air mass (the Red Sea
  and the Gulf had fed Arabia's rain).
- **Storm-track eddies mix vapour at 8 × 10⁵ m²/s** (moist energy-balance models take
  10⁶), ten times what they did, set in m²/s so the grid does not change it.
- **The column's capacity follows 60% of the ground's seasonal swing**: winter inversions
  keep the air above frozen ground warmer than the ground, and a hot surface heats only the
  lowest kilometre. Warm air over cold winter land had condensed as soon as it arrived.
- **Windward slopes rain at most twice their surroundings' rate**, not four times.
- **Sinking air over land exports its vapour** (7 × 10⁻⁷ s⁻¹ per unit of ln(1/ascent),
  ~0.6 × 10⁻⁶ under a desert's sinking): the divergent outflow beneath subsidence. Without
  it the Sahara recycled its own rain (Budyko returns all of a desert's) and doubled it.

| Earth A/B, 1024×512, on model / observed air | Before | After |
|---|---|---|
| Rain RMSE, mm | 947 / 902 | 857 / 848 |
| Rain pattern correlation (log) | 0.59 / 0.62 | 0.68 / 0.71 |
| Land rain, RMSE of log₁₀ | 0.58 / 0.62 | 0.45 / 0.43 |
| Land rain, correlation of log₁₀ | 0.47 / 0.51 | 0.62 / 0.65 |
| Köppen, land agreeing (by group) | 35% (61%) / 38% (63%) | 41% (68%) / 42% (69%) |
| Köppen C, of land (observed 13%) | 20% / 20% | 20% / 17% |
| Köppen D, of land (observed 25%) | 17% / 17% | 22% / 22% |
| Station RMSE, log rain | 1.44 / 2.07 | 0.96 / 1.40 |
| Boreal forest, of land (0.19 on the observed climate) | 0.10 / 0.07 | 0.14 / 0.12 |
| Cold desert, of land (0.02 on the observed climate) | 0.05 / 0.09 | 0.01 / 0.02 |
| Moscow, Yakutsk, Riyadh rain on model air, mm (GPCP 870, 355, 124) | 440, 34, 732 | 780, 207, 425 |
| Column water against NCEP's June, land / sea | — | 0.85 / 0.95 of it, correlation 0.70 / 0.87 |

The Earth climate suite (one degree, model winds) went from 186 to 190 of 253: Cairo, In
Salah, Yakutsk and Greenland's top now get their rain, Arabia and the eastern US their
biomes. New gaps: the Great Plains (Dodge City 1690 mm, observed 560), land rain overall
(1020 mm, observed 780), Phoenix's warmth with its rain, the Cerrado (its rain now right,
but its highlands swing 14 °C and leave the tropical classes), and South Atlantic storms.
On five generated Earth-like worlds land drier than 250 mm fell from 0.34 to 0.24 of land
(Earth 0.20), hot desert from 0.16 to 0.14 (0.14) and boreal forest rose from 0.08 to 0.11
(0.11); land rain rose from 975 to 1090 mm (780), rivers over 10 000 m³/s from 21 to 28
(16), and closed basins fell from 13% to 8% of land (18%).

What did not work, and what it showed:
- **Moisture flux convergence** (the column stretched or squeezed by the wind's
  divergence): on observed winds it lifts the land's rain correlation from 0.65 to 0.74 and
  the sea's from 0.63 to 0.75, the largest gain seen. On the model's winds it drowns Arabia
  and the Sahara (3000 and 1300 mm): their divergence is 2.5–3× ERA's at 850 hPa and
  correlates 0.3–0.5 with it, and their monsoon inflow converges into the desert heat lows.
  The circulation's divergence has to be right before the climate can use it.
- Losing vapour climbing onto high ground (a moist layer 1.5–2.5 km deep) dried the
  Congo and Tibet to nothing: the vapour never comes back downwind.
- A higher humidity threshold for rain, slower rain-out or weaker storm-track rain-out
  each brought the column water closer to NCEP's but moved rain from the sea to the land.

Still missing: the East African highlands (Nairobi 5200 mm, observed 840) and the Arabian
Sea rain under the model's ascent, which rises there where NCEP's air sinks (no Walker
circulation); the land gets too much of the rain (land 1070 mm, sea 1150, observed 860 and
1100), as the subtropical sea's column is 20–30% too moist to evaporate Earth's ocean
water; the western interiors on the model's winds (the Rockies 1170 mm, observed 410); the
summer monsoon over India on the model's winds (520 mm, observed 1140).

Stations now in the right Köppen group include:
- deserts: Cairo, In Salah and Alice Springs;
- the Mediterranean coasts: Los Angeles and Perth;
- Mumbai, Manaus and Singapore (tropical).

Known misses on Earth's map:

1. **Peru's coast is wet** (1600 mm vs 15). The cold current is a third as cold as observed,
   and the southern summer's rain belt still reaches it.
2. **The East African highlands are drenched** (Nairobi 5200 mm vs 870). There is no Walker
   circulation, and nothing makes the Somali coast's flow diverge: the model's air rises
   over Kenya and Somalia where NCEP's sinks 25 mb/day.
3. **The Indian monsoon is a third as strong as observed.** Mumbai gets 1040 mm vs 2200.
4. **Continental interiors** were dry (Chicago 430 mm vs 950, Yakutsk 51 vs 240) until land
   evaporated its soil water (*Rain*); now the Great Plains and the western interior are
   wet on the model's winds (Dodge City 1230 mm vs 560, the Rockies 1170 vs 410).
5. **The North Atlantic Drift brings a quarter of the observed warmth.** London is 7.7 °C
   vs 11.3, Reykjavik −1.4 vs 4.7.
6. **The Antarctic plateau is 15 °C too warm.** The zonal energy balance does not see the
   ice sheet's albedo, and there is no winter inversion. Yakutsk's winters are too mild for
   the same reason.
7. **Subtropical oceans get too little rain** (20–30°: 630 mm vs ~700 at one degree; was
   360).
8. **Rivers can't be checked on this map.** ETOPO1 at 20 km blocks narrow gorges, so the
   Congo ponds behind its rapids, and the upper Mississippi and middle Yangtze end in closed
   basins. The known cases below burn big rivers into their map and check rivers there.

## Known cases

Three `cargo test` suites give each layer real inputs and check its output against what the
real body does. The inputs are small fixtures in
`packages/rust/libs/pipeline/pipeline/tests/fixtures`. Cases the model is known to miss are
recorded as gaps, each with its reason. Gaps never fail the main tests, and each suite's
`#[ignore]`d `…_known_gaps` test asserts them:

```
cargo test -p geoforge-pipeline --test known_cases -- --nocapture   # the three scorecards
cargo test -p geoforge-pipeline --test known_cases planets::        # one suite
cargo test -p geoforge-pipeline known_gaps -- --ignored       # the open gaps
```

Each run writes its scorecard to `target/known-cases/<suite>.txt`.

| Suite | Inputs | Checked against | Cases | Gaps |
|---|---|---|---|---|
| `known_cases::earth_tectonics` | PB2002 plates and Euler poles over the hotspots, half-degree; crust from ETOPO1; Earth's old blocks (cratons, young terranes and old belts, coarse outlines), hotspots and first past events (proposal 0006); then circulation, climate and erosion on the model's own heights | PB2002 boundary classes; crust ages; provinces at named places; ETOPO1 heights (half-degree), and their shape: coasts, land by height, roughness, overlap of high ground, Tibet's outline, skill over a model of the inputs alone; earthquake rates and corner magnitudes | 83 | 6 |
| `known_cases::earth_climate` | ETOPO1, one degree, as authored elevation | winds and currents; SST departures; 31 station normals; Köppen groups and full classes; closed basins and the Nile; biome shares and 20 places; the biome and Köppen classifiers fed station normals directly; cyclone tracks; sea-level pressure; sea ice, reefs, productivity | 253 | 60 |
| `known_cases::earth_crust` | Earth's inputs as above and CRUST1.0's crust thickness (proposal 0005, stage 1); tectonics, geology and elevation | ETOPO1 heights (half-degree) of continents stood by isostasy: land and sea, skill, overlap of high ground, heights by crust thickness, named regions | 21 | 2 |
| `known_cases::planets` | generated Mars and Moon, median of seeds 1–3 | MOLA, LOLA, InSight and the CO₂ frost point | 15 | 4 |

Biggest open gaps, by layer:

- **Elevation from plates:**
  - The climate on the model's own heights misplaces the rain (the Himalayan front gets
    170 mm, the central Andes 1900 mm), so rain-aware erosion leaves the Himalaya too high
    and wears the wet-in-the-model Andes and Cascades too low.
  - No flat-slab segments: the Andean plateau runs on south of the Altiplano over the
    Pampean ranges (2.7 km, ETOPO1 0.7), and Peru's cordillera is half as wide as it should be.
  - No plume uplift (Ethiopia). Inland ranges rise where a plate edge pushes weak old
    blocks (proposal 0004), enough for the Tian Shan but not the Rockies, whose margin
    pushes too weakly, nor Mongolia, which Tibet's weak terranes shield from India's push
    (its height owes much to the mantle beneath it). The West Siberian plain stands on the
    interior swell (828 m, ETOPO1 84). The Amazon lowland beyond the Andean foreland sits
    at the continental base (~300 m). The Tarim, a craton passing the push on, sits near
    sea level where Earth's stands at 1.2 km among its ranges.
  - Iran stands as a 2.6 km plateau (ETOPO1 1.3): PB2002's Arabia converges at 3.4–3.7
    cm/yr against Eurasia, ~2.2 by GPS, and squeezes Iran's weak terranes as hard as
    India squeezes Tibet's north. Alaska stands as a plateau behind its arc.
  - Tibet squeezed from weak ground (2026-12; Earth's real blocks as input, the plateau where
    a collision's push exceeds the ground's strength by 0.3, cratons passing the push on,
    the push bearing ahead of its front, plateau tops levelled, rims kept standing), before
    → after (ETOPO1): northern edge 35.5 → 36.3°N (37.4); mean above 4 km 5279 → 4916 m
    (4750); area above 4 km 2.43 → 2.06 million km² (2.15); above 4 km west of the Pamir
    0.40 → 0.19 (0.02); Tibet 30–35°N 4843 → 4871 m (4970); Tian Shan 1433 → 1908 (1985);
    Mongolia 285 → 425 (1620); Iran 2174 → 2573 (1280); Pampean ranges 1693 → 2505 (721);
    central Andes 2646 → 3224 (3170); overlap of land above 3 km 0.43 → 0.51; median relief
    of 1–2 km flanks 946 → 780 m (579); skill on land 0.06 → 0.12.
  - Old blocks and inland ranges (proposal 0004), PB2002 plates, model m before → after
    (ETOPO1), with ranges graded by the push and block edges that wander: Tian Shan 1356 →
    1504 (1973); Mongolia 386 → 342 (1620); Rockies 113 → 148 (2335); central Australia
    387 → 394 (527); West Siberian plain 924 → 929 (80); Canadian Shield 155 → 187 (123);
    Siberian craton 511 → 452 (437); Amazon 279 → 251 (72); Brazilian highlands 80 → 144
    (734); East Africa 530 → 533 (1330); land above 1000 m, share of land 60°S–60°N, 0.092
    → 0.101 (0.211); above 500 m 0.278 → 0.300 (0.417). The blocks are random draws, so
    these move with them by tens to hundreds of metres.
  - Measured against ETOPO1 10′ on 0.5° cells (2026-12): the model flooded 18% of real
    land and made land of sea 11% as large (bays on continental crust dropped to the foot of
    the slope, −3 km; every shelf was 200 km wide). With the slope kept to the crust's edge
    and shelves varying along margins: 10% and 14%, land and sea agreeing on 0.94 of the
    surface (a coast a fixed 200 km inside the 2 km isobath reaches 0.949); land at 1–2 km is 6%
    of land (Earth 15%); the ocean floor's median relief between cells is 179 m (498); the
    1st percentile of depth is −5,096 m (−5,921). A model of flat 400 m continents with the
    age–depth curve scores 0.927 on the 60°S–60°N correlation check, ours 0.909: that
    check measures the given land–sea split.
  - Ridge–transform staircases are smoothed into ridges.
- **Rain:**
  - Winter storms still drench the interior Southwest (Phoenix 930 mm, and the Great Basin
    drains to the sea), London and Kazakhstan.
  - The West African monsoon reaches too far north (Timbuktu 810 mm); Nairobi gets 2800 mm.
  - North-east Siberia is too dry (Yakutsk 15 mm).
- **Ocean:** the Brazil Current runs ~3 °C too warm. With the
  cold currents nearer real (2026-11), cases that had leaned on wrong sea temperatures
  became gaps: Buenos Aires had rain from a Brazil Current 8 °C too warm and Riyadh was dry
  beside an Arabian Sea 2 °C too cold.
- **Temperature:** the subtropical interiors are ~5 °C too cold (Phoenix, Riyadh, Timbuktu),
  Europe turns continental too fast, Siberian winters are too mild, Lima's coastal cold
  does not reach the air, and the Antarctic plateau is ~17 °C too warm.
- **Biomes:**
  - At one degree, every lowland cell on a big river turns wetland.
  - The classifier gets four of 31 stations wrong: Tehran (savanna), Nairobi and Reykjavik
    (temperate forest), and Vancouver (just short of rainforest).
- **Mars and the Moon:**
  - Polar winters fall below the CO₂ frost point.
  - Mars's relief overshoots in two of three seeds.
  - The Moon has no far-side highland bulge and no basin the size of South Pole–Aitken.

### Continental collisions

Collisions are built asymmetrically (`geology::provinces::Collision`):
- **Which plate goes under:** the smaller continent. India and Arabia went under Asia
  because they rode in behind ocean floor that was already subducting beneath it. Once their
  buoyant upper crust is scraped off, the rest is dense enough to follow. The exception is a
  plate that already rides over an ocean slab within ~600 km: its crust is hot and weak, so
  the other drives under it (in Taiwan, China's margin goes under the Luzon arc).
- **What forms:** a foreland basin on the lower plate and a steep front range across the
  boundary, built stretch by stretch from the normal convergence where each meets the
  front, and only where continent meets continent (Arabia's Makran, beside its Zagros,
  takes ocean floor down).
- **The plateau** is the push's: behind a collision, weak ground squeezed past its strength
  by 0.3 or more thickens into a plateau, as high as the tallest ranges at that threshold
  and at full height by 0.4. Cratons pass the push on but never rise, so they bound it
  (Tibet between India's front, the Tarim and the Yangtze craton); the push bears ahead of
  its front, so the plateau does not run on past the front's ends into Afghanistan. Its top
  is levelled over a few hundred km; rivers do not cross its interior, which drains into
  its own basins, and its rim keeps rising as they cut it.
- **Speed:** sets the range's height and the plateau's. Collisions slower than 0.5 cm/yr
  build nothing; a plateau needs 2 cm/yr or more of push.
- **Gravity:** heights scale as 1/g (`relief::relief_scale`), the load a crust can bear.

On PB2002's plates and Earth's blocks this gives Tibet 4.87 km (ETOPO1 4.97), its northern
edge at 36.3°N (37.4), the Himalaya 3.0 km (3.2), the Ganges plain 150 m (170),
Mesopotamia 180 m (170), and the Iranian plateau 2.6 km (1.3): PB2002's Arabia converges
half again as fast as GPS has it.

### Ocean–continent margins

Where ocean floor goes under a continent (`geology::andean_margin`), the margin is built as
the Andes, Cascadia and Sumatra are, not as an island arc:
- **Across the margin:** a narrow wedge under a steep slope with a shelf a few tens of km
  wide, so the coast lies ~100 km from the trench and runs straight along it; an onshore
  forearc (the coastal range and central valley); then a volcanic cordillera 150–250 km
  wide, ~1.5 km high on slow margins and ~4 km on fast ones. Behind it the upper plate is
  shortened, so a retroarc foreland basin replaces the extensional backarc.
- **The Andean plateau:** where convergence is fast (4 cm/yr or more) and the slab entering
  the nearest trench is 50–100 Ma old, a plateau three quarters of Tibet's height stands
  behind the arc. Capitanio et al. (2011) tie the Altiplano to the Nazca slab being oldest
  there; slabs much older than ~100 Ma roll back and stretch the upper plate instead
  (Molnar & Atwater 1978).
- **Rifts** do not cut across belts already built at convergent margins.

On PB2002's plates the central Andes (15–25°S, 70–65°W) average 2.5 km (ETOPO1 3.1), and the
median arc–trench gap is 260 km (Earth 150–300).

## What matches

- Plate sizes (largest ~0.2–0.25, seven largest ~0.81–0.85); continents inside plates with
  passive margins.
- Ocean depth by crust age, land fraction and hypsometry for Earth-like water; surface rock
  ages close to Earth's mix.
- Rivers carve dendritic valleys; mountain belts stay high.
- Western boundary currents run warm and eastern margins cold with upwelling; zonal
  temperatures within ~2 °C of Earth from the equator to 50° on the Earth preset; land/ocean
  seasonal ranges; global rainfall and the ITCZ; summer-dry west coasts in the subtropics
  (Mediterranean 2–6% of land).
- On Earth's own map: the deserts of North Africa, Arabia, Australia and Central Asia; the
  Mediterranean climates of California, Chile, the Cape and south-west Australia; the
  tropical rainforest belt; the ice sheets.
- Mars, Venus, the Moon and Mercury: relief ranges, Venus's narrow hypsometry, Mars's
  dichotomy and volcanic rises, mean temperatures of Mars and Venus.

### Köppen view

The Köppen–Geiger view (a derived view, `render <dir> koppen`) classifies the stored
climate by Peel et al. (2007)'s rules. On the one-degree Earth run, land outside
Antarctica splits A 19%, B 36%, C 20%, D 15%, E 11%; Peel et al.'s map gives A 19.0, B
30.2, C 13.4, D 24.6, E 12.8. Hot desert (BWh) is 18% (observed 14.2%), savanna (Aw) 10%
(11.5%). D is short because Siberia and Canada come out dry and partly winter-dry: Dw is 9%
of land, where Earth's Dw is mostly East Asia. The Siberian dryness is a listed climate gap.
The model puts 13 of 31 stations in their full class.

Fed station normals directly, the classifier gets 18 of 31. Of the 13 misses, 9 sit on a
class line with rounded normals (Lhasa's 430 mm against a 440 mm aridity line, Mumbai's
dry season against Am's 12 mm). The other 4 show what the rebuilt months cannot hold. The
climate stores means, ranges and half-year rain shares, so months are sinusoids in phase.
That cannot show two rainy seasons (Nairobi), a short tropical dry season (Kinshasa), or a
January colder than the mean less half the range (Beijing).

### Pressure

Sea-level pressure recovered from the modelled winds on the ETOPO-forced Earth run
(`known_cases::earth_climate`), against ERA5's 1991–2020 seasonal means: within 8 hPa at 10 of 12
centres: in January the Aleutian (997 hPa) and Icelandic (994) lows, the Azores (1018) and
South Pacific (1022) highs and the Australian heat low (997); in July the Azores–Bermuda
(1029) and North Pacific (1028) highs, the Asian heat low (1005), and the South Atlantic and
Australian highs. Gaps: the Siberian high comes out 1020 hPa (observed ~1036), because the
modelled Siberian winter is 5–15 K too warm; the Antarctic trough is 1000 hPa (observed
~987), because the modelled westerlies peak at 40–45°S, not 50–55°S.

### Oceans

On the ETOPO-forced Earth run: Arctic sea ice 15.6 million km² in March (NSIDC 1991–2020
~15) and 8.5 in September (~6); Antarctic 16.0 in September (~18.5) and 1.4 in February
(~3); perennial ice at the North Pole, seasonal in the Bering Sea. Coral reefs on the Great
Barrier Reef, in the Red Sea and round Jamaica, none off Peru, at the Amazon's mouth or in
the Mediterranean. Productivity high on the Peru and Benguela upwellings and the North Sea,
low in the North and South Pacific gyres. Gaps: no winter ice in the Sea of Okhotsk or the
Baltic and ice in the Norwegian Sea, all from the climate (a too-warm Siberian winter, a
Baltic warmed as part of the North Atlantic, a North Atlantic Current that stops short of
Norway); the Maldives' atolls are smaller than a one-degree cell.

### Tides

Spring range at 57 ports, against the *American Cyclopaedia*'s table (1873–76), known case `earth_tides`:

| | Geoforge | Ports |
|---|---|---|
| Within a factor of two | 86% | |
| Correlation | 0.89 | |
| Mean | 2.67 m | 3.22 m |
| Santa Cruz, Patagonia | 11.1 m | 12.2 m |
| Liverpool | 6.1 m | 7.9 m |
| Brest | 5.1 m | 5.8 m |
| Honolulu | 0.5 m | 0.6 m |
| Suez | 0.1 m | 1.8 m |
| Singapore | 0.7 m | 3.0 m |

Suez, Singapore and Heligoland are low: their straits and shallows are narrower than the grid's degree.

### Hazards

On Earth's real plates (`known_cases::earth_tectonics`): 106 magnitude 6+ quakes a year worldwide
(USGS ~140); 0.03 a year per 10,000 km² round Japan (JMA's ~17 a year over 2.6×10⁶ km² is
0.065), 0.02 in central Chile, under 0.002 in central Australia, the Siberian craton and the
Brazilian shield; corner magnitudes 9.5 in Chile, 8.5 in the Himalaya and on the San Andreas
(Fort Tejon 1857: 7.9). On Earth's modelled climate (`known_cases::earth_climate`): cyclones pass
0.7 a year per 10,000 km² in the Philippine Sea, 0.6 in the Gulf of Mexico, 0.5 in the Bay
of Bengal, none off Peru or on the equator. Gap: 0.25 in the South Atlantic, where the
modelled summer sea is too warm and wet and wind shear (which stops real storms there) is
not modelled. Resources are checked by where Earth's great deposits lie (`earth_deposits`), over five
draws of the rocks, as one draw flatters some kinds and wrongs others by up to 0.15: the share of land rated
below them averages 0.60 or more for 16 of 21 kinds (chance is 0.5; peat 0.93, bauxite 0.84, diamonds 0.82, iron
0.76, salt 0.75); sulfur, lead–zinc, toolstone, nickel and lithium do not stand
out. The rates themselves are orders of magnitude.

### People

The medieval step is fitted to the populations of some fifty Old World countries in 1500 (McEvedy
and Jones by way of Clio-Infra), on the observed climate: four constants, by what a land feeds,
which should be at least what it held. Fitted to half the countries, the other half come out about
as well. Against it those countries stood at half full (median), spread by a factor of 2.6. The other
steps' fields follow the Old World's totals in HYDE (1 CE 0.53 of 1300's, 1900 3.7, 2000 13);
tribal and beyond are guesses.

`earth_people` takes every land as full, on the modelled climate: 15 of 22 cases pass.
England feeds 12 a km² (it held 13 in 1086 and 36 in 1290), France 23, the Po plain 30, the Nile delta 41 (about 100
lived there), the Ganges 10, Java 34, the Sahara 0.3, Tibet none; the whole Earth 0.9 billion at the ancient step, 1.7
medieval, 6.6 industrial, 24 modern. Off: the Amazon 7, and six more
where the modelled climate is wrong or a dry land's bad years are not counted.

`earth_cultures` starts Earth's farming peoples from eleven homelands at their dates, with hunters
before them and herders on the steppe, and spreads them to 1500, on the modelled climate at half a degree. Farmers reach 30 of 36 places all over the
world; early and late are told apart with a correlation of 0.71; half the arrivals are within 1390
years, and on the whole they are 400 years late. On the observed climate at a third of a degree it is 31 of 36,
0.80 and 1160 years. (With farmers alone, and South America's beginning in the Andes, it was 31, 0.77 and 1085: they now
begin in the south-west Amazon, where the oldest crops are, reach the pampas far too early, and leave Zambia to herders.) Three numbers were fitted to these arrivals (the pace on good
ground, the pace by boat, the years to learn a country), so they show that the rule can fit, not
that it foretells. Measured spreads (Fort 2026, twenty of them) run at 0.5 to 2.5 km a year inland, 0.1
in the Alps and over 7.5 by sea.

- **How long a land has been settled tells how full it was in 1500**, better than anything else tried:
  3% of what it could feed after 1000 to 2000 years, 16% after 3000 to 4000, 46% after 4000 to 5000,
  46 to 90% beyond. It takes the spread of 68 countries' fullness from a factor of 5.3 to 2.7. Within the
  Old World alone the tie is weak (correlation 0.3): most of it had been farmed long enough.
- **508 million people in 1500** (some 460 lived), where an Earth full of Old World countries held 1.5
  billion. The fullness was fitted to the same year's countries, so this checks the sum, not
  the rule. The Americas come out at 81 million (40 to 60 lived there; 12 before South America's
  farmers began in the lowlands).
- **Who lived how**, at 64 places in 1500 drawn up from general knowledge: 28 of 34 farming places are farmed, 7 of 13
  herding ones herded and 7 of 17 hunting ones hunted (33, 1 and 3 before farmers left poor ground to others). Farmers still hold
  too much: Mongolia and the Kazakh steppe, which the model has too wet; most of Australia and the pampas, good land
  farmers had not come to. They lack Morocco's plains, Persia and the Punjab, too dry in the model or watered by streams it has not.
- **Off**: farmers reach Korea and Japan 2000 to 2500 years early, the Indus 3800 late (its farmers were partly
  its own), Arizona late; the Pacific's islands are smaller than a cell.

`earth_herders` asks which way the grazing of `earth_deposits`' Earth would send 17 herding peoples who kept to a summer and a winter
pasture, each place read over the cells next to it: 14 go the way they did (Bakhtiari, Qashqai, Kazakhs, Yoruk, the Mesta, Provence, Sarakatsani,
Abruzzo, Tusheti, Nigeria's Fulani, Rwala, Kyrgyz, Gaddi, Navajo). The places are set down roughly, from general accounts, and the rule's
numbers were chosen with most of them in view, so this checks that the rule can fit. The way is right; how far is not checked. Off: the
Fulani of the Niger's inland delta and the Nuer, who follow a river's floods, and the Sami, whose summer coast is modelled under snow.
On seeds 42, 7 and 1066 herders leave 6, 32 and 32% of their land for half the year, half of that for 61, 83 and 107 km or more. By area, 85, 85 and
61% of those journeys go uphill for summer by more than 200 m, and another 3, 3 and 27% towards the nearer pole by more than 40 km. The rest go where summer
is cooler or a fifth rainier, which the rule asks of every journey: without it 17, 7 and 6% had no such reason, most of them trips of some 20 to 35 km.
Towards the equator on level ground go 1 to 3%.

`earth_passes` looks for the ways over Earth's mountains at the cells of a made world (2048 wide, some 20 km) and holds them
against 47 real passes: it finds 2182, and 65% of the 47 have one within 50 km, where 53% of high ground nearby has; within
30 km they do 1.75 times as often. At such cells a pass is known to a cell or two, not to its notch, and close neighbours (the
Gotthard, the Furka) are one. Their heights are 300 m off in the middle. Snow closes each within 2.0 months of what was usual
before ploughs, half a month too short on the whole; what could be hauled over is right for 76%. Carts are taken over where the
country about the top has under 1200 m of relief, pack beasts under 2500 m: both limits were fitted to these passes.

`earth_towns` puts towns among those people, on the same half-degree Earth, and holds them against
Europe's cities in 1500 (de Vries 1984): 91 of 10,000 and more (95 were), 35 of 20,000 (43), 11 of
40,000 (18), 4 of 100,000 (4), the mean of four draws; 11.4% of all people in towns (some 10%); the greatest city 630,000
(Beijing, 670,000). Its cities lie by the sea 1.9 times as often as its people do (1.6). The shares of people in each tier of town were set from England
about 1300 and these counts, and so was the luck in which town a region looks to and how each fares: the counts check that the
rule can fit. Which places have the cities is not foretold: it says what sort of place, and luck and history pick among them.
Gaps: England has 12 towns of 2000 (about 50 were), as a cell at half a degree is wider than a market's reach (33 at a third
of a degree); and on some seeds the greatest cities stand on great rivers too often.

`earth_states` divides those towns into states, four times with other luck: 313 of them, the greatest with 14% of all
people (Ming China had some 24%), the ten greatest with 56% (63%) and the thirty with 72% (81%). Their borders lie by rivers of
300 m³/s 1.16 times as often as ruled land does, and among heights of 600 m 1.27 times; today's borders, by the same cells,
1.05 and 1.27 times. A third (33%) of their length runs where one people's land ends, 16% without the pull towards it. Three or four faiths spread, and win 55% of people. Which places have the great states is not foretold.

`earth_soils` checks ten lands' soils and the Amazon's: silt in the Nile delta (70%), Bengal (89%) and the Amazon
(23%), desert soil in the Sahara, thin soil in the Alps (59%), no bare rock on the Philippines; four gaps, all the
modelled climate's. River silt covers 2.2% of land as a cell's main soil and 3.1% by the shares of cells (2.6% by the
FAO), thin mountain soil 10.5%, 12.1% with bare rock (12.3%). The silt's width was fitted to that share.

**Peat** is ground so wet and flat that dead plants pile up unrotted: within 50 m of relief, colder than 7 °C and with
150 mm more rain than the air can take; or in the tropics within 40 m of the sea's level, 40 m of relief and 200 mm.
It covers 3.1% of Earth's land outside Antarctica (0.1% before; about 3% as mapped): western Siberia 68%, the Hudson
Bay lowlands 82%, southern Borneo 54%, the Amazon 2%, Germany 7%. Two gaps: Karelia (4% for a third), whose bogs are
patches smaller than a cell, and the middle Congo, 300 m up and too dry in the model. Seed 42 has 1.0%.

**Animals** (`earth_creatures`): each of Earth's 156 kinds begun where it did, on the climate of `earth_deposits`' Earth, and 47 of them looked for
at 29 places, as they lived before people drove them out. 87.6% of the places a kind lived are reached, and it keeps out of 95.2% of those
it did not; climate alone would reach 91% and keep out of 60%. What is missed is mostly the climate's: wolves in India and Arabia, tigers too far
north, elephants short of India. On a generated world each begins where luck has it, so which land has lions is not foretold.
At sea, 14 kinds are looked for at ten places: 82.7% of those they live in are reached, and they keep out of 97.3% of the others. Most of
what is missed is in the Bering Sea, which the model keeps too mild for ice.

### Magnetic fields

`geoforge_core::magnetism`'s tests: Earth 30 µT, magnetopause 9.5 radii (observed ~10),
auroral oval 71° (observed 65–75°); Mars's dynamo stopped ~4.1 Gyr ago, Venus, the Moon and
Mercury have none; Jupiter 420 µT with a 40-radius magnetopause (a pure dipole; Io's plasma
inflates the real one to 50–100); ice giants multipolar and steeply tilted. Missed: Mercury's
weak field, Ganymede's dynamo, Saturn's weakness for its mass, and moons inside a giant's
magnetosphere.

### Sky and eclipses

- Eclipses (`ephemeris` tests): Sun, Earth and Moon on their real orbits over 30 years give
  2.3 solar and 1.4 lunar (umbral) eclipses a year, against 2.38 and 1.45 in NASA's
  five-millennium catalogues, with total, annular and partial solar eclipses and total
  lunar ones; solar magnitudes ≥ 1 for totals and 0.9–1 for annulars. The Sun's declination
  reaches +23.44° 93 days after the March equinox and −23.44° in December.
- Sky (`sky` tests): the Sun at −26.75, Jupiter at opposition −2.7 (observed −2.7), the
  full Moon −13.0 (observed −12.7: moons get albedo 0.15 against the Moon's 0.12, and there
  is no opposition surge). The stars are the galaxy's sectors around the system
  (galaxy-sectors, November 2026): at the Sun's place in the Milky Way model, over six seeds,
  8,500–9,200 naked-eye stars (the Sun's sky: 9,110 in the Bright Star Catalogue), 18–26
  brighter than magnitude 1.5 (22), 135–167 brighter than 3 (~150), 320–360 systems within 10
  pc (the census: 339), giants about half of the naked-eye stars, the young B stars in
  groups. On the real Earth (the Sun 8.2 kpc out and 25 pc up, the ecliptic turned as it
  is) the band runs through Sagittarius, five times the poles' brightness and broken by dust
  clouds, and through Cygnus. Gap: no Gould-Belt-like local excess of young stars.
- Inside the bulge stars crowd so that a sky lists them to a brighter limit (about four
  Suns' skies' worth), the rest in the glow.
- Other galaxies (universe-and-figures, November 2026): from Earth the LMC, SMC, Andromeda
  and Triangulum at their places (the LMC at l 280.5°, b −32.9°), the LMC 21.4 mag/arcsec²
  at its centre (observed about 21) and more than twice the sky's brightness 40° away,
  Andromeda 20.2 — all four naked-eye, Centaurus A for binoculars. Generated universes:
  Milky Way halos hold 3–6×10¹⁰ M☉ of stars, 7–20 satellites above 10⁵ M☉ (median 50–130
  kpc, under 3% within 20 kpc) and an LMC in 8–25% of halos; halo counts within 15% of the
  mass function. Twelve generated Milky Way skies list 0–5 galaxies to magnitude 8 (most
  of them dwarf spheroidals too faint per arcsec² to see) and a naked-eye galaxy in four;
  the Sun's has four. Gap: whether an Andromeda-like neighbour is as common as in
  simulations is not checked.
- Automatic constellations: a Sun-like sky gets 40–120 figures of 2–10 stars (Earth's
  generated sky: 74; the IAU has 88), no line over 15°, every first-magnitude star in one.

### Weather

`weather` tests: ten years drawn for a temperate climate (10 °C, 20 K range, 800 mm, 60% in
the warm half) come back within 0.6 K of the mean and 10% of the rain, with wet days 25–50%
of days, July 15–21 K warmer than January, snow only in winter, and westerlies from the
west. A date's weather is the same whatever window it is asked in.

Storms (`storms` and `weather` tests, on an Earth-like zonal climate): about 2.5 lows a day
per hemisphere drifting ~70° east over their lives (10–15 m/s), tropical cyclones starting
westward; storm rain at places 100 km apart correlates above 0.7 and 70° of longitude
apart below 0.3; wet days at the near pair go together while the far pair's do not; ten
years with storms still give the climate's rain within 15% and its mean within 0.8 K. A
On the Earth run (`known_cases::earth_climate`, storm field): 87 tropical cyclones a year
(IBTrACS: 80–90) and 6.6 mid-latitude lows formed a day; tropical cyclones passing within
200 km a year: Gulf of Mexico 2.4, Bay of Bengal 0.7, none in the South Atlantic, off Peru
or on the equator, as observed; the Philippine Sea gets only 0.12 (observed the world's
busiest): the modelled western Pacific warm pool is too cool (25 °C at 15°N 135°E, observed
~29), so storms form only in its far east and few reach it still deep. The hazard layer's
own cyclone model is kept as a check (Philippine Sea 0.74, but 0.25 in the South Atlantic).

Phenomena (`weather` test): over ten years at 45° with storms, thunder days, tornadoes,
blizzard days and quakes come within 40% of their rates; most thunder falls in summer, no
blizzards; thunder is likelier on stormy days. In a rainforest cell of Thumi IV, 40
thunder days in its 168-day year (100 a year of Earth days).

A 3000 m range across the westerlies stops deep lows crossing it (67 a year cross that
stretch without it, none with it) and adds lows in its lee (13 against 10).

Gaps: storms are drawn, not simulated: no blocking highs, no lows deepening on each other
or merging (lows steered into the same gap can pile up), fronts are fixed shapes (no
occlusion), and highs are the season's mean pressure only; real lows cross big ranges
weakened and re-form beyond, ours turn aside or fill; the
local part of the weather is still drawn per place; no droughts or wet years beyond the
storms; the anomaly's spread does not change with the season.

### Star systems

`geoforge-systems`' unit tests check systems drawn from the Milky Way model against the
Galaxy's census (`census` prints the same numbers for any galaxy and range of seeds):

| Check | Model | Milky Way |
|---|---|---|
| Brown dwarfs among systems | 20% | four stars to a brown dwarf (Kirkpatrick et al. 2024) |
| Red dwarfs among stars | 83% | ~75–85% of stars (61% of stars and brown dwarfs within 10 pc, Reylé et al. 2021) |
| White dwarfs | 6.1% | 4.8×10⁻³ pc⁻³ of ~0.08 stars pc⁻³ (Holberg et al. 2016) |
| Neutron stars, black holes | 0.55%, 0.17% | 10⁸–10⁹ of each among 1–4×10¹¹ stars |
| Multiples | 25% of red dwarfs, 46% of Sun-like stars | 23–27% (Winters et al. 2019), 46% (Raghavan et al. 2010) |
| Metallicity near the Sun | mean −0.1, 0.2 dex wide | peak −0.15 to 0 (Gilmore 2007; Haywood 2001) |
| Small planets per red dwarf within 200 days | 1.5–3.5 | 2.5 (Dressing & Charbonneau 2015) |
| Sun-like stars with giant planets; hot Jupiters | 13.5%; 0.8% | ~14%; ~1% (Wright et al. 2012: 1.2%; Kepler 0.4–0.6%) |
| Small planets within 200 days per Sun-like star; sub-Neptunes among them | 1.1; 27% | ~1 (Zhu et al. 2018: 30% of stars with ~3); about a third |
| Neighbours' period ratio (small planets) | median 2.1, few under 1.2 | Kepler: peak ~1.6, long tail (Fabrycky et al. 2014) |
| Giants' eccentricity, 0.1–5 AU | median 0.17, 23% over 0.4 | median 0.17, 18% over 0.4 (Kipping 2013) |
| Hot Jupiters with a neighbour inside 1 AU; warm Jupiters | 7%; 33% | rare; common (Huang et al. 2016) |
| Trojans | Jupiter and Neptune, not Saturn or Uranus | the same (Nesvorný & Dones 2002) |
| Pulsars with planets | 0.5% | under 0.5% (Nițu et al. 2022) |
| Neighbouring planets, mutual Hill radii | at least 8 | Jupiter–Saturn ~8; long-lived multi-planet systems 8–10 (Chambers et al. 1996) |
| Asteroid and Kuiper belts | the first giant's 4:1–2:1; the outermost giant's 3:2–2:1 | Jupiter's 2.06–3.28 AU; Neptune's 39.4–47.8 AU |

Their gaps:

- Giants: the red giant branch quickens toward its tip (time per factor of luminosity
  ∝ L^−0.85), then helium burns in the core (the red clump: 50 L☉, 4800 K for Sun-like
  stars) for a fifth of the main sequence, at most 120 Myr. No asymptotic giant branch,
  blue loops or horizontal-branch colours.
- Binary evolution covers a system's inner pair with a donor under 8 M☉ (stable transfer,
  common envelope, merger); no second transfer, contact binaries, X-ray binaries or type Ia
  supernovae, and the sky's stars live as if alone. A supernova that blows off half a pair's
  mass always unbinds it (in fact ~8% of black holes keep a companion). Brown dwarfs cool by
  Burrows & Liebert's fits, which start at 10 Myr.
- A companion's light reaches the other star's planets as part of the year's mean flux only:
  not their colour of light, their days or their seasons.
- Tilts wander or hold by a simple rule (a moon's pull against the star's); the chaotic
  zones themselves are not computed. Thermal tides are worked out for air near a bar and
  scaled past 5 bar by one fit to Venus, (p/5 bar)².
- The climate estimate behind the default world and the viewer's flags is the band energy
  balance at sea level, taken 2.5 K colder for the land: within ~2 K of the climate layer's
  global mean on seven worlds (−6 to +20 °C), but blind to where land lies and how high.
- Moons: regular systems by mass share and a lopsided split; captured giants (Triton) by a
  fixed third of ice giants; irregular moons as one population each; no moons of dwarf
  planets, no resonant chains (Io–Europa–Ganymede), no moon migration over time.
- Rings: one ring system per giant, dust or ice by a draw and the cold; no narrow ringlets
  (Uranus's), no shepherds' or resonances' gaps beyond the one the viewer draws, no rocky
  planet's short-lived ring from a moon torn apart.
- Zodiacal light by belt counts against the Solar System's; its shape is Earth's.
- A giant's light turns its rocky planets into Venuses, but icy moons do not thaw: icy
  interiors ignore starlight.
- Red dwarf worlds get the same air and water rules as Sun-like ones: no flare stripping
  and no water lost while the young star was bright.
- A pulsar's wind does not heat its planets.
- Brown dwarfs' mass (~2% of the stars') is not counted in the populations' mass. M dwarfs'
  bolometric corrections come from nearby stars (Ross 128, Proxima, Wolf 359, TRAPPIST-1:
  within 0.3 mag), interpolated in temperature; metal-poor M dwarfs (Barnard's star) are
  bluer than the table and come out ~0.5 mag faint.
- Asteroids: types by the Sun's belt's shares against the frost line, wherever the belt is;
  elements are each type's meteorite analog with a ±15% spread, not a body's own history;
  large bodies are made of their meteorites too, though they would have differentiated. Outer
  belts and Trojans steepen past a knee (Sol's Kuiper belt: 10 bodies over 1000 km; its largest
  ~1,800 km where Pluto and Eris are 2,400); main belts keep one law (6 over 500 km, real 3).
- Nebulae: H II regions are spheres in 100 cm⁻³ gas grown at 10 km/s, lasting while their
  group is under 10 Myr; reflection nebulae need a cloud or a group under 10 Myr; a
  supernova remnant's light is the Crab's scaled by age. Brightnesses are good to a magnitude
  or two. Within 1 kpc of the Sun's place: ~21 H II regions (Sharpless-like regions within a
  kiloparsec number a few tens), ~21 planetary nebulae (local surveys: a few tens), ~3
  supernova remnants (Vela, the Cygnus Loop and a few others). The brightest H II regions
  (V 3–5 within 2 kpc) are about twice as many as the sky's (Orion, Carina, Lagoon,
  North America).
- Galaxy centres: black holes by scaling relations with their scatter; activity by a drawn
  Eddington ratio, classed by luminosity alone (Ho 2008's Seyferts, by line ratios, include
  fainter nuclei, so ours are fewer: 2.5% of Milky Way-like galaxies against his ~10%).
  Globular systems: the Milky Way's ~176 against ~160, but nearer its centre (median 3.2 kpc
  against ~5); their stars are not generated one by one.

### Other worlds' circulation

- Cells beyond Earth's three are a pattern, not a simulation: very fast rotators (5–7 cells)
  show thin row-by-row streaks in ocean rain, and the ocean gyres still follow one jet.
- Tidally locked worlds: the substellar point is always at 0°E; ocean currents do not carry
  heat to the night side (the SST anomaly is left out).
- The thermostat assumes land is spread evenly; a continent under the star would weather
  more and hold less CO₂ (Edson et al. 2012), and Kite et al. (2011)'s runaway substellar
  weathering is not modelled.
- Giants' bands are drawn from the wind profile, not simulated: no polar hexagon or
  cyclone clusters, storms do not drift, and colour is a palette by class (no chemistry).

## Known gaps

1. **Generated worlds' land gets too much of the rain** (five worlds at 512: 860–1260 mm,
   Earth 780; the sea 980–1090, Earth 1100). Land drier than 250 mm is 0.15–0.28 (Earth
   0.20; was 0.23–0.42 before land evaporated its soil water), hot desert 0.09–0.24 (0.14),
   grassland 0.06–0.08 (0.08). See *Rain*.
2. **Too many large rivers** (21–39 over 10 000 m³/s on five worlds at 512, vs 16): the
   basins are now Earth's sizes, so what is left is the climate's wet land (see *Terrain and
   drainage* and *Rain*). Closed basins fell with it (8% of land at 512, Earth 18%).
3. **Branching** no longer stands as a gap: measured alike, Earth's real map and the worlds
   agree (*Terrain and drainage*).
4. **High ground varies widely** between worlds (8–42% of land above 1000 m; Earth 27% with
   its ice sheets). Interiors far behind any active margin, on slow plates, are lifted by
   dynamic topography (`plateau_m`, now 1200 m); on Earth's real plates the old 1800 m gave
   39% of land above 500 m (ETOPO1 39%) and 11% above 1 km (20%).
5. **Ocean currents are a diagnostic gyre model**, not a simulation.
6. **Closed basins** are 8–21% of land (mean 16.5%) vs Earth's 18%; a basin closes only as a
   whole, not where a wetter river runs through a desert.
7. **The gray greenhouse warms the tropics more than the poles** for added CO₂ (real CO₂
   forcing is flatter), so dim, CO₂-rich worlds have cold high latitudes.
8. **Mercury's basins come out deep** (−7.6 km vs −5.4 km), and the Moon's highest highlands
   low (+5.4 vs +10.8 km): basin depth does not yet depend on the lithosphere's heat.
9. **Titan's methane** runs on a cold-trap rule over the climate's temperatures, not a moist
   climate of its own: ~1% lakes poleward of 55° (Titan: 1.1%), but no methane rain map, so
   its dune belt reaches ±50° (Titan's ±30°), and its seas lie in both hemispheres alike.
