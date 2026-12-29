# Heights fitted end to end: crust, subsidence, erosion and the sea floor together

- Proposal #: 0008
- Start Date: 2026-12-17
- Status: deferred (stage 1 implemented; stage 3 tried and not kept; stage 2 not needed: the past's sags already stand at Earth's height, proposal 0015; stage 4 open)
- Origin: emerged in discussion, from the experiments of 15–17 December (`docs/TODO.md` h)

## Summary

The land's heights are fitted to ETOPO1 before erosion, on crust thinner than Earth's, with
lowlands held low by that thin crust rather than by subsidence; erosion then lowers the
fitted surface again; and the sea floor lacks the swells that would raise the sea and so the
coasts. Each part was fitted alone, so each hides another's error. This proposal fits them
together on the finished heights: continental crust at CRUST1.0's crystalline thickness,
basins sunk by their own subsidence, erosion that carves without moving a region's
heights, and swells under the sea, with the land's constants refitted once with all of them.

## Motivation

Earth's regional land error (~200 km, 60°S–60°N) has stood at 220 m through a dozen
experiments since 12 December; generated worlds' land between 60°S and 60°N has half Earth's
share at 1–2 km (8%, Earth 15.3%). What the experiments found:

- **The crust is thin, and the lowlands rely on it.** Inland of passive margins CRUST1.0's
  crystalline crust is 41.5 km where the land was last reworked under 450 Ma and 37.9 km at
  900–1300 Ma; the model's is 36.9 and 33.9 (old ground matches). Sediment is not the
  difference: it averages 1.3 km on land. Most regions the Earth case leaves low are thin by
  4–9 km. But young crust at 40 km takes the regional error to 292 m: its lowlands fall from
  26% to 17%, because the model's lowlands are its thin young crust. On CRUST1.0's own crust
  the model has 16% (Earth 27.4%): platforms and old rifts (West Siberia, the North German
  basin, the Pampas, Chad) stand 360–490 m too high. Earth's stable land stands at ~430–490 m
  whatever its crust between 32 and 44 km, and at ~400 m under more than a kilometre of
  sediment against ~830 m without: its basins are sunk, not thin.
- **Erosion lowers the fitted heights again.** The rough heights, fitted to ETOPO1, put
  Earth's land in its height bands within 3.2 points (L1 over six bands); after erosion 11.6:
  land at 1–2 km loses 200 m on average (145 m still over ~150 km), mountains 390 m, the
  lowlands gain 29 m, and 3% of the land is cut to sea level (cells whose rough height has a
  median of 142 m and a 90th percentile of 1370 m: a cell's height becomes its river's).
  Erosion lowers the land's mean by 57 m and moves the regional error by 2 m. Shorter
  erosion (1.5 Myr) improves every height measure (per cell 332 → 328 m, L1 11.6 → 9.4) but
  takes the relief between neighbouring cells at 1–2 km from 492 to 431 m (Earth 579); a
  narrower rebound (75 km) gives L1 9.0 at 476 m and per cell 333. And the rebound, meant to
  give back all the rock rivers remove, gives back ~87% each step (the blur and the coasts
  lose 13% of what is spread, the active belts 12%, cells cut to sea level the rest): that
  leak is what keeps the lowlands low. Made whole, the land keeps its mean (−57 → −7 m) and
  land at 1–2 km keeps most of its height over ~150 km (−145 → −53 m), the relief between
  neighbours rises to 517 m, but the lowlands rise into the 200–500 m band (26.2 → 22.2%;
  L1 15.0, per cell 342 m, regional 223 m). The lowlands' sediment needs room to sink into.
- **The sea floor lacks swells, and adding them moves the coasts.** The sea floor's
  regional error is 365 m: too deep over swells and plateaus (Iceland, Cape Verde,
  Polynesia, Walvis, Ontong Java), too shallow over the old basins (the north-west Pacific by
  660 m over 11 million km²). Fitting its residual wants plume swells at 0.73 of the land's
  and superswells at 0.27 (393 → 377 m; with the sediment terms 362). But any swell under the
  sea raises the sea: at the water-loaded 1.45 the land falls from 0.29 to 0.21 of the
  surface. The land's constants were fitted with the sea where the swell-less floor puts it.
- **Back-arcs show the same knot.** Stretched over one episode, the Earth case's back-arc
  crust nears CRUST1.0's (the Sea of Okhotsk 26.6 km, 28.7), and its shelves stand ~+100 m
  where Earth's are below the sea; on CRUST1.0's crust the heights put the stretched
  back-arcs 370–680 m too high (Okhotsk, the Aegean, the East China Sea), the thin crust's
  65 m/km (fitted; Airy's would be ~150) and the heat behind arcs compensating each other.

Proposal 0007 found the under-crust predictors spent for the regional error. These are not
under-crust predictors: they are how the fitted parts meet.

## Design

One forward model, fitted once on its finished output; each stage below is kept only if the
gate holds.

1. **Erosion keeps a region's heights.** The rebound gives back all it is meant to, under
   the range that wore down rather than the plain beside it: each cell's loss is shared over
   ~150 km among the cells by how much was lost within 50 km of each, the sea beside a
   coastal range taking its share (the shelf it lifts). A lowland's deposits sink it by
   ρ_sediment / ρ_mantle of what is laid, shared alike. Gate: on Earth's plates the final
   heights' L1 within 2 points of the rough heights', the regional error no worse than
   220 m, relief between neighbouring cells at 1–2 km within 350–750 m.

   *Done (erosion version 10).* L1 4.8 (rough 3.2; was 11.6), regional 220 m, per cell
   336 m (was 332), bias −29 m (was −66), relief 468 m; generated land L1 17.6 (was 16.8).
   The per-cell gate first set (no worse than 332 m) rewarded shrinkage: erosion that
   lowered the land helped where the rough heights stand too high (the Peruvian Andes,
   Patagonia, south-east Africa) and hurt where they stand too low (the Altiplano,
   Mongolia, Mexico), so the regional measure replaces it. The cell's mean rather than its
   channel (Hack's law) is dropped: the rough heights' relief between neighbouring cells at
   1–2 km is 243 m and ETOPO1's half-degree cells' 579, so at this scale the carving is
   relief Earth has. Erosion spread over the land alone lifted coastal ranges' cells above
   3 km (L1 2.7, per cell 345 m). The overlap of land above 3 km falls from 0.60 to 0.58
   (0.61 before erosion; the area matches Earth's, the place does not) and is a known gap.
   Generated worlds' rough heights carry their own error (land at 1–2 km 9%, Earth 15%),
   which erosion now keeps: stages 2 and 3.
   *Findings before stage 2.* On the model's own crust, basins already stand low where
   the past holds their rift (West Siberia 67 m against Earth's 90, the Amazon 78 against
   86) and too high where it does not (Chad, the Pampas, Turan, Eyre): sinking them by
   McKenzie on today's thinned crust would sink the first twice. Stages 2 and 3 go
   together or not at all. The crust is 2–4 km thinner than CRUST1.0's on young and
   unassigned ground (34.6 against 38.6 km for stable land 400 km inland with no block),
   but at 37 km Earth's land stands 59 m too high (regional 238 m): the isostasy fitted on
   CRUST1.0 puts stable land 69 m too low and thick belts too high, and only a refit of
   both moves together. A sharper margin taper (90 km) lifted coasts but drowned no shelf
   (shelf share 0.02, Earth 0.037). Generated worlds differ from Earth less in how a
   setting stands than in which settings they have: their stable land varies less over
   1000 km (SD 233–294 m against Earth's 360), cratons hold 24% of land (Earth's plates
   14%), and rifts and rifted margins are scarce (1% and 3% of land against 5% and 9%).
   Their collisions closed at 8–10 cm/yr until colliding continents stopped dragging
   slabs (tectonics version 9): now 3–6, as Earth's.

   *Stage 3 tried.* Crust fitted to CRUST1.0 (young 37.5 km, old 41, the squeeze's crust
   26 km: every province's bias within 2 km, |error| 5.0 → 4.3 km) with the isostasy refitted
   on CRUST1.0 (plain 160 m, 85 m/km thinner, 140 m/km above 42 km, a 5 km root): on
   CRUST1.0 itself land error 281 → 266 m and its bands' L1 24 → 12, but on Earth's plates
   regional error 220 → 237 m, bias −77 m, bands L1 3.2 → 12.4, Tibet and the Tian Shan
   fail. The heights fitted end to end on the model's own crust stand nearer Earth's than
   heights fitted on CRUST1.0 and a crust fitted to it: per cell the model's crust still
   misses CRUST1.0's by 4.3 km, and those misses cost more than the consistency gains.
   Not taken.

   *What sets a generated world's bands.* Per world, land's bands L1 runs 13–47 (Earth's
   plates' model: 5). Two things decide it. The share of land in active settings (collision
   belts, plateaus, arcs, basement uplifts, forelands, rifts): Earth 30%, the worlds 12–27%,
   and the worlds below 20% are those far from Earth's bands; continental rifts (Earth 5%)
   are all but absent, since each drawn plate carries its continent inside it and a
   divergent edge seldom crosses one. And the sea's level: older ocean floor holds more
   water, so a world whose floor averages 90 Ma (Earth ~62) stands its land 150 m higher.

2. **Basins sink.** The past's rifts and sags subside thermally once their heat has gone
   (McKenzie's subsidence, the complement of the lift the heights already have), and their
   fill loads them; a basin's floor stands where its fill reaches. Gate: on CRUST1.0's crust,
   the platforms and old rifts within 150 m of Earth (West Siberia, the North German basin,
   the Pampas, Chad) and the lowlands within 3 points of Earth's share.
3. **Continental crust at its measured thickness.** Continental crust ~40 km at every age
   inland, as CRUST1.0's crystalline crust is, with the squeeze's volume counted on the
   crust it shortens and refitted on the ranges (Tibet's ~70 km, the Andes' 55–70, the Tian
   Shan's ~50). Gate: inland passive crust within 2 km of CRUST1.0's crystalline at every
   age; the Earth case's regional error no worse than 220 m with stages 1–2 in.
4. **Swells under the sea, and one refit.** Plume swells and superswells lift the sea floor
   as the residual fit gives them; the land's isostasy constants, back-arc heat and thin
   crust's slope are refitted once on CRUST1.0's crust against ETOPO1 with the sea where the
   whole forward model puts it. Gate: the sea floor's regional error under 350 m, the land's
   under 215 m, the land's share of the surface within 0.01 of Earth's.

Generated worlds take every stage unchanged; their suite (land 60°S–60°N by height band,
basins, inland profile) is the check that the fit generalises, not a target.

## Alternatives Considered

- **Tune each knob where its error shows.** The last dozen experiments: each moved a
  compensation elsewhere (thicker crust sank the lowlands, swells raised the sea, shorter
  erosion flattened the valleys).
- **Fit the land's constants on eroded heights as erosion stands.** It would hide stage 1's
  error in the isostasy, and generated worlds at other resolutions would inherit it.
- **Use CRUST1.0's sediment and residual topography for Earth.** They stay checks; generated
  worlds have neither.

## Open Questions

- CRUST1.0's sediment layer for the checks (read from its distribution; licence for a binned
  fixture).
- Whether stage 1's valley share should follow the climate's runoff as erosion does.
- Whether thermal subsidence needs the basins' fill as a product of its own (a sediment
  thickness), which lithology and soils would read.
