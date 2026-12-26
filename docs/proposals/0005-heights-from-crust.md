# Heights from the crust: isostasy, thickening and erosion

- Proposal #: 0005
- Start Date: 2026-12-02
- Status: implemented (stages 1 to 9 and after, December 2026; what is still short is under "Heights and plates" in `docs/TODO.md`)
- Origin: emerged in discussion, after the model Earth critique and proposal 0004's Tibet work

## Summary

Make heights the way Earth makes them, in three stages each checked against its own real
data. Crust thickness sets height by isostasy. Plate motions thicken and thin the crust:
collisions shorten it over the ground their push deforms, rifts stretch it, arcs add to it,
and the deep crust flows to level plateaus. Rivers then cut the uplifted land until they keep
pace with the uplift, which gives mountains their foothills, valleys and ridges. Province
labels stay, for rocks, hazards and reports, but no longer set heights.

## Motivation

The heightmap is painted by category: geology labels each cell (collision range, plateau,
basement uplift, foreland…) and the elevation layer has a height formula for each label, with
noise for texture and a short erosion pass after. Every edge between labels is a cliff (the
"perfectly raised" look), and every miss against Earth has been fixed with another label or
rule. Tibet's outline took seven (proposal 0004's last commit), and the rule that held its
rims up raised Iran and the Pampean Andes. One end-to-end Earth test lets errors cancel, so we
tune boxes rather than mechanisms.

The goal is landscapes that look like Earth's at every scale, on any world, and a test that
says whether they do. The second only works if heights come from mechanisms.

Isostasy holds on Earth. Fed CRUST1.0's crust thickness (sediments and crystalline crust, 1°),
a single straight line explains 64% of the variance of continental heights 60°S–60°N
(ETOPO1, RMSE 604 m against a spread of 1009). The relation is not straight, and the bends
are the physics:

| Crust, km | 20–25 | 25–30 | 30–35 | 35–40 | 40–45 | 45–50 | 50–55 | 55–60 | 60–65 | 65–70 | 70–75 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Median height, m | −1054 | −100 | 144 | 355 | 386 | 793 | 1974 | 3356 | 4005 | 4629 | 4844 |

Above 45 km, height climbs ~160 m per km of crust, as Airy isostasy says for crust of 2.8
g/cm³ on mantle of 3.3. Between 35 and 45 km it barely moves: that is where the old cratons
are, whose cold, dense mantle roots hold thick crust low. What is left (±1 km) is the mantle's
heat: the Basin and Range and Ethiopia stand 1.5–2 km above their crust, the cratons up to
0.8 km below.

## Design

### Stage 1: heights from thickness (elevation)

- A new product, `crust_thickness` (km, a field), editable and importable like the others:
  painting thickness is a direct way to raise a range or a plateau.
- The elevation layer, given thickness, sets each continental cell's height by isostasy:
  `h = k · (t − t_ref) − root(age) + heat`, with `k` near Airy's 150–160 m/km, `root` the
  craton's cold keel (none for young crust, ~1 km for Archean, from the blocks' ages) and
  `heat` the mantle's lift where the lithosphere is hot (rifts, back-arcs, plumes; today's
  dynamic-topography rule becomes this term). Ocean floor keeps its age–depth curve.
- Sea level still comes from the ocean's volume.

Checked by a known case, **Earth from its crust**: CRUST1.0's thickness and Earth's blocks
in, heights out against ETOPO1, on land skill over flat continents, the thickness–height
bins above, Tibet, the Andes, the cratons, the shelves.

### Stage 2: thickness from the plates (geology)

- Every continent starts at a thickness by age (cratons ~42 km, younger crust ~35, stretched
  margins thinning to oceanic 7 km at the crust's edge).
- A collision shortens the upper plate's crust by its convergence times its duration; the
  shortening is spread over the ground the push deforms (proposal 0004's push and strength
  field: weak ground takes most, cratons pass it on), conserving the crust's cross-section.
- The deep crust flows from thick toward thin, faster the thicker it is, which levels
  plateaus and gives them gentle flanks where nothing strong stops them (south-east Tibet)
  and steep ones where a craton does (the Kunlun against the Tarim).
- Arcs thicken by their magma; rifts thin by their stretching; oceanic plateaus and hotspot
  tracks stand on thick ocean crust.
- Durations come from a rule per boundary (as collision ages do now) and can be painted: the
  workflow stays a painted plate map with directions, no plate history needed. Iran is the
  known cost: its collision is young, and a rule cannot know that without a history or a
  painted age.

Checked against CRUST1.0: Earth's plates and blocks in, thickness out (Tibet 65–75 km, the
Andes 55–70, cratons 38–48, the Basin and Range ~30, ocean 6–8).

### Stage 3: relief from erosion (erosion)

- The thickening rate is an uplift rate. Rivers cut toward a steady state against it:
  at steady state each river's slope follows `(U / K)^(1/n) · A^(−m/n)` (uplift `U`,
  erodibility `K` from the rocks and the rain, drainage area `A`), so heights can be built
  down the drainage network from the sea and the network re-routed a few times (as Cordonnier
  et al. 2016 build terrain), cheaply, instead of stepping through time.
- Isostasy gives the long-wavelength height and erosion the relief around it; eroded mass
  rebounds by about four-fifths, so cutting valleys lifts peaks; sediment fills forelands
  and basins.
- Noise stays only below the grid's own scale, for renders.

Checked against statistics Earth's land follows, not boxes: height bands, slope and relief
by height, river profile concavity (m/n ≈ 0.45), Hack's law, drainage density.

### What stays

Plates, boundaries with per-cell rates, blocks and their strengths, the push field, lithology,
climate and every Earth check. Provinces stay as labels; in stage 2 they are read from the
thickness and its rate rather than painted first.

### How it is built

On the `crust-heights` branch, one stage at a time, regressions allowed while it is built;
`v2-implementation` stays at the last painted-province commit as the way back. Each stage
lands with its own known case before the next starts; the end-to-end Earth case decides
when the branch merges.

## Alternatives Considered

- **Keep patching the painted provinces.** Each fix is local and the cliffs between labels
  remain; the Tibet work showed fixes moving other places.
- **Time-stepped plates with uplift templates** (Cortial et al. 2019, procedural tectonic
  planets). Needs a plate history, which a painted plate map does not give; worth revisiting
  if durations prove too blunt.
- **A full geodynamic simulation.** Too slow and too far from what a world-builder edits.
- **Height from examples (learned or DEM patches).** Looks right but has no mechanism to
  test against Earth or carry to other worlds.

## Open Questions

- How the thermal term is found on a generated world: from tectonic setting and crust age
  alone, or from a mantle-flow field.
- How isostatic height and fluvial relief combine: whether the steady state is solved for the
  whole column with rebound, or relief is cut into the isostatic surface.
- Half-degree cells cannot hold valleys: whether the Earth case checks relief at its own
  scale only and renders add sub-grid relief from the river network.
- Speed of stage 3 at 2048×1024.
- CRUST1.0 (Laske, Ma, Masters & Pasyanos 2013) as a test fixture: freely distributed by its
  authors and IRIS; cite it as they ask.

## Progress

- **Stage 1 (heights from thickness): in.** `crust_thickness` is a product; given it, the
  elevation stands continents by `isostatic_height_m` (fitted on CRUST1.0: plains 390 m at
  35 km or less, 65 m per km thinner, an S-curve to 4.65 km half-way at 53 km, 3.9 km wide;
  a craton's root as 4.3 km less crust). The known case `earth_crust` (CRUST1.0 in, rough
  heights out, ETOPO1 half-degree): land and sea agree on 0.96, skill on land 0.38 (the
  painted provinces score 0.12), correlation over land 0.78, overlap above 3 km 0.72;
  Tibet 4541 m (4970), central Andes 3336 (3170), Tian Shan 1783 (1985), Mongolia 1302
  (1620), Canadian Shield 259 (125). The misses are the mantle's: hot mantle under the Basin
  and Range (215, ETOPO1 1781), the Rockies (1149, 2335), Ethiopia and southern Africa, and
  sinking under the Amazon and West Siberia (~400 m, 80). A heat term is the open part of
  this stage; stage 2 makes the thickness from the plates.
- **Stage 2 (thickness from the plates): first cut in.** The geology makes
  `crust_thickness` (the `geoforge-crust` crate, made in the geology): ocean 7 km, continents 34–40 km by block age,
  arcs +6, rifts ×0.8, old belts' roots; each convergent edge's kept shortening (rate × 40
  Myr × 45%, a quarter of that for an ocean slab) thickens the ground its push squeezes by
  the excess squared; thick crust flows level within its plate. Elevation stands every
  plate world on it, keeping passive margins' slope and shelf, foreland moats and plume
  domes. On Earth's plates: 60 of 83 cases pass (62 painted), Tibet 4689 m (4970), the
  Himalaya 4016 (3199), Ganges 445 (173); misses, recorded as gaps: Iran a 60 km blob
  (4200 m, 1280), the central Andes even along the margin (1492, 3170), the Tian Shan
  (924), Mongolia (71), plains ~350 m high, land skill 0.07. Generated worlds stand flat
  between their ranges until stage 3 brings relief; the Earth-like terrain test is ignored
  until then (7% of land above 1000 m).
- **Stage 3 (relief from erosion): first cut in.** Before erosion, isostatic heights are
  roughened a little (±150 m) and thickened crust more, 40 m per km over 40 km, as ranges
  and basins (Tibet's lakes). Rivers then cut for 3 Myr (was 1); eroded rock rebounds,
  four-fifths of it spread over 150 km, all of it in active belts, so valleys deepen and
  peaks rise without the old uplift-by-height. Earth on its plates: 57 of 83 (now Tibet
  4.9 km above 4 km, the Himalaya 3.3 km); forelands stand ~800 m (Ganges, 173) and the
  1–2 km flanks are still steep (relief 1171 m between cells, 579). Generated worlds get
  dendritic valleys, dissected ranges and lake-dotted plateaus, but plains are still
  smooth.
- **Calibration: first pass in.** An ocean slab's kept shortening is now 30% of how fast
  the plate over it advances on its trench (South America's westward drift), not a share
  of its convergence: the central Andes stand 3150 m (3170). A squeezed belt is at least
  100 km wide and crust past 70 km founders, so narrow margins and polar cells no longer
  pile up 100–400 km of crust (a seed's heights at two resolutions had drifted to 0.85
  correlation on that). Old belts' roots are 10 km. The mantle term grew: rift swells
  (600 m over 200 km, a 700 m graben), a sag of up to 150 m behind slabs, and basins and
  swells of ±500 m over ~1200 km on stable crust, as many down as up. In erosion, active
  belts rise by all they lose (averaged over neighbours) and forelands take no rebound.
  Earth on its plates: 59 of 83 pass, as the painted provinces did, but not the same 59:
  the central Andes and the Cascades now stand near Earth's heights, while Iran (4.5 km,
  1280 m), the Tian Shan (794, 1985), Ethiopia (113, 1826), the plains (Ganges 371, 173)
  and land above 1 km (7%, 21%) are worse than painted, and flanks are steep (1514 m
  between cells, 579). With CRUST1.0's thickness in, 14 of 21 pass (Iran 909, 1280).
  The Earth-like terrain test stays ignored: 7% of a generated world's land stands above
  1 km (Earth 27% with its ice) and 7% drains to no sea (18%).
- **Stage 4, uplands on hot mantle and painted belts: first cut in.** Of Earth's land at
  1–3 km, 84% came out below 700 m: about 56% of it on crust of normal thickness standing
  high over hot mantle (Africa a third of all of it, western North America, Arabia, Mexico,
  Anatolia), 44% on thick crust the plates do not make (Central Asia's far-field belts,
  the Tarim). LITHO1.0's lithosphere thickness explains little of it (skill +0.01 against
  CRUST1.0 isostasy); Earth's hotspots explain more. So the geology now makes `plumes`
  (about 40, gathered over two antipodal upwellings; Earth's are given, 54 from Wikipedia's
  list after Morgan & Morgan 2007), draws a track from every plume, and the elevation lifts
  a swell round each, up to 600 m over ~800 km, merged and never higher (least squares on
  Earth's land and shelves: 550–600 m over 750–1050 km). Hotspot tracks' seamounts are a
  broken chain, half as high as before (Earth's at half a degree stand ~300 m lower than
  ours did). A painted block map may hold belts (the Laramide Rockies, 60 Ma; the
  Appalachians and the Urals, 300 Ma), each an old belt where it really lies. Earth on its
  plates: 60 of 83 pass; the Rockies stand 856 m (2335; 246 before), Ethiopia 587 (1826;
  113), the Appalachians' and Urals' means 358 and 351 m (344, 362), land above 1 km 7%
  (21%). With CRUST1.0's thickness 16 of 21 pass (the Rockies 1667, Ethiopia 1073). A
  generated world: 10% of land above 1 km (7% before).
- **Stage 5, history lite, arcs, superswells and sediment: first cut in.**
  - `upwellings`: the two antipodal places the mantle wells up (Earth's under southern
    Africa and the South Pacific; the plumes' own axis points at the Sahara, so Earth's are
    given), each lifting a superswell of up to 600 m, 20° wide. With CRUST1.0 southern
    Africa stands 953 m (1087; 418 before).
  - `boundary_age`: how long each convergent edge has run as it runs today (Earth: India
    50 Myr, Arabia 25, the Alps 35, the Andes 45, Taiwan 6; drawn 20–60 per plate pair);
    shortening runs over it. Iran 2525 m (4488), Tibet's area above 4 km 1.78 million km²
    (1.37; Earth 2.15).
  - Arcs add their magma over the edge's age (~6 km over 40 Myr at 5 cm/yr, more where
    the slab comes faster) and none over a slab running flat now.
  - Erosion: an active belt's loss no longer also unloads the plate around it (counted
    twice, it lifted Tibet's interior ~500 m), arcs are active, and the rock carried off
    settles on gentle slopes and in closed hollows. The relief between neighbouring cells
    at 1–2 km falls to 847 m (1287; Earth 579), the Cascades stand 860 m (Earth 860).
  - Earth on its plates: 61 of 83 pass, 22 gaps; with CRUST1.0 17 of 21. A generated world
    (42): 14% of land above 1 km (needs 15), 7.6% draining to no sea (8), its largest basin
    14% of the land (at most 9.4): the Earth-like test stays ignored, but close.
  - Cost: smoothing by neighbour passes grew with the square of the resolution (rebound
    over 150 km, crust flow over 500 km), so a 2048-wide world took 232 s (61 before the
    proposal). Rebound now blurs on a fixed coarse grid and the flow touches only thick
    crust: 75 s at 2048, 23 s at 1024 (21 before). Erosion runs twice the steps it did,
    which is most of what remains.
  - Code health: geology had grown to ~2360 production lines (81.6 against its reviewed
    85.9); the crust model moved into its own crate, `geoforge-crust`, leaving geology 84.8.
  - The rock catalogue moved into its own crate too, `geoforge-lithology`: geology 91.5.
- Stage 6, the far field: an edge's squeezed ground fills to 70 km and passes what it
  cannot hold to the rest of the ground the edge squeezes (8% of all squeezed crust had
  been lost above the cap), so a full plateau grows outward; thick crust flows around
  cratons, not into them (Tibet had spread into the Tarim), and the flow keeps volume, not
  the sum of thicknesses, on cells of unequal area.
  - Tian Shan 1990 m (1054; Earth 1985), its crust 51.7 km (46; CRUST1.0 52); the Pamir
    3940 m (3081; 4192), Qaidam 3428 (2611; 3355); Tibet's area above 4 km 2.04 million
    km² (1.78; 2.15), its northern edge 36.6°N (37.4). Earth on its plates 63 of 83, 20
    gaps; land above 3 km becomes one (3.9% of land, Earth 3.3%: Iran and the Andes south
    of 28°S stand high). A generated world (42): 16% of land above 1 km, 9.8% draining
    to no sea, but its largest basin 12.7% of the land (at most 9.4).
  - Still low: Mongolia (392 m, 1620) and the Altai on 34–37 km of crust where CRUST1.0
    has ~48, and the Tarim (498 m, 1248), a craton whose basin filled with sediment.
- **Isostasy, warm young lithosphere, smooth slab sag, and margin averaging (`elevation` v19):**
  - `isostatic_height_m` now uses a softplus Airy knee above ~41 km (~150 m/km) above a
    ~240 m cooled plain, an old craton root shifting that knee upward (~7 km, 900–1700 Ma)
    without pulling normal shields underwater, and warm young reworked lithosphere (+650 m,
    fading 150–450 Ma).
  - Slab sag tapers smoothly away from active belts (`SLAB_SAG_INSET_KM = 300 km`), and
    `cell_margin_height` averages the passive margin profile across each cell so coarse cells
    are not plunged wholly to `-3000 m`.
  - Measured scorecards: `earth_crust` 18 of 21 (3 gaps; Basin and Range 1050 m passes,
    Rockies 2282 m, correlation 0.79, skill 0.37); `earth_tectonics` 64 of 83 (19 gaps;
    Amazon basin 238 m passes, Rockies 1370 m, Tian Shan 1611 m, Tibet 4611 m);
    `earthlike_terrain` stays ignored (land above 1000 m 11.6%, needs 15%).
- Stage 7, Central Asia's belts: the blocks map paints the Mongol-Okhotsk belt (closed
  ~150 Ma: the Hangay, the Khentii, Transbaikalia) and the Altai-Sayan (Paleozoic, rebuilt
  by India's far-field push since ~20 Ma); a painted belt keeps its root under the ranges
  its ground now carries.
  - Mongolia 637 m (196; Earth 1620), the Altai 900 (248; 1987), the Hangay 830 (229;
    2138), on ~38–44 km of crust where CRUST1.0 has 47–51. Earth on its plates 65 of 83,
    18 gaps (relief between cells at 1–2 km, 683 m against 579, passes); on CRUST1.0's
    crust Mongolia stands 1807 m. The mean regional height error on land (~200 km means,
    60°S–60°N) falls from 300 m to 290; Central Asia holds 17% of it (20%).
  - Africa (14%): on CRUST1.0's crust the superswell fits as it stands (a least-squares
    600–650 m over 20°); the plates' heights run 200–400 m lower because the blocks map
    leaves south-central Africa (the Zimbabwe craton, the Pan-African belts) unpainted at
    ~35 km where CRUST1.0 has ~42, and the swell itself stands the Sahara too high and the
    south and east too low.
- Stage 8, back-arcs stand warm (`elevation` v21): ground behind an active arc, across the
  plate that carries it and off cratons (fully to 400 km, fading by 700; Hyndman & Currie
  2011), stands three-quarters as warm as new lithosphere whatever its rocks' age; the
  craton root still goes by rock age. The share is fitted on CRUST1.0's crust against
  ETOPO1 over Earth's back-arcs (0.73). A first version also heated ground beside rifts,
  fully: on CRUST1.0's crust that ground stood ~400 m too high (a fit of 0.21), because the
  rift's own swell already lifts it, so rifts get no extra heat.
  - On CRUST1.0's crust, hot ground stands within ~±130 m of Earth's in East Asia and the
    Mediterranean (+240 to +410 with the full heat); skill 0.38, overlap above 1 km 0.44.
  - On the plates the regional error is 295 m (290 at stage 7): heat is no longer the error
    behind the arcs, their crust is. The Andes', Patagonia's and Iran's is too thick
    (squeezed to ~50 km where CRUST1.0 has 37–44), East Asia's too thin (35.5, 38.5). The
    model's land on Earth's sea becomes a gap (0.15): East China's and Okhotsk's shelves on
    unstretched crust, and an arc misplaced on Australia's NW shelf at the Timor edge.
- Stage 9, slab margins: a plate over an ocean slab keeps its advance as shortening only as
  far as the slab anchors the trench, by the slab's age where it goes down (barely under
  20 Myr, fully past 60; Capitanio et al. 2011: the central Andes shortened most over
  Nazca's oldest slab), each stretch's squeezed ground taking its share; and an ocean
  slab's push fades over 500 km (a collision's over 1000–1500), as belts behind
  ocean-continent margins run 300–500 km behind their arcs.
  - The Andes had ~60 km of crust out to 800–1100 km from the trench at every latitude;
    it now ends by 800–900 km, and Patagonia south of 45°S is back near CRUST1.0's.
    Correlation over land 0.73 (0.70), skill over flat continents 0.27 (0.22), overlap above
    3 km 0.54 (0.50), land above 3 km passes (0.03, Earth 0.033); regional error 284 m
    (295); 65 of 83, 18 gaps. The Peruvian Andes 1791 m (2034), the central Andes 2310
    (3170): the plateau now sits short of its width; the Cascades 595 (860).
  - A generated world (42) loses high ground: 9.9% of its land above 1 km (14.1%), most of
    it from the shorter slab reach (10.7% with the anchor alone undone). Its slab margins
    had raised belts 500–1000 km behind their arcs, as the Andes' foreland was on Earth;
    without them little else lifts generated land (no history of old belts, a single
    superswell), which is what the Earth-like test now measures.
  - Tried and dropped: a cold, unshortened forearc (the flow thickens it anyway, and the
    volume it refuses spreads farther back: 286 m).
- Shelves leave a landmass its core (`elevation` v22): a passive margin's shelf, slope
  included, ends by halfway to its landmass's deepest ground (Madagascar, ringed by wide
  stretched-crust shelves, had drowned: land 8% of it, now 42%; Earth 81%, its highlands
  held up by mantle the model does not give it). Capping the slope too surfaced tiny
  continental fragments (the model's land on Earth's sea 0.16), so the slope stands.
  - The Timor edge's arc on Australia's NW shelf stays: the model puts ocean under
    continent, while Australia's margin went under the Banda arc after its ocean was
    consumed; that needs subduction polarity as an input (PB2002 writes it in its boundary
    names).
- Next: the Altiplano's width (crust thick out to ~800 km from the trench at 20°S on
  Earth), Iran (Arabia's rate), Central Asia's old crust, Africa; then basins and the
  Earth-like test.
