# Open items, in order

The working queue, highest payoff first. Detail and history live in `V2_ROADMAP.md` (section
named in brackets) and the scorecards in `V2_REALISM.md`. Accuracy comes first for now:
slower is fine. Speed is item 15.

## Where to pick up (27 November 2026)
The last Earth A/B run (`scripts/real-earth/ab.sh`, page in `V2_REALISM` → *Rain*) puts the
largest remaining gaps in the model's own circulation. In order:
1. **The circulation's divergence** (item 5): the model's winds converge 2.5–3× as hard as
   ERA's at 850 hPa, and into the desert heat lows. Fixing it unlocks moisture flux
   convergence (item 7), the biggest rain gain measured (land rain correlation 0.65 → 0.74
   on observed winds), and with it the land/sea rain split and too many big rivers (item 11).
2. **A Walker circulation** (item 7): East Africa and the Arabian Sea rise where Earth's air
   sinks.
3. **Temperatures that follow** (item 4): dry subtropical land 5–9 °C cold, tropical
   highlands' seasons too wide, Lima warm, Reykjavik cold on the model's winds.
4. **Heights from the crust** (proposal 0005, branch `crust-heights`): stages 1–3, a
   first calibration, stage 4 (plumes and painted belts), stage 5 (superswells, edge
   ages, arcs from magma, sediment), stage 6 (shortening a full plateau passes outward:
   the Tian Shan stands), and the Airy isostasy / warm young lithosphere / smooth slab-sag /
   margin-averaging pass (`elevation` v19: Basin and Range passes on CRUST1.0 at 18 of 21,
   Amazon basin passes on Earth's plates at 64 of 83) and stage 7 (Central Asia's painted
   belts: 65 of 83) and stage 8 (back-arcs stand warm, fitted on CRUST1.0: 64 of 83) are in.
   Stage 9 (slab margins: young slabs anchor less, slab pushes reach 500 km: 65 of 83) is
   in. Next: the Altiplano's width and Iran; Central Asia, Africa, the western US and
   basins need a past (proposal 0006, history lite). Stages 1 and 1b are in, on trial:
   the past as GeoJSON events (`past_events`, crate `geoforge-history`) compiled into a
   thermotectonic age (warmth and craton roots), collision roots over any block and
   rifts' stretching (`stretching`, McKenzie's thermal lift). On the western US (old
   Wyoming and Yavapai-Mazatzal crust, the Laramide and Sevier as collisions, the Basin
   and Range as a rift; the Pacific's squeeze of California dated from ~5 Ma) its error
   falls from ~550 m to ~150 m in the Rockies, ~230 to ~100 in the Basin and Range and
   +1000 to −230 in northern California; the Colorado Plateau stays ~400 m low (its crust
   ~5 km thin). Generated pasts have begun (margins accreting young terranes; only cratons
   keep roots): land above 1 km on seeds 42 / 7 / 2026 from 11 / 2 / 12% to 18 / 3 / 22%.
   Tried and not kept (2026-12-10): the drawn paleo-orogens as dated collisions (heights
   +0–0.7 points of land above 1 km, the largest basin 13.8 -> 15.5%) and failed rifts from
   passive coasts (no change to the largest basin). The Earth-like terrain test now fails
   only on that basin: a continent spanning 130° of longitude drains through one foreland
   trough at the foot of an orogen on its polar coast. Next: what parts a continent's
   interior drainage (old belts and swells standing above the plains, dry interiors closing
   into endorheic basins), then a rule for which old roots survive (and Hasterok et al.
   2022 for Central Asia and Africa).
   Done 2026-12-10/11: an upwelling under the largest continent; continents fill only part
   of their plates (oceanic plates chosen by area); drawn interiors hold plume heads and
   failed-rift sags at Earth's rates; Earth's past gives its flood basalts and rift basins
   (68 of 83, regional error 280 m). The Earth-like suite (`scripts/earthlike`, seeds 1–5):
   largest basin 16.8 -> 11.3 Mkm² (Earth 5.9), its share of its continent 0.16 (Earth
   0.15), land above 1 km 17.6% (Earth 25.4%). Tried and not kept: continents at their
   plate's leading edge, Earth-like crust ages by depth into a continent, Palaeozoic interior
   sutures (roots too worn to matter), stronger random basins and swells (Earth's error
   281 -> 325 m). Then, from the Earth A/B's error map (11 December; regional error 280 ->
   262 m, 68 -> 71 of 83): plume heads add their crust (277); slabs shorten most at their
   middle, Schellart et al. 2007 (275); Earth's last continental collisions as past events
   (272); the superswell at 1 km (262). Tried and not kept: sediment refilling old sags to the
   column's weight (lifts West Siberia, Paris, the North Sea: sags fill to their outlet, not
   their rims), warm lithosphere at 900–1100 m (lifts West Siberia and Tibet), longer hotspot
   tracks with seamounts sinking with their floor (tracks follow PB2002's no-net-rotation
   motion, ~2° off the chain, no Emperor bend). Then (3e4c771, 257 m): plume heads and
   failed rifts no longer reset the thermotectonic age (their heat is McKenzie's, gone in
   ~60 Myr; the Paraná stood 680 m high on it), and old sags fill to the sea. Against 9
   December every continent but Asia is better (South America 396 -> 378, Asia 440 -> 424 but
   423 at 7ea2071). Then (11 December, 255 m, 73 of 83): continental crust ends 2 km down
   (the slope rose from 3 km down at the crust's edge, so every continent's first ~100 km sat
   a kilometre deep: the slope's share of the surface 0.034 -> 0.065, Earth 0.065, and the sea
   set by the ocean's volume moves from 48 m below the isostatic fit's sea to 12 m above it);
   and eroded rock rebounds in full (the crust heights stand on is today's, already thinned by
   the erosion that cut today's valleys; four-fifths took land at 0.5–2 km down by 270–430 m).
   Mongolia, Ethiopia, land at 1–2 km, the slope's share and skill over flat continents pass;
   generated worlds' mean land 731 -> 766 m (Earth 784), land above 1 km 18.3 -> 20.5%, the
   largest basin 11.6 -> 10.4 Mkm². Tried and not kept: Phanerozoic crust at CRUST1.0's
   36.8 km (every orogen +400 m), warmth 1000–1200 m (Tibet too high), rift flanks warm like
   back-arcs (the Nubian side overshoots), Earth's crust edge at 3 km down in its inputs (the
   sea rises over everything). Then (diagnosis only, 11 December): by province on Earth's
   plates the model's crust against CRUST1.0 is too thick in collision orogens (+5.9 km),
   arcs (+4.0), forearcs (+6.6) and accretionary wedges (+11), too thin on cratons (−2.7) and
   platforms (−2.2), and Tibet's plateau too thin (66.7 against 73): so collision orogens
   stand ~770 m high and arcs ~720 (Zagros +1000, Burma +970, the Bolivian lowlands +1600
   under an orogen province), while cratons and platforms, half the interior, stand 70–100 m
   low. Erosion still lowers narrow wet uplands (the Mexican plateau 956 -> 490 m, eastern
   South Africa 1159 -> 828, Anatolia 901 -> 538) because rebound blurred onto the sea, active
   belts and loaded basins is lost (~37% of it on Earth). Tried and not kept: closed basins
   that keep their water by their water balance (Sobel et al. 2003; 259 m, the Himalayan
   front aggrades), rebound spread over the land that can take it (254, or 261 when active
   belts are excluded too: small islands and Patagonia over-lift), rifts thinned only along
   their axis (256: Airy's soft knee gives the shoulders nothing), Phanerozoic crust at 36.8 km
   with less shortening kept (272: Tibet thins, the belts barely), no slab sag (260, the shelf
   fails), no random basins and swells (245, but flatter generated interiors). Arabia at its
   geodetic rate (ArRajehi et al. 2010: 25 mm/yr at the Makran against PB2002's 37) needs
   Nubia's too, or the Red Sea opens at 5 mm/yr. Land below the sea but cut off from it (the
   Amazon at −220 m, the Tarim, the Ordos) is taken for sea by erosion. Next:
   a. Warmth against heat flow by tectonothermal age (Vitorello & Pollack 1980) rather than
      one fade from 150 to 450 Ma: Mesozoic collisions keep their belts warm too long
      (NE Iran +750 m, Verkhoyansk's north end +800, the Brooks Range's west end +550, Song Ma
      +400 on the 130–240 Ma collisions of Earth's past). By thermotectonic age on ordinary
      crust the residual does not follow a reshaped curve (0–30 Ma is western North America
      alone), so the overshoots are the collisions' roots, not their heat.
   b. Patchy superswells: swells over the plumes round an upwelling with basins between,
      not one smooth dome (the Congo basin rises with it; generated continents tilt to drain
      one way; Arabia, Brazil and Australia stand low).
   c. Thicker Paleozoic crust only where it was thickened (CRUST1.0 36.8 km on untouched
      Phanerozoic blocks against the model's 34; a global base lifts every orogen); then the
      far-field push. Madagascar's highlands (Neogene uplift over hot mantle) and its steep
      eastern margin, which the 90 km slope still drowns.
   d. The central Andes' plateau past 61 km where shortening is greatest (CRUST1.0 73);
      Arabia's rate from geodesy; flat-slab segments.
   e. Hotspot tracks as past events in the hotspot frame, given for Earth with the Emperor
      bend; an ice-sheet layer; polar land scored against bedrock.
   f. Mexico's past; back-arc extension with arc heat (South China, Bering).
   Proposal 0007 (draft) would replace the support terms under the crust (warmth, root
   shift, back-arc and plume heat, superswells, swells, slab sag, random basins) with a
   lithosphere and a mantle-support product checked against residual topography
   (`scripts/earthlike/diag/residual_test.py`): the model's support beyond its crust matches
   Stephenson et al. 2024 at r = 0.49–0.60, Earth's at 0.83. Its stage 1 check
   (`lithosphere_check.py`, findings in the proposal) says a perfect lithosphere term removes
   ~5% of the error and a perfect mantle term ~12%; stage 2 is not worth building for Earth.
   Instead (12 December: 246 m, 74 of 83): continental crust thins toward the ocean (a third of
   its block's base at the edge, regained over ~180 km: CRUST1.0's profile from the 2 km
   isobath); behind the shelf, necked crust fills to 50 m under the sea (coastal plains, the
   shelves the sea's last rise drowned); eroded rock rebounds under the land, not the sea, and
   forelands rebound like the rest (erosion took 136 m off the land's mean, 400 off forelands);
   the random basins and swells are gone where the crust is given (they cost Earth 8 m; a
   world's basins come from its past's sags and its plumes). Earth's land on the model's sea
   passes; the Tian Shan on CRUST1.0's crust falls to 1.49 km (a gap: hot mantle).
   Then (239 m, 75 of 83): PB2002's microplate edges in SE Asia and Melanesia run their
   Pliocene–late Miocene ages, not the default 40 Myr (Borneo's 60 km crust and the Arafura's
   are gone), and an arc weakens its upper plate's continental edge out to 1000 km from the
   trench, so the Andes, not the Brazilian shield, ride over the Subandean front (South
   America's regional error 377 -> 334 m). On CRUST1.0's own crust the rough heights miss by
   231 m, the model's by 238 m: the crust is no longer what holds the heights back.
   Then (235 m): Earth's past carries the Afar plume's spread under the Arabian shield (its
   harrats, ~12 Ma), whose heat lifts western Arabia as Ethiopia's head lifts Ethiopia
   (Africa's regional error 270 -> 256 m), and the Kenya dome's (the East African plume's
   Miocene-Quaternary volcanism, ~15 Ma; 232 m, Africa 251 m). Arabia's edge runs 18 Myr:
   ~27 Myr of contact at GPS's ~2.2 cm/yr at PB2002's 3.4–3.7 (227 m, Asia 390 -> 371 m; Iran's
   crust 53 -> 49 km against CRUST1.0's 43; land above 3 km overlaps Earth's). The Moroccan
   hot line (the Atlas's Miocene-Quaternary volcanism over thin lithosphere, ~10 Ma) joins the
   past (224 m, Africa 245 m). These heads are documented heat, not fits: the Middle Atlas,
   the harrats and the Kenya dome each erupted over lithosphere thinned to ~60-80 km. Tried and dropped: thicker young crust (37 km,
   CRUST1.0's; regional -4 m but per cell +7: back-arc shelves such as the Okhotsk, Yellow
   and Sunda seas, thinned by back-arc extension the model lacks, rise above the sea); no slab
   sag (-3 m regional, +8 per cell); a lift far from active margins (worse at every scale);
   the African upwelling moved north-east (worse); refitting the plume swells and superswells
   on CRUST1.0's crust (228 -> 223 m at best, within noise); younger generated continents
   (more lowland but less high ground and smaller relief).
   g. Where shortening goes (12 December, first stage done: 253 m, 73 of 83). The squeeze now
      weights ground by its excess^1.5 and a toe: a collision's front takes 30% of its share,
      rising to all of it 300 km behind; over a slab nothing within 50 km of the trench
      thickens, everything 450 km behind fully. Flow smooths over 150 km (was 500) and not
      into cold forearcs or wedges; a slab edge keeps 17% of its plate's advance (was 30%,
      calibrated on 3 cm/yr where Earth's hotspot frame gives South America 4.8). Against
      CRUST1.0 by province: collision orogens +5.9 -> +3.3 km, accretionary wedges +11 -> +5.8,
      forearcs +6.6 -> +5.2, plateaus +1.6 -> +2.3, arcs +4.0 -> +5.0; Tibet's profile behind
      the front, Iran's and the Altiplano's follow CRUST1.0's shape. The Pampean ranges pass;
      Tibet's northern edge is a gap (36.3°N). Next in this rework:
      - Northern Tibet stands ~1 km above the Airy height of its 55–60 km crust (hot mantle,
        lithosphere gone: Molnar et al. 1993), and the Himalaya above theirs (flexure on the
        Indian plate): a plateau-mantle and a range-flexure term in the heights.
      - Ground below the sea but cut off from it (the Tarim, the Ordos, the Amazon at −220 m)
        is sea to erosion, so the Kunlun's flank erodes to sea level.
      - Budgets: PB2002's microplate edges (Woodlark, Burma, Banda, Molucca) run the default
        40 Myr at their full rates (1000+ km kept over 100–500 km edges; CRUST1.0 shows none);
        the Andes at 32–40°S keep 2–3 times CRUST1.0's thickening, Ecuador and Colombia
        almost none of their 14,000 km³ per km; Arabia's rate.
      - The Altiplano's eastern half (600–800 km from the trench) is 15 km thin: a slab's push
        fades over 500 km where the Andes' belts run 600–800 km in.
   h. Generated stable interiors stand 150–250 m above the Earth case's (platforms 565 m on
      38.9 km of 1.8 Ga crust in seed 1, against ~410 m on 36.9 km in Earth's), so the inland
      profile runs high 250–1000 km in and the Earth case low: generated block ages and
      CRUST1.0's thickness by age want checking together. Land at 60°S–60°N (12 December):
      generated worlds put 73–75% of it at 200–1000 m (Earth 51%), 9–14% under 200 m (27%)
      and 9–10% at 1–2 km (15%). Their old crust is mostly terranes (77%, Proterozoic ages from
      the plate-edge distance) with no craton root, where Earth's Precambrian crust is mostly
      cratonic. Tried: roots on old terranes too (the middle moves down to 200–500 m, but the
      uplands and the relief shrink and the basins grow); younger generated crust (a third
      Phanerozoic, as Earth's: a little more lowland, less high ground). What they lack is
      Earth's spread, lowlands from sags and forelands and uplands from swells and plateaus,
      not a shift. Found 13 December: much of the missing lowland is the sea's level. With
      Earth's water (2.62 km), a generated world's sea stands 70–250 m lower against its
      continents than Earth's (ocean floor 0.62 of the surface and deeper at a given age, so
      its basins hold more), and its continents keep only 17% of their crust under the sea
      (Earth 25%). Branch `generated-spread-wip`: Earth's 40% continental crust and ages by
      area as Earth's divide (a quarter Phanerozoic, half ~1 Ga terranes, a quarter cratonic
      cores) lift land under 200 m from 8.6% to 20.3% over five seeds and put 500–1000 m at
      Earth's share, but cut 1–2 km to 9.8% and miss the any-resolution check (land and sea
      agree on 89.5% of cells, needs 90%): coarse cells' margins hold twice the fine grid's
      water (the margin is measured from the coast cell's middle, half a cell inland of the
      crust's edge), and more coastal lowland moves more coast between grids. The uplands
      want what generated continents rarely have: plate edges through them (rifts 0.6% of
      their land, Earth 5.2%; extended crust 3–4%, Earth 9%; collisions 0–1%, Earth 2%).
      14 December: the any-resolution miss was mostly the drawn past and blocks being drawn
      by cell index from one random stream (rifts and terranes fell elsewhere on a coarser
      grid; crust differed by 3.2 km between 128 and 512 wide). Fixed on this branch (1.9
      km); with it, branch `generated-spread-2` (the 40% crust and area-ordered ages on top)
      passes the check (land and sea agree on 91.2%; eight seeds average 94.0%, about what
      38% crust gives). Its uplands fall (land at 1–2 km 9.0%, Earth 15.3%;
      the largest drainage basins grow to 14 million km², Earth's 6). Generated crust sits
      in the middle: 67–69% of land on 34–41 km (the Earth case 48%, CRUST1.0 44%), 7–9% on
      41–50 km (12%, 33%). Joining half of neighbouring continents across their plates' edge
      (continent on both sides of 14% of edge length, from 9%; Earth 31%) gave more rifts
      but no uplands: generated rifts stand ~450 m and extended crust ~300 m (Earth's 890
      and 500), so what lifts Earth's rifts and stretched ground (the swells under East
      Africa and the Basin and Range) is the missing part.
      15 December, merged here (they were branches `generated-spread-2` and `-3`): the 40%
      crust and area-ordered ages; plume heads drawn round the mantle's upwellings (moved
      nothing); sutures of closed oceans at Earth's Mesozoic rate (eleven belts in its ~205
      million km² of continental crust; land at 1–2 km 9.0% → 10.9%, mean 595 → 626 m); plate
      speeds from slab pull (fitted on PB2002, r = 0.74; colliding continents keep half their
      pull, or they stall). Over five seeds the land's heights come nearer Earth's (six bands,
      L1 distance 41 → 25 points; under 200 m 8.6% → 21.9%, Earth 27.4%; mean 769 → 627 m,
      Earth 690), but the uplands are still short (1–2 km 10.3%, Earth 15.3%; above 1 km
      15.5%, Earth 25.4%) and the largest drainage basins too big (14.5 million km², Earth
      5.9). Earth's basement uplifts (the Rockies, the Tian Shan) stand on warm, young
      lithosphere (88% reworked since 450 Ma); generated ones mostly on cold. Tried and
      dropped: margins measured from the crust's edge, not the coast cell's middle (the Earth
      case 220 → 224 m and its land above 3 km fails); old belts as weak seams for the inland
      squeeze (no change). Bodies now scale: continental crust ages with its system's age;
      gravity scales only heights that strength sets (crust's greatest thickness), not
      isostasy; tectonic vigour (gravity and heat flow) sets how often past events come and
      how fast slabs pull. Continents now sit on the side of their plates away from the
      plates' ridges, as rifted from them (an Atlantic behind them, their leading edges on
      the plates' other edges): over five seeds land under 200 m 21.9% → 28.1% (Earth 27.4%),
      2–4 km 2.0% → 3.3% (3.9%), the largest basin 14.5 → 11.3 million km², the six-band L1
      distance 25 → 20 points; but 1–2 km 10.3% → 7.6% and above 4 km 2.2% → 3.0% (2.1%).
      Setting them further off (0.3–0.6 of the plate's radius, not 0.15–0.5) lifts 1–2 km to
      9.1% but above 4 km to 4.2%; not taken. Generated sea stands ~250 m lower against its
      ridges than Earth's: generated old floor lies ~2000 km from continental crust (the
      Earth case's 500–700 km), so it lacks the continental rise's sediment, and the Earth
      case's crust type (ground above −2 km) makes continents of its oceanic plateaus and
      arcs, which the rise's sediment then rings. Swells and superswells lift only
      continents; on Earth they lift the sea floor too (the Pacific superswell, Hawaii's).
      Where the uplands go missing (15 December): not the isostasy. On CRUST1.0's thickness
      the model puts 18.6% of Earth's land at 1–2 km (ETOPO1 15.3%), and on its own thickness
      over Earth's plates 14.5% before erosion (12.2% after); generated worlds 8–9%. Generated
      old land has Earth's thickness (38 km, 10th–90th 33–44) and as much of it lifted by
      plumes and superswells; it lacks young land (last reworked under 900 Ma: 20–26% of
      land, Earth 35%) and its plateaus' flanks stand low: 150–600 km from ground over 2.5
      km, crust as thick as Earth's (~40 km) stands 400–670 m, Earth's 760–920, because
      generated plateaus end against cratons (41% of seed 2's flanks) and old cold ground
      where Earth's are ringed by young terranes. Drawn sutures now close oceans since the
      Cambrian (land last reworked 250–540 Ma 2% → 6–11%, the Earth case 14%; L1 19.7 → 17.1).
      Tried and dropped: young continental crust as thick as old (34 → 40 km: everything
      rises, lowlands 28 → 19%, L1 25); terranes accreted on collisions' upper plates as on
      subduction margins (no change). Not yet tried: a subduction that ended recently
      (Earth's one, the Farallon slab, makes the Western US's 1–2 km), endorheic basins
      filling high between ranges (the Tarim, the Great Basin).
      17 December: on Earth's plates the land's error is mostly the crust's thickness. Inland
      of passive margins (> 700 km from the edge, > 1200 km from convergent edges, a third of
      the land) CRUST1.0 has 39–43 km at every age; the model 34–37 where the land was last
      reworked under 1300 Ma (old ground matches). Most regions it leaves low are thin by 4–9
      km (Central Asia 42.7/47.5, Mexico 30.4/36.2, Colombia 31.4/40.1, Anatolia 33.5/38.5).
      But young continental crust at 40 km (as old) takes the Earth case's regional error
      220 → 292 m: the squeeze's volume grows with it (the Tian Shan 3240 m, Tibet above 4 km
      3.1 million km²), and its lowlands fall 26 → 17% (on CRUST1.0 itself the model has 16%:
      Earth's platforms and old rifts stand ~400 m below what their crust holds up, the West
      Siberian gap). Thickness and the lowlands' subsidence go together. Also dropped:
      squeezed crust shared out by excess, not excess^1.5 (generated L1 17.1 → 15.7, but Tibet
      above 4 km 2.15 → 1.33 million km²); subduction ended under every continental transform
      (9–15 a world, Earth's one is the Farallon slab: land last reworked under 60 Ma 8–12%,
      the Earth case 6%; lowlands 27 → 25%, L1 19.4).
      Sea floor (`scripts/earthlike/sea_errmask.py`): per cell 579 m, regional 365 m, bias
      +11. Too deep: swells and plateaus the model lacks (Iceland's, Cape Verde's, Polynesia's,
      Walvis, the Madagascar Ridge, Ontong Java, Lord Howe), the Bengal Fan; too shallow: the
      old basins (the north-west Pacific +660 m over 11 million km², the Nares abyssal plain,
      the Central Indian basin) and the Australian–Antarctic Discordance. Fitting the regional
      residual: plume swells 0.73 of the continents' and superswells 0.27 under the sea take it
      393 → 377 m, with the sediment terms 362; but they raise the sea (all swells at the
      water-loaded 1.45: Earth's land 0.29 → 0.21 of the surface), so the land's heights would
      need refitting with them.
      Back-arcs open over one episode (15 Myr, Earth's last ran 6–25), not their trench's
      whole age: the Earth case's back-arc crust nears CRUST1.0's (the Sea of Okhotsk 20.8 →
      26.6 km, CRUST1.0 28.7; Kamchatka 18.8 → 23.4, 33.4), no longer held at β = 2. Its
      regional error stays 220 m: the Sea of Okhotsk and the Sunda shelf now stand ~+100 m
      where Earth's are −434 and −125. On CRUST1.0's own crust the heights put Earth's
      stretching back-arcs too high as well (Okhotsk +245, the Aegean +66, the East China Sea
      +41, against −434, −327, −325): the heat behind an arc (0.75 of new lithosphere's) and
      the thin crust's 65 m/km (Airy's would be ~150) suit the Andes' back-arc more than a
      stretching one, whose heat is McKenzie's and whose thinning sinks it.
      Proposal 0008 (draft) gathers these into one fit on the finished heights: the crust at
      CRUST1.0's crystalline thickness, basins sunk by their subsidence, erosion that keeps a
      region's heights (its rebound gives back ~87% of what rivers remove, a leak that keeps
      the lowlands low), swells under the sea, and one refit of the land's constants.
      Stage 1 is in: erosion keeps a region's heights (rebound under the range that wore
      down, the sea beside a coast taking its share, deposits sinking by 2.3/3.3). On Earth's
      plates the land's height bands move from the rough heights' L1 3.2 to 4.8, not 11.6;
      regional error 220 m, per cell 336 (332), relief at 1–2 km 468 m. The overlap of land
      above 3 km (0.58) is a gap: misplaced Andes, not erosion's area.
      Colliding continents drag no slab now (tectonics 9): generated collisions close at
      3–6 cm/yr, not 8–10, and their belts stand as Earth's (plateaus 1.9–3.3 km). Generated
      land L1 18.7 (17.6): their stable land sits at 200–500 m (40% of land, Earth 31%), too
      even over 1000 km. Continents' edges are now as ragged as Earth's (34% of
      continental crust within 300 km of its edge; the blobs held 30%): over sixteen worlds
      at 512 the bands' L1 per world 29.6 → 27.4 (se ~2.5), the mean bands' 15.2 → 11.7.
      Worlds differ by their plates (L1 10 to 47) and their sea's level, which their ocean
      floor's age sets (−240 to +130 m); a world's active settings (Earth 30% of land,
      worlds 12–27%) decide most of the rest. Tried and not kept: continents torn across
      divergent edges (their rifts stand ~400 m, not East Africa's 1–2 km; L1 29.6 → 31.6)
      and stage 3 of proposal 0008. Drawn pasts now hold young domes as Earth's does (four
      in 20 Myr: Hangay, the harrats, Kenya, Morocco): L1 per world 27.4 -> 27.2.
      Drainage basins run twice Earth's (five largest 14, 8.5, 6.9, 5.3, 4.4 Mkm² at 512,
      Earth 5.9, 5.7, 3.4, 2.8, 2.3) and only 10% of land is endorheic (the model on Earth's
      ground: 23%): the climate, not the ground. Long-wavelength swells (±300 m) change
      neither. Land at 35–55° gets 651 mm a year observed (GPCP), drying inland to 300; the
      model on Earth's own ground gave 1132, 740 still 2000 km inland, and drawn worlds
      1250, so deserts stay thin coastal strips (23–66% of desert endorheic against Earth's
      79%) and rivers gather whole continents. Storms now fade inland (climate 15): 879 on
      Earth's ground, 984 on drawn worlds, endorheic 9.8% -> 10.8%. What is left, from
      controlled runs on Earth's ground: the model's land winds blow as fast as the sea's
      (observed 850 hPa: 0.5–0.8 of it; the tropical monsoon inflow twice the observed), its
      Ferrel drift is twice the observed and there are no stationary continental highs and
      lows (observed winds alone take 35–55° land to 776 mm); interiors recycle their own
      summer evaporation (Budyko E/P ~0.9, rained back within ~1000 km), amplifying whatever
      arrives three- to fourfold; the subpolar seas get a third of their rain (the polar
      front at 60°N in January, no Icelandic low), so the global budget lands elsewhere.
      Slowing land winds dries the tropical continents, whose rain is tuned to today's
      winds: the winds and the tropical rain have to be retuned together.
5. **Inland mountains** (item 10): proposal 0004 is in (old blocks, inland ranges where
   plate edges push weak ground; the Tian Shan now stands), and Tibet is the squeeze's, on
   Earth's real blocks. It left the Rockies under 500 m, so the next step is plate-edge
   width (deformation as wide as an old flat slab's) and slow collisions (the Alps), then
   plateaus from light or thin blocks; then **river routing** (item 11).
6. **Bloomery all the way** (item 18) is done; lock the flake and run `bloomery check` in full.
Items further down that say "done" are kept as history.

## 18. Bloomery all the way [proposal 0002] — done
Bloomery's opinions, all taken:
- **Specifications**: `.bloomery/specs/` holds 10 areas, 33 features and 334 EARS
  requirements with their design documents, written from the 15 OpenSpec changes and the
  code as it stands (the changes are in git history before commit a743338). Every test is
  tied to requirement IDs (304 Rust tests, 24 Playwright tests) and every requirement has a
  test; every crate is mapped to the features it owns (`requireCrateOwnership`); untied
  tests are denied. OpenSpec, its skills and Node are gone; `CLAUDE.md`, `AGENTS.md` and
  `docs/ADDING_A_LAYER.md` work through `bloomery spec`.
- **The viewer's page**: Playwright tests in `packages/playwright/viewer`, run in Chromium by
  the `viewer:playwright` check (Bloomery's `playwrightTest`) against universe 42 with its
  default world generated. They found textures that never loaded: tiny_http's connection
  pool could leave a new connection unserved behind idle keep-alive ones, so the viewer now
  answers one request per connection with the standard library, and tiny_http is gone.
- **Layout**: `packages/rust/{bins,libs}`, 32 crates by group; the name generator is its own
  crate (`geoforge-names`).
- **Code health**: 96.4, every crate at 87 or more and under the hard limits, baseline
  committed in `.bloomery/code-health-summary.json`.
- **Clippy**: no suppressions, inline or in the config.
- **Dependencies**: each declared once in `[workspace.dependencies]` with
  `default-features = false` and its features named; `noDefaultFeatures` on; no unused ones.
- **Toolchain and formatting**: nixpkgs' `rustc` (no `rust-toolchain.toml`); Bloomery's
  treefmt set (`nix fmt`), rustfmt keeping `rustfmt.toml`'s long lines.
- **Commands**: `bloomery check` is the gate; `just check` and `just test` call it.
- Still to do on a machine with Nix and the network: `nix flake lock` (or `bloomery sync
  --update=nix`), commit `flake.lock`, and run `bloomery check` in full. Only the static
  checks have run here, and the page's tests against a local Chrome rather than the
  check's Nix Chromium.

## 17. A visualization tool
An interactive viewer for a world:
- pan and zoom the layers;
- toggle keys and overlays;
- inspect a cell's values through every layer;
- step through the almanac's days.

## 12e. Compact objects, asteroids, fictional materials, nebulae, galaxy centres — done
(OpenSpec `compact-objects`, `asteroids-and-fictional-materials`, `nebulae-and-galaxy-centres`)
- Done: brown dwarfs (a quarter as many as stars), neutron stars and black holes in the
  starfield, their spins, horizons and feeding told, and their systems open in the viewer;
  belt members with spectral types, meteorite elements, porosity and families; a universe's
  fictional materials (`exotics.toml`) as deposits and markers only; nebulae of five kinds
  where their makers are (the just dead as stars of their own bins); galaxy centres (black
  holes, active nuclei, jets) and globular clusters; nebulae and clusters on the star chart.
- Also done since: belt sizes steepen past a knee (Sol's Kuiper belt has ~10 bodies over
  1000 km, Trojans ~20 over 100 km; `PowerLaw::with_knee`); M dwarfs' bolometric correction
  from nearby stars (they had come out 1–4 magnitudes too faint below ~3200 K).
- Next, in the viewer: a "next habitable system" jump; a body's kind told as icy, ocean or
  rocky (an icy moon now reads "rocky"); nebulae drawn on the star view's backdrop, not only
  listed; the galaxy centre's black hole drawn so it shows against the bulge.
- Next, in the cosmos: globular clusters' and the galaxy centre's stars generated one by
  one; an active nucleus's light in other galaxies' brightness and a quasar's in the sky;
  field core-collapse supernovae outside birth events counted once; fictional materials in
  a system's star or rings; nebulae given an address if they ever gain stored edits (see the
  change's design); the main belt's own knee near 100 km (its largest few are now slightly
  too many).
- Next: the climate items — winds, seasons, monsoons and the rain and temperature misses
  (2, 4, 5, 7): land runs wet (rivers carry 1.6× Earth's water to the sea) and deserts small —
  then the rest of mountains and rivers (10, 11), then speed (15).

## 12d. Temperate defaults, habitable systems, moons and rings — done (OpenSpec `habitable-moons-rings`)
- Done: a climate estimate before generating and habitability grades; default worlds are
  temperate; the viewer circles habitable systems and marks bodies; moons (regular, inner,
  captured, irregular, specks); rings on every giant; zodiacal light on the star chart.
- Next: moons of dwarf planets and belt members; resonant moon chains; narrow ringlets; a
  rocky planet's passing ring; the planet's own rings as an arc in its sky and their shadow;
  a "next habitable system" jump in the viewer.

## 12c. One universe per seed, and the viewer — done (OpenSpec `universe-addresses`)
- Done: addresses for every galaxy, star's system and body, generated from the seed and
  address alone; galaxy models from generated galaxies; default body by rule; universe
  directories (`new --seed/--at`, `focus`, `visit` in the universe); true colour for every
  body (`appearance` view); the viewer (`geoforge-viewer`), zoom universe → galaxy → stars → system →
  body, search, layers on a globe or map, make and generate from the page.
- Next: clouds over the true colour; stars' and galaxies' names searched farther out (an
  index of what has been looked at); the real Earth's true colour from its data; the
  viewer's galaxy view at the stars' own scale (sectors drawn as they come into view).

## 16. Names
Languages and cultures in `geoforge-names`.

## 12. Galaxy sectors and the night sky — done (OpenSpec `galaxy-sectors`)
- A galaxy of components (nucleus, bulge and bar, thin disk by age, arms, thick disk, halo,
  dust) and morphologies (Sa–Sd barred or not, S0, E, dSph, dIrr, starburst); the Milky Way
  from Bland-Hawthorn & Gerhard (2016) and Vallée (2015).
- Stars that live in the galaxy: nested cubes sized by how far their stars are seen, each
  cube generated from its seed, each star with an identity that seeds its system; young
  stars in clusters and associations of 100 M☉ and more; dust clouds where stars form.
- The sky read from them: neighbouring systems see each other; the real Earth's band runs
  through Sagittarius and Cygnus; the Sun's place holds 8,500–9,200 naked-eye stars (9,110
  observed), 18–26 brighter than 1.5 (22) and 320–360 systems within 10 pc (339), with the
  galaxy-integrated IMF (α = 2.6 above 1 M☉). Systems are drawn from every component by mass
  (a quarter of the Milky Way's in its bulge), with a place, a frame and a galaxy seed.
- Edits: `geoforge star add|move|change|remove|cluster`, `stars near|export|import`,
  `constellation add|remove|list` (drawn on the chart), `visit` (a new world at a star).
- Still open: a Gould-Belt-like local excess of young stars around the Sun (the real sky's
  young B stars); proper motions; a faster sky in a crowded core (cut to a brighter limit
  today); generated galaxy-recipe seeds now draw different systems than before (the
  realism tables' s-worlds predate this).

## 12b. Above one galaxy — first part done (OpenSpec `universe-and-figures`)
- Done: a universe of halos and galaxies in nested cubes, clustered, each galaxy with an
  identity; a world's galaxy placed in it (the Sun's is the real one); other galaxies in
  the night sky and its glow, rated by surface brightness; automatic constellations;
  `geoforge universe`, `geoforge constellation auto`.
- Open: visiting another galaxy's stars (a galaxy model scaled to a generated galaxy and
  its sectors, so the zoom runs universe → galaxy → star → planet); superclusters'
  filaments and voids beyond the lognormal field; a world holding more than one system.

## 12c. Sky and almanac refinements [6, 8b]
- A system's local environment: nebulae and supernova remnants (clusters and associations
  come with 12).
- Tides by date, proper motions, the Moon's periodic terms.
- A tidal range map for worlds with moons: the forcing of each moon and the star (mass and
  distance), the semidiurnal and diurnal parts, and the basins' response (resonance, wide
  shelves amplifying it, as the Bay of Fundy and the Severn), giving mean and spring tidal
  range along every coast; then the water level by date in the almanac.

## 10. Mountains [8e] — partly done (OpenSpec `basins-swells-and-dying-rivers`)
- Done: peaks held below a strength limit (9 km × 1/g); basins and swells on old stable
  crust; dynamic lift 1200 m. High ground averages 22% of land (Earth 27% with its ice) but
  varies 8–42% between worlds.
- Arc height and width from slab age and dip, not noise.
- A volcanic gap over a flat slab.
- Some sutures as sag basins rather than belts (the Amazon).
- Island arcs maturing to 2–2.5 km.
- Great escarpments (optional).
- Done (proposal 0004): continents are mosaics of old blocks (the `blocks` product);
  sutures follow block boundaries; a converging edge pushes into the continent and raises
  weak seams and terranes as basement ranges, graded by the push's excess so they fall away
  from the pushing edge (Tian Shan 1356 → 1504 m, ETOPO1 1973). Block edges are drawn in
  a warped space so they wander instead of running straight.
- Next, plate-edge width: on PB2002 plates the Rockies stand at 148 m (observed 2335) and
  the Colorado Plateau 219 (1873): North America's western margin pushes too weakly (~0.2
  against terranes of 0.35), so the Laramide uplift needs deformation as wide as the old
  flat slab's.
- Then plateaus from light or thin blocks: Mongolia 342 m (1620), the Brazilian highlands
  144 (734), southern Africa 58 (1248); land above 1 km is 3.3% of the surface (observed
  7.3%).
- Block strength from real history: the model's interior blocks are old and strong where
  Earth's (the Central Asian belt) are young and weak; the West Siberian plain stands on
  the interior swell (929 m, observed 80) where the real one sank over a rift.
- Coasts (done): the slope keeps to the crust's edge and shelves widen and narrow along
  margins, so bays are shallow shelf seas. Generated continents' outlines are the crust's
  own, which tectonics draws as smooth blobs: fractal coasts now need a ragged crust edge.
- Done: Earth's known case is given Earth's cratons and young terranes as an input
  (`earth_blocks`, coarse outlines), and a collision's plateau is where its push squeezes
  weak ground past its strength, bounded by cratons, which pass the push on: Tibet's
  northern edge 35.5 → 36.3°N (37.4), mean above 4 km 5279 → 4916 m (4750), Tian Shan
  1433 → 1908 (1985). Collisions stop where the lower plate brings ocean floor (the
  Makran).
- Next for collisions: Iran stands at 2.6 km (1.3) on PB2002's fast Arabia; the Tarim
  sits near sea level (1.2 km); rivers wear the plateau's rim back a cell; boundary
  segments are split by kind, not by crust, so a mostly-oceanic boundary with a short
  collision (Taiwan) subducts along all of it.

## 11. Rivers and lakes — partly done (OpenSpec `basins-swells-and-dying-rivers`)
- Done: basins near Earth's sizes (the five largest drain 19% of land, Earth 14%; was 28%);
  dry basins close where their rivers die out (16.5% of land endorheic, Earth 18%; was 7%);
  Earth's reference for large rivers corrected to 16.
- Too many large rivers remain (21–39 over 10 000 m³/s on five worlds at 512): the climate
  gives land too much of the rain (item 7).
- Breach the lowest pass instead of filling.
- The wetland rule keys on discharge, so every big-river cell is wetland.
- The Great Basin drains to the sea.
- On Earth's own map (20 km ETOPO1) gorges block big rivers: the Congo carries 3 000–3 700
  m³/s (observed 41 000) and the Yangtze 2 500–3 000 (30 000) even on observed rain; the
  Nile 6 500–7 700 (2 800) and the Ob far too much.

## 14. Other worlds — done but for giants' storms (OpenSpec `systems-and-worlds`, `other-worlds-2`)
Done: brown dwarfs (a fifth of systems, cooling, M/L/T/Y); planets of wide companions;
thermal-tide rotation of locked worlds, thick air included (Venus's 117-day day, backward
half the time); binary evolution of close pairs (stable transfer, common envelope, mergers);
a companion's light on the other star's planets; ice shells (Europa-like and Ganymede-like
generators); locked oceans that superrotate and carry heat to the night side; fast spinners
without an ice cliff or rain lines at their fronts, and a stack of gyres per basin, one pair
per jet; giants' polar cyclones and hexagons; Titan's methane cycle (rivers, ~1% lakes near
the poles) and a dunes view for any world with rivers. Open:
- Storms that drift by date (a dated view of the bands).
- Titan's dune belt reaches ±50°, not ±30°: the climate gives no methane rain, so the dunes
  view sees only its lakes and rivers; Titan's pole-to-equator contrast is 12 K, not 3.
- Titan's seas lie in both hemispheres equally (the orbit's asymmetry is not modelled), and
  its rain does not follow the seasons.
- Binary evolution: a second transfer (cataclysmic variables, type Ia supernovae), donors of
  8 M☉ or more, and contact binaries are not modelled; the sky's stars still live as if
  alone.
- Mars's and Venus's dunes (sand from older water and wind abrasion).

## 1. Earth A/B in Rust, every layer against a real baseline [8f] — command done
Done: `geoforge compare REAL MODEL… --probe … --source …` writes the page. Every product
the real world holds as observed (authored) data gets a section: the observed map, then each
model's, one renderer and key; bias, RMSE and pattern correlation for quantities, direction
agreement and speed ratio for winds and currents, class agreement and shares for biomes and
Köppen (read from the observed climate); values at named stations, ranges and current boxes;
the numbers embedded as JSON. A model's copy of an observed input is skipped. `ab.sh` calls
it; `ab_page.py` is gone. Python stays only to turn observed files into world layers.

Still needed, each an observed layer for the real world (sources in `REFERENCE_DATA.md`):
- biomes (RESOLVE Ecoregions 2017), which the command already compares once imported;
- ocean currents (OSCAR);
- sea ice, as a product or view the real world can hold (NSIDC);
- hazards (IBTrACS cyclones, USGS quakes, Smithsonian volcanoes);
- the sky (HYG and the JPL ephemeris);
- rivers drawn against Natural Earth or HydroRIVERS, and the discharges at the mouths, which
  `check.py` still prints;
- the observed Köppen map itself (Beck et al.), beside the one read from observed climate.

## 2. Winds that feel the terrain [8e] — first step done
Done: the surface winds are a layer of stable air up to 3.5 km above sea level, thinning
over higher ground. A Helmholtz projection (`atmosphere/flow.rs`, `Keep::FlatLayer`) sends
the air round ranges and through gaps, keeping the rising and sinking the cells and monsoons
set over flat ground. The highs' rising and sinking in the moisture model is read from the
flat-ground winds. On the real-Earth chain, January direction agreement with ERA-Interim
went from 78% to 80% of the ocean and from 72% to 75% of land below 1.5 km.

Cost on the climate suite (now gaps with causes): Mongolia gets no rain and runs 4 °C warm,
the Pampas dry out, the Great Plains are drenched, the central Sahara gets rain (not yet
traced).

Still needed:
- an East Asian summer monsoon in the winds: July winds over China are easterly, so the
  turned westerlies dry the interior;
- surface friction over land, which slows the wind and turns it toward low pressure;
- lee troughs and cold-air damming;
- wind direction checked by region in `geoforge compare` (item 1).

## 3. Ocean currents that conserve mass [7] — done
- The gyres are drawn from the Sverdrup streamfunction on the cells' corners, with ψ = 0 on
  every corner touching land (`flow::from_streamfunction`): exactly divergence-free, nothing
  through a coast, and their east–west legs back.
- The jets (coastal, separating, overturning) are projected so none runs into a coast; only
  the overturning's sinking stays.
- The wind drift is the Ekman layer and keeps its divergence: water it piles against a coast
  sinks there, water it draws off one wells up.

On the real-Earth chain the SST error fell from 2.55 to 2.47 °C, the Kuroshio runs north
again (0.26 m/s), and the Labrador Sea is cold (−3 °C). Costs, now gaps: the Canary Current
runs 6 °C cold, the Bering Sea stays open, the central Arctic opens in summer.

Still needed:
- a test that the flow through the Drake Passage and Indonesia is continuous (ψ is 0 on every
  coast, so no gyre transport passes between continents; the circumpolar current is drift);
- the flip that stops the western boundary current past its separation breaks the gyre's
  closure locally: draw it into ψ instead.

## 4. A seasonal climate [8e] — temperature done
Done: the warmest and coldest months are computed apart (`climate::summer_winter`). Each
half-year's continentality comes from that season's winds; sea air reaches three quarters as
far inland in summer as in winter; a sea frozen in a season is barely maritime in it (the
frozen-sea effect, for land; the sea's own air keeps the open-water reckoning the sea-ice
view is set on); and a high-latitude interior gets the winter high's cold on top.

On observed winds (the A/B page), against the earlier climate:
- land temperature error 3.84 → 3.67 °C, range correlation 0.78 → 0.81, Köppen 36.5% →
  38.4% of land in full class, 62.4% → 63.5% by group;
- the range north of 50°N is within 1 °C (it was 6 °C short at 60–80°N);
- Moscow 5.5 °C (observed 5.4, was 2.7), Yakutsk −7.9 °C with a 50 °C range (observed −8.7
  and 57; was −5.3 and 46), Utqiagvik −9.7 °C (observed −11).

On the model's own winds the climate suite went 190 → 185: its January winds bring little
Atlantic air to Moscow and its July winds bring sea air into the Sahara.

Still needed:
- sea ice stored as a product and read back by the climate, not a view set on its numbers;
- surface inversions in basins (Yakutsk, Verkhoyansk, Fairbanks);
- Siberia's dry winters (Dw where Df belongs);
- the Southern Hemisphere's continental ranges, 5–11 °C too wide at 20–50°S (Australia,
  southern Africa, Argentina; before this change too);
- Greenland's top, whose range is 51 °C on observed winds (observed 27).
- Dry subtropical land is cold: Riyadh 19.9 °C on the model's winds, 22.3 on observed winds
  (observed 26.5), Tehran 9.0 / 11.6 (18.5); on observed temperature and rain the
  derived layers get Riyadh right, so it is the climate's own temperature.
- Tropical highlands' seasons are too wide: the Brazilian highlands swing 14 °C (observed
  4), the Altiplano 19 (6). The Cerrado leaves the tropical classes for it (a known gap in
  `known_cases::earth_climate`).
- Lima 28 °C on the model's winds (observed 19): no stratus deck, a weak Humboldt current.
- Reykjavik −4.6 °C on the model's winds (1.8 on observed winds, observed 4.7): too little
  Atlantic air reaches it.

## 5. Monsoons and storm tracks [8e]
- Done: the monsoon's pull follows a smooth heat low (three box blurs, close to a Gaussian,
  and a pull that eases off instead of a hard cap), so its winds no longer come in rectangles
  with straight edges; the summer inflow and winter outflow blend across the equator instead
  of meeting at a seam; an equinox or a locked world has no monsoon.
- The divergence the winds carry is 2.5–3× ERA's at 850 hPa and correlates only 0.3–0.5
  with it; the monsoon inflow converges into the desert heat lows. Fix this before the
  climate takes moisture convergence from the winds (item 7).
- The winter storm track: on observed winds the climate gives Phoenix 233 mm, the Great Basin
  436 and Tehran 339 (GPCP 344, 314, 446); on the model's winds 468, 626 and 548. The
  model's January winds over the dry subtropical land are 5 m/s westerlies where ERA has
  1 m/s or calm, carrying Pacific and Mediterranean air inland.
- Slowing the wind over land by 40% for friction cut rain over every interior (the Congo
  turned savanna, Alice Springs got 55 mm) and turning it 15° toward low pressure moved the
  directions off ERA's: the moisture transport is set on frictionless winds, so friction
  needs the moisture model retuned with it.
- Raising the monsoon pull's ceiling from 1 to 2.5 strengthened the July winds over the
  Arabian Sea (+5.8 m/s at 15°N 65°E) but not into westerlies at 8°N 55°E, overdid the Sahel
  (+10 m/s) and lowered the rain correlation (0.59 → 0.57): the jet needs the
  cross-equatorial flow turned east and held against the East African highlands, not a
  stronger pull.
- No Somali jet: in July ERA has 16–18 m/s westerlies over the Arabian Sea (8°N 55°E,
  15°N 65°E), the model 0.5–3; its July winds over southern China are easterly (−7.5 m/s,
  ERA +2 from the south). Arabia gets 732 mm at Riyadh on the model's winds (513 on observed
  winds, GPCP 124), and the Sahel 960 mm at 12–16°N (550 on observed winds, GPCP 550).

## 6. An almanac for a place, with droughts [8d] — done
- `geoforge almanac`: a year day by day at a place (sunrise and sunset, moons, weather,
  events), its months' rain, SPI-3 and soil water; `place` reports drought frequency.
- Slow rain anomalies (regional AR(1) plus an ENSO-like cycle) in all daily weather.
- Still needed: SPI-6/12, drought onset and end, eclipses and meteor showers in the
  almanac, a printable month page, and a faster drought record (20 years of daily weather
  take ~8 s on a 1024-wide Earth).
- The ENSO-like cycle comes from the widest equatorial sea, measured along the equator
  (real Earth: the Pacific, 18,000 km from 118°E to 80°W): its two periods are Earth's
  (2.5–5 and 4–7 years, drawn) scaled by that width, the delayed oscillator's basin-crossing
  time; it weakens below 12,000 km and is gone under 4,000 km or with no shore on the
  equator. Its warm phase wets the basin's east end and coast and dries its west end and
  the lands beyond either end (on Earth: Guayaquil wetter; Jakarta, Darwin and Manaus
  drier); elsewhere the sign stays a seeded pattern. Still to do: the far teleconnections
  (southern Africa, India's monsoon, the Horn of Africa) from the circulation rather than
  seeded, and the cycle's amplitude from the basin's thermocline tilt.
- Soil water by day — done: a 150 mm bucket with a snowpack (3 mm/°C/day melt) runs in the
  daily weather, started from two normal years; each day, the almanac, `weather`, `place`
  (as the window starts) and the report's weather tables give it, and the drought months
  read it. Finding: Moscow lies under 300 mm of snow water at the March equinox (580 in a
  snowy year), where 35 cm of late-winter snow (Climate of Moscow) is about 100 mm; the
  climate puts too much of Moscow's rain in winter (Jan–Mar 235 mm in that year, observed
  136) and too little in summer.

## 6b. Time types — done
- `geoforge-core::time`: `Instant` and `Span` in SI seconds; a world's `Clock` (its mean
  solar day and its year, constants); a `Calendar` trait with `Twelfths`, `Lunar` (a moon's
  lunations from the ephemeris's new moons) and `Custom` (a world's `calendar.json`: named
  months of whole days, a week, an era). Dates are whole days from the epoch, each in the
  year and month it begins in, so calendar years differ by a day (leap years) while the
  clock's year stays one orbit. OpenSpec change `time-and-calendars`.
- `geoforge almanac --calendar world|twelfths|lunar|lunar:<moon>`; the report dates
  fictional worlds' weather in their own calendar. Drought statistics stay on twelfths.
- Still to do (tasks 3.x of the change): weather, storms, sky and the ephemeris take
  `Instant` instead of Earth days, and commands take dates in a calendar.

## 7. Rain and temperature misses [8e, 8l, V2_REALISM]
- Done (OpenSpec `soil-water-and-bulk-evaporation`): land evaporates its soil water
  (Budyko), the sea by the bulk formula; storm-track eddies at 8 × 10⁵ m²/s; the column's
  capacity on 60% of the ground's swing; sinking air over land exports its vapour. Rain
  pattern correlation 0.59 → 0.68 on the model's winds, Köppen by group 61% → 68%; Siberia,
  Moscow and the Urals get their rain.
- Next, the largest gain in sight: **moisture flux convergence**. On observed winds it lifts
  the land's rain correlation 0.65 → 0.74 and the sea's 0.63 → 0.75; on the model's winds it
  drowns Arabia, because the circulation's divergence is 2.5–3× ERA's and converges into the
  desert heat lows (item 5). Fix the circulation's divergence first.
- The land gets too much of the rain (Earth A/B land 1070 mm, observed 860; generated
  worlds 1090 vs 780): the subtropical sea's column is 20–30% too moist, so the sea
  evaporates too little (the missing convergence again).
- No Walker circulation: the East African highlands (Nairobi 5200 mm, observed 840) and the
  Arabian Sea rise where Earth's air sinks.
- The western interior and Great Plains on the model's winds (the Rockies 1170 mm, observed
  410; Dodge City 1690 at one degree, observed 560).
- London: no rain shadow. Lima: no stratus deck, 7 °C warm.
- The Ob drains far too much (109 000 m³/s on the model's climate, observed 12 500): West
  Siberia is now wet, and its basin takes in too much.
- Antarctic plateau ~17 °C warm, with double the seasonal range.

## 8. Ocean leftovers [8e]
- No Indonesian Throughflow or Leeuwin Current: the seas off western Australia and the
  Timor Sea upwell.
- The Brazil Current runs ~3 °C warm; the Kuroshio is slightly warm.
- Upwelling that comes in one season (Somalia, Oman) cannot show in an annual anomaly.
- Cyclones ignore wind shear, so the South Atlantic gets them.
- On the model's winds the SST pattern correlates 0.49 with observed (0.97 on observed
  winds): the Canary current runs −5.6 K (observed −3.0).

## 9. Bugs seen on Thumi — done
- The straight-edged wedge in the ocean-floor age map was a plate with no ridge, aged from
  its own edges and jumping against its neighbours; its floor now carries on from the aged
  floor beside it (20 km/Myr half rate inward), and ages past 180 Ma are capped rather than
  restarted. The edges left are plate boundaries, where real ages jump too.
- The cyclone map's blocks were the 2° storm grid read cell by cell; it is now read between
  cell centres.

## 13. Star systems [5] — done (OpenSpec `systems-and-worlds`)
- Kepler-like compact chains (period ratios log-normal about 1.8, peas in a pod); packed
  giants that scatter by Petrovich's criterion, merging close in and ejecting far out
  (Safronov number); hot Jupiters by high-eccentricity migration, lonely.
- A rocky world's tilt wanders unless a big moon steadies it.
- Trojans where no heavier giant clears them.

## 15. Speed: a lite generator
Once the accurate model is settled, any of:
- lighter algorithms;
- smaller grids (generation time grows ~4× per doubling of width: 2.8 s at 256, 4.2 s at
  512, 11 s at 1024, 41 s at 2048 on Thumi);
- models trained on the accurate generator's output.

Also:
- cache the ground and views so commands start in under a second;
- caps for derived views.

Resolution consistency is tested (`a_seed_is_the_same_world_at_any_resolution`): on
Thumi, land and sea at 256, 512 and 1024 agree with 2048 on 95%, 97% and 98% of cells.
