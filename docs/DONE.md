# The queue's record

What the working queue held until 22 December 2026, item by item: what was done, what each
change measured and what it left open. Kept for its numbers and reasons; nothing here is
scheduled. What comes next is in `TODO.md`, which carries over the open items still wanted.
"Item N" in the realism notes and proposals means the numbers below.

## 2 January 2027: animals of the cold seas

- **Every broad sea has animals.** Few kinds bore a sea whose coldest month is under -4 °C, and only lands with too few kinds were given more. Six kinds
  of the ice come in (beluga, narwhal, ringed seal, leopard seal, polar cod, snow petrel), whales and orcas go as far into the cold as they do on Earth
  and round the whole of it, and a broad sea with too few kinds gets more, as a land does (`at_least_at_sea`).
- **In made worlds** the sea without any animal falls from 22%, 6% and 8% to none or next to it (seeds 42, 7 and 1066). Of land's animals only the salmon,
  which live in both, have moved.
- **On Earth**, 14 kinds at ten places at sea: 83% of the places they live in are reached, and they keep out of 97% of the others.

![How many kinds live in each part of the sea, before and after](images/cold-seas.png)

## 2 January 2027: ancestry, apart from culture

- **Newcomers marry those they find** as they spread (`JOIN_KM`, 100, in `geoforge_people::spread`), so a culture can speak as its founders did and
  descend mostly from others. Each culture's row tells its forebears by family, with where each set out from (`descent`), and a place tells those of
  everyone who lives there (`geoforge_folk`). A new map, `ancestry`, and a line at every place. Other kinds of people do not mix.
- **Against genes**: first farmers' descent is 95% in Sardinia and 91% in Spain (some 90%), hunters' 17% in Japan (15%) and 20% in Natal (14%). The
  pace was tuned to those four. Three others are gaps: southern Mozambique 9% (2%), the Baltic without farmers (30%), southern India 2% (a quarter or more).
- **In made worlds**: a third of seed 42's descent is from others than the founders of people's cultures, and 111 of its 484 cultures descend mostly from
  others, such as herders in cold country who descend from its hunters. In seeds 7 and 1066 it is 1%: farmers came to lands where nobody lived.
- **Left out**: neighbours do not go on mixing once they have settled, beyond those who live near a border.

## 2 January 2027: ways of life

- **Every culture has a way of life**: one of thirteen, such as field lords, hill clans or nomads, told from how it lives and the land most of it lives
  on (`geoforge_folk::ways`), or any name that a universe's file of peoples or a hand gives it (`way` on the culture's row). A new map, `ways`, and the
  biome most of a people live in beside it at every place. Nothing is stored, so worlds already made have it.
- **Against 122 peoples of about 1500**: 62 of the 80 the limits were set on are told right, and 28 of 42 written down afterwards (farmers 11 of 22,
  herders and hunters 17 of 20). Steep coasts are told as mariners' where hill clans lived.
- **In made worlds**: seed 42 is field lords (29% of peopled land, 69% of people) and nomads (42%, 1%); seeds 7 and 1066 have all thirteen.

## 2 January 2027: peoples and kingdoms shape each other

- **Borders settle where peoples meet** (`[params.states] tongues_km`, 200), as they do on rivers and heights. Within 100 km of where a state's reach
  ends, entering another culture's land counts as 200 km of road. On Earth's peoples of 1500 state borders along a culture border rise from 16% to
  33%, and in seeds 42, 7 and 1066 from 10% to 44%, 39% and 44%. The states are as many and as great as before.
- **The 300 km by which strangers are further to rule stays.** At 600 the thirty greatest states of 1500 hold 65% of all people (really some 81) and at
  1,000 the ten greatest 39% (63), so a stronger pull would break the empires up. At 300 the greatest people of a state is 76% of it on average; in 1990
  it was 65% (Fearon 2003).
- **Sister cultures**: a border between two kingdoms or empires that stands on a great river or among heights, with a fifth of a people or more on each
  side, makes two cultures of it: 3 in seed 42, 5 in 7, none in 1066. A new crate, `folk`, works them out; nothing is stored.
- **Minorities**: what share of a place's people are of each culture and each faith, by who lives within 100 km. Some 10 to 13% of people live among
  others. A new map, `mixing`, and two lines at every place in the viewer. How far people settle (e times fewer every 30 km) is a guess: no
  record of 1500 was found to hold it against.

## 2 January 2027: mountain passes

- **A new layer, `passes`**: the easiest ways over high ground, each with a name, its height and climb, the two valleys it joins, what can be
  taken over it (carts, pack beasts, or only people on foot) and the months snow closes it. They are drawn, listed, pinned and edited as forts are.
- **High divides near a pass are closed but for it.** Before, steep ground was only dearer to cross, so roads and borders went over anywhere.
- **"Mountain pass" towns and "pass" forts now stand at real passes.** Before, any steep road counted. Two states that meet at a pass may fort it, road or no road.
- **Made again, seeds 42, 7 and 1066** have 724, 2534 and 1412 passes; 99.6, 97.1 and 98.1% of their towns stand where they did, and town people are 0.6, 4.0 and
  1.2% fewer. States go from 166, 369 and 236 to 167, 322 and 239. Towns at passes go from 96, 569 and 87 to 1, 49 and 9, and forts from 82, 197 and 102 to 19, 78 and 76.
- Pins in the viewer stood a little off their places towards the edge of a flat map; now they do not.
- **Few passes carry a road** (7, 42 and 21), as most mountains of made worlds are empty country.

## 2 January 2027: human peoples by default

- **A world's own peoples are all human.** The naming styles made for the small folk of stories (silvan, delver, harsh, hissing) are no longer
  dealt to peoples; they stay there to be asked for by name.
- **Other kinds of people are added by files** in a universe's `peoples` folder ([PEOPLES.md](PEOPLES.md)), as animals are. A kind says how many
  homelands it has, what it is named like, which ground is its own, how many that ground feeds, and how it lives. It holds its own land and leaves
  most of the rest. A culture's row says its `kind`, which daughters keep; a human one says none.
- **Made again, seeds 42, 7 and 1066 change only in names.** Borders, people, states, faiths and the places of towns are the same, number for number.
  In 42, 88 of 484 cultures had such a style before, in 7 70 of 669, in 1066 35 of 340; most others sound different too, since styles are dealt anew.
- **Tried with dwarves, elves and orcs in seed 42**: 48, 30 and 55 cultures of them beside 401 human ones.

## 2 January 2027: herders' summer and winter

- **Herding peoples have summer and winter grazing**, as migrating animals have: a new view, `herding`, worked out from who lives where and the
  climate. They go where part of their people's country within 300 km grazes better for half the year, by more than the way costs,
  40 km off or more, and for summer only where it is no warmer or where the rains are. On three made worlds some 88% of journeys go uphill or poleward for summer.
- Of 17 of Earth's herding peoples, 14 would go the way they went: up the Zagros, the Taurus and the Alps for summer, north over the
  Kazakh steppe. Off: the Niger's inland delta and the Nuer, who follow floods the model has not, and the Sami, whose coast it has too cold.
- **Each herders' camp has a summer site and a winter site** on local maps, by one name on the maps of both; a camp is told when
  its people are there and where they are the rest of the year, and is drawn as a tent, orange for summer and blue for winter. Where
  the country is alike for far round, the two sites are 8 to 40 km apart, the higher for summer. Towns stay, and hunters' camps do too.
- Nothing stored changes, so it shows on worlds already made. It takes 2 s of a world at 2048×1024.

![Where herders are in summer and in winter, on two made worlds](images/herders-seasons.png)

![A herders' country on a local map](images/herders-camps.png)

![The view in the viewer](images/herders-viewer.png)

## 1 January 2027: animals

- **150 Earthlike kinds of animal, and where each lives**, a layer of their own. Each begins somewhere and spreads over ground that suits
  it until the sea, barren ground or a rival stops it, so two lands with one climate have different animals. People drive them out where there are too many.
- Of 47 kinds looked for at 29 places on Earth, 87.6% of the places they lived are reached and they keep out of 95.2% of the others; climate alone keeps
  out of 60%.
- **Every kind is data**, in files anyone can add to, change or leave out in a universe's `creatures` folder (`CREATURES.md`). Each says how far it
  travels: it stays, holds a territory, wanders or migrates.
- **One view in the viewer**: choose an animal from a drop-down searched by name or sort, or click a place for a drop-down of those that live there. Ranges are painted too.
- It takes about 3 s of a world at 2048×1024.

![Earth's animals and a made world's](images/animals.png)

![The animals view: a place and who lives there](images/animals-viewer-place.png)

![The wolf picked, and the hunters listed](images/animals-viewer-list.png)

## 31 December 2026: names for gulfs, deserts, plains and forests

- **Gulfs, deserts, plains and forests are found and named** with the seas, lands and ranges, on the same map and in the viewer.
  A gulf is ocean with land most of the way round; plains are level land that is neither desert nor forest, or whose woods are cleared.
- Of Earth's well-known ones, looked for at a place in each: 8 of 11 gulfs, 7 of 13 plains and 9 of 12 forests stand on their own.
  Of 19 deserts 10 are found, 3 on their own: nine lie where the model's climate has no desert (the Gobi, Patagonia, the Great Basin)
  and neighbours run together (Arabia's, the Kalahari and Namib).
- Names given before stay as they were: the new kinds are named last. Making them adds about a second to a world. Features 2.
- Seed 42 has 12 gulfs, 9 deserts, 20 plains and 28 forests.

![Seed 42's gulfs, deserts, plains and forests](images/names-for-open-country.png)

## 31 December 2026: eclipses and meteor showers in the almanac

- **The almanac tells each day's eclipses and meteor showers** as the place sees them: how much of the star is covered, or how
  many meteors an hour, and at what hour, if the sky is clear.
- The real Earth has nine known showers, each within a day and a half of its peak in 2026. Other worlds draw their own, more of
  them the more dust their system has.
- Not to the minute: the Moon follows its mean orbit, so the total eclipse of 12 August 2026 comes 1.8 hours early and its
  track lies east of the real one. Longitudes count from midnight at the spring equinox, not from Greenwich's clock.
- No stored world changes, and the almanac takes no longer.

![The eclipse of 12 August 2026, and a year's meteor showers](images/eclipses-and-meteor-showers.png)

## 31 December 2026: warm water between oceans

- **A wide ocean's warm western water now leaves through tropical straits**, and runs poleward along the next ocean's eastern
  shore, where nothing cold then wells up: the Indonesian Throughflow and the Leeuwin Current. Circulation 21.
- The sea off Western Australia is 0.2 °C warm for its latitude (observed 0.5; it was 2.4 °C cold), the Timor Sea 0.5
  (1.6; −1.3) and the equator south-west of Sumatra 1.3 (1.2; −0.8). Over all seas to 60° the correlation with ERSST goes from 0.48 to 0.50.
- Lost: central Australia gets a tenth more rain and tips from desert to savanna's dry edge, and Riyadh falls from 50 to 49 mm,
  just under its range. Nairobi's rain falls from 2356 to 1925 mm (observed 870), and with it the Nile's: its delta feeds 37 people a
  km² (41), just short. All three are known gaps. England now feeds its people.
- Few generated worlds have such straits: seeds 42, 7 and 1066 change little.

![The seas round Australia before, now, and as measured](images/warm-water-between-oceans.png)

## 31 December 2026: a map of the tides

- **How far the sea rises at the springs** is a new view, `tides`, on the Oceans page: Laplace's tidal equations stepped over the
  world's own sea floor under its own moons and star (crate `geoforge-tides`), so shelves and gulfs have the high tides and
  shut seas almost none.
- At 57 real ports 86% come within a factor of two, with a correlation of 0.89; the mean is 2.67 m, 3.22 seen.
- Worked out when asked for, about 10 seconds; no stored world changes. Beyond 75° from the equator it is filled in from the seas nearer.
- Seed 42's moon pulls a fifth as hard as ours, so its tides are mostly under half a metre.

![Tides of Earth and of seed 42](images/tides.png)

## 31 December 2026: islands off hilly coasts

- **Shelves keep the hills of the country they drowned**, so hilly coasts have islands off them. Seed 42 has 150 islands of
  2,000 km² or more, 85 before; Earth 162. Elevation 37.

![A coast of seed 42 before and after, and Britain](images/islands-off-hilly-coasts.png)

## 31 December 2026: low ground as rough as Earth's

- **Ground below 2 km was a quarter to two fifths smoother than Earth's** and now matches it within about a quarter in every
  band (`V2_REALISM.md`). Elevation 36.
- Trenches are no fault of depth: averaged over half a degree the model's are deeper than Earth's. They lie elsewhere.
- Seed 42 made again has other rivers and lakes (471 lakes, 286 before; its largest basin 7.5 million km², 12.1) and 5% more people.

![Low ground before and after, and Earth's](images/rougher-low-ground.png)

## 31 December 2026: local maps changed by hand

- **A local map opened from the viewer can be changed**: places, castles and abbeys added, renamed, moved, changed in kind
  and people, or taken away; ground painted; roads and lanes drawn, and ways kept off. Fields, woods, lanes and markets are
  worked out again round what is set down. Changes are undone until saved, and taken back a map at a time after.
- They are kept in `edits/local.json` of the world's body, by where on the globe they lie, so every map of that ground, the
  command's files too, tells the same. New crate `geoforge-local-marks`.
- The world's own towns, forts, holy places and giant deposits are changed on the world's map, in Paint.
- Castles nobody set down still seek roads and crossings, so one may stand elsewhere once a road is drawn.

![Changing a local map, and the map saved](images/changing-a-local-map.png)

## 31 December 2026: local maps that match

- **Maps that overlap show the same ground** across a whole degree of latitude too, where each degree had cells of its own width.
  Two maps of seed 42's farmland, centred at 2.4° and 2.6°, gave 23% of the ground another use and laid 31% of the roads'
  points over 0.5 km apart; now under 1% differs and the roads are the same. Cells now keep one width over a belt of
  latitudes, 25° wide at the equator and 1.7° at 60°, and are within 3% of square. Maps either side of a belt's edge still differ as before.
- **Ways turn by sixteenths** of a circle, not eighths, so they run straighter.
- **Warmth is told for the ground before rivers cut it**, as biomes and rivers already took it, and falls with height by the
  world's own air and gravity rather than Earth's 6.5 °C a kilometre.
- Local maps of a world already made change a little: places may shift by a few hundred metres, and some roads run another way.
- **Deposits**: a fifth rule for sulfur, gypsum in oil country, took its scores from 0.53 to 0.55 and from 0.58 to 0.63, less than the lists
  can tell from luck, and was left out.

![Two maps that overlap, before and after](images/overlapping-maps.png)

## 31 December 2026: a quick look at a world

- **`geoforge new --quick`** makes a world 512 cells wide with its climate on a 3° grid (1°): seed 42 in 15 to 25 s, the full one
  in 3 min 23 s. The climate took 39 s however small the world was; now 8 s.
- **It is the same land and climate.** Averaged down to 512 cells, seed 42's full world has the same land and sea on 98% of cells and the same biome
  on 84%; temperatures are 1.0 °C apart and rain correlates at 0.97. With the climate at 1° the small world has 98%, 85%, 0.9 °C and 0.98.
- **Its peoples and towns are its own.** They grow from chances drawn cell by cell: near only 5 of the full world's 20 greatest cities
  is one of the quick world's 60 greatest.
- At 1024 cells, 2° (38 s, 86 before) gives 99%, 86%, 0.7 °C and 0.98.

![Seed 42, quick and full](images/quick-and-full.png)

## 31 December 2026: quicker worlds and local maps

- **A local map in the snow took 399 seconds** and now takes 18: each river cell searched the whole world for every
  source of its placers. One search from all bare ground serves the whole map. Farmland takes 22 seconds (24).
- **A whole world at 2048×1024 takes 3 min 23 s** on four cores (4 min 43 s): geology 27 s (60), erosion 35 (58), peoples 32 (53).
  The past's events, the blurs, the crust and the routes of rivers are worked out on all cores, a terrane's seed grows on what
  the last ones left instead of starting over, and farmers no longer retry poor land until its harvest is worth it.
- **Every file comes out the same**, byte for byte, for seed 42 and for both maps; no generator's version changes.
- Left: climate, 40 s, already runs on all cores.

![Seconds for each layer, before and after](images/quicker-worlds.png)

## 31 December 2026: herders and hunters keep their lands

- **Farmers took ground where crops hardly grow**, since grazing and wild food counted towards what they need. They now pass through
  country with under a quarter of good ground's harvest and leave it to those who hold it. The quarter was fitted to 64 places.
- **Herds do not cross the sea**: Asia's herders had Alaska.
- **On Earth** 42 of 64 places are lived in as they were in 1500 (37 before): herders 7 of 13 (1), hunters 7 of 17 (3), farmers 28 of 34
  (33). Farmers hold half the peopled land (80%). Farming comes to places when it did before; 414 million people (444).
- **Seed 42**: farmers hold 45% of peopled land (80% before), herders 42% (19% before), hunters 13% (1% before). Of its people herders are 0.7%.
- Tried and left out: counting mounted herders for more than their number, which lost as many farmed places as it won steppe.
- `earth_towns` is now the mean of four draws of luck, as `earth_states` is: one draw has 8 to 14 cities of 40,000.

![Who farms, herds and hunts, before and after](images/farmers-herders-hunters.png)

## 31 December 2026: cities by luck, and towns at passes

- **Europe gets 98 cities** of 10,000 people and more (95 in 1500; 57 before), 34 of 20,000 (43; 23) and 10 of 40,000 (18; 10). Towns alike in
  place had come out too alike in size. Which town a region looks to, and how each fares, now vary more, fitted to those counts on three
  seeds; nothing was held out. Towns hold 11.3% of all people (some 10%; 9.1% before).
- **Towns at the feet of mountain passes** grow by three tenths, a judgement, and are told so: where a road among the busiest tenth climbs
  300 m over ground of 400 m of relief. Earth has 406 of 5845, seed 42 has 48 of 6350.
- **Seed 42** has 6350 towns (5167 before), 1001 of them of 10,000 and more (789); 52 million live in them (42).
- Still a gap: England's towns, 16 of some 50, as a cell at half a degree is wider than a market's reach.

![Europe's cities before and after](images/cities-and-passes.png)

## 31 December 2026: rivers fed by the seasons

- **Runoff by the month.** It came from the year's rain and mean warmth (Budyko's curve), so Siberia, below freezing on the
  whole, shed all it got, and winter rain and monsoons counted for no more than an even drizzle. Now each month's rain wets the soil or
  lies as snow till the thaw, the air dries the soil, and wet soil sheds more (`geoforge_physics::runoff`, after Bergström's HBV).
- **On 31 real basins**, given their real rain and warmth (GPCP, ERA-Interim), the typical error of the yield fell from 2.2 to 1.8 times.
  The Lena goes from twice to 0.8 of the real, the Tigris and Euphrates from a hundredth to a fifth. No better: the Elbe and Dnieper, 3 times.
- **On the model's own rain** (`earth_rivers`, new) the typical error of 24 great rivers falls from 4.1 to 3.7 times. The rest is the rain's:
  the Ganges plain gets a fifth of its own, the Indus a quarter.
- **Seed 42** sends a third less water to the sea (12,400 km³ a year, 18,800); 54 rivers pass 1000 m³/s, 69 before.
- Titan keeps the year's totals. Local maps' streams run by the seasons too.

## 31 December 2026: names for rivers, seas and ranges (proposal 0019)

- **A layer of its own after the states**, `features`: oceans, seas, continents, islands, mountains, lakes and great
  rivers, each named by the people with the most living by it. Nothing else in a world changes.
- **On Earth's map** 17 of 31 well-known seas, 11 of 15 lands and 23 of 30 ranges stand alone (known cases). Water runs together where
  the way out is broad: the Arabian Sea and Bengal's with the Indian Ocean, Okhotsk to the Philippines in one, the Black Sea with the
  Caspian. Asia keeps Europe, India and Arabia; the Himalaya its neighbours to the north; the Western Ghats are not found.
- **Seed 42** gets 4 oceans, 29 seas, 7 continents, 35 islands, 71 ranges, 167 lakes and 503 rivers in 5 seconds. Nobody lives by six.
- **In the viewer** they are written over any map, more of them from nearer, and the place box finds them. They are renamed, moved and
  set down in Paint. Local maps call a great river by its name on the world's map.
- Not done, as planned at first: styles with parts of their own for seas and ranges, since a people's kept style would change and make
  every world's peoples out of date.

## 30 December 2026: castles, abbeys and ruins

- **On local maps**, chosen by Trevor from a list of points of interest. England had some 400 castles in 1216 (one to 325 km²), 500 to 600
  before, and about a thousand monasteries (one to 130 km²). A plain test country as full as England (35 people to a square kilometre),
  which has no great towns, gets a castle to 402 km², an abbey to 164 and a ruin to 1,071. Seed 42's farmland
  (160 km, 65 to a square kilometre) gets 102 castles, 35 of them in towns, and 34 ruins; its faith has no monks.
- **The same on every map.** Looking for the best of the ground within 4 km on the map's own heights and streams, 11 of 18
  stood in one place on two maps that overlap. Chosen first by the world's heights and rivers, which every map reads alike, and
  only then shifted: 23 of 23 on the test country, and 46 of 49 on three pairs of maps of seed 42.
- **Few at crossings.** Of the farmland's 67 castles outside towns 31 stand by a road and 4 where one crosses a river: each
  looks only about its own country. The world's forts hold the crossings and passes of borders.
- Judged, not measured: a castle in one market town in five, an abbey in one in four, twice as many castles along borders, and monks
  in seven in ten faiths that spread.

## 29 December 2026: what the merge left behind

- **Versions.** The review before the merge gave ocean trenches their depth and lakes their own basins, but
  the generators kept their versions, so `just generate` told older worlds they were up to date. Heights,
  lakes and Titan's methane lakes have new ones. The `versions` test now records what every generator makes
  of small worlds of each kind; run on the build before the review, it named the heights and the methane lakes.
- **Earth again.** On Earth's plates the land is as it was (341 m mean error a cell, 226 m over some 200 km).
  Where Earth is deeper than 6 km the model was 1,468 m too shallow and is 904; but its trenches do not lie
  just where Earth's do, so the sea floor's error a cell went from 560 to 580 m (over 200 km, 371 to 367).
- **Roads through villages.** Of the villages and market towns within a kilometre of a road, on eight maps of
  100 km (seed 42), 11% stood on it; now 69%. The roads are 4% longer.
- **Crossings.** A step aslant slipped between two cells of a stream without paying: 202 of 257 crossings.
  Every crossing is now priced by its flow, and the flow crossed (by its root) is down by 37%.
- **The gate on GitHub.** Every pull request now gets `bloomery check`'s static and Nix checks and the viewer's
  60 browser tests; the crates' tests stay with Cargo there, for Bloomery's budgets of time are one machine's
  own. The browser tests share one universe, which some change, and failed by turns when run four at once:
  they run one at a time, 6 min 20 s.
- **Bloomery of 28 December** (`a2dd7bf`, was `474800f`). Its three new checks are on: how many crates are
  rebuilt when one changes (`.bloomery/blast-radius-summary.toml`), what build scripts may use, and rules
  between layers of crates (none written yet).

## 29 December 2026: deposits by the age of the block (proposal 0016)

Coal, tin, gold and uranium went by the kind of province, and many great deposits lie under thin cover on a
young block, or between uplifts, where the province says little.
- **What changed.** Nine settings: coal between uplifts, in rifts and by worn-down belts; tin in and over the
  granite of blocks last worked 60–650 Ma ago; gold under cover on the oldest crust and in uplifts' sediments;
  uranium in sandstone beside granite and under cover on old blocks. The four kinds' rates are scaled so that
  Earth holds about as many as before. `GiantDeposits::VERSION` 4, `Towns::VERSION` 5 (towns read the rates).
- **Earth.** The share of land rated below the great deposits, on the first list: coal 0.58 → 0.69, tin
  0.57 → 0.76, gold 0.52 → 0.61, uranium 0.57 → 0.61: none is a gap there now. On a second list of 71, seen while the
  settings were chosen but not fitted to: coal 0.47 → 0.60, tin 0.41 → 0.50, gold 0.42 → 0.47, uranium
  0.60 → 0.64. Tin and gold stay at chance on it. Sulfur is as it was (0.53, 0.58): none of four rules helped.
- **Generated worlds.** Of seeds 7, 42 and 1066 (512×256), giants went from 150, 148 and 121 to 144, 151 and
  123, and 2 to 7 of their 2,300 to 6,600 towns changed place.

## 29 December 2026: basins inside continents (proposal 0015)

The heights already filled the sags of the past's failed rifts, but the provinces, rocks and deposits did not
know them, and worlds whose plates ran forward had none older than their run.
- **What changed.** A filled sag on still ground is an interior basin, as old as its rift; drifted worlds keep
  the drawn failed rifts, which are older than the run and now bend; a basin's salt lies towards its middle;
  Earth's past gained nine basins. `Geology::VERSION` 45, `Elevation::VERSION` 35.
- **Share of continental crust.** Eight worlds (seeds 1–5, 7, 42, 1066 at 512×256): 0.13% at most before, now 0.7
  to 16.3%, mean 7.3%. Earth's named basins cover about 7% (their areas from the literature, added up by hand)
  and the model's Earth has 8.2%. Seeds 1 and 5 (0.7 and 1.7%) drew only two old rifts each.
- **Heights.** On Earth's plates the land's error does not move (363.6 → 363.3 m a cell, 327.6 → 327.1 m over
  some 200 km, on one-degree cells); ground under 200 m goes from 22.4 to 23.8% of land (Earth 27.5), and the
  land's bias from −88 to −94 m. Over the eight worlds the land's bands stand as far from Earth's as before (L1
  71.3 → 70.4; two are worse, seed 2 by 4 and seed 7 by 2).
- **Deposits.** Oil and gas 0.67 → 0.74, potash 0.47 → 0.65 (no longer a gap), coal 0.55 → 0.59, lead and zinc
  0.49 → 0.47. Samotlor (0.31 → 0.92) and Soligorsk (0.29 → 0.77) come from the change alone; the Permian basin
  (0.31 → 0.88), Saskatchewan (0.40 → 0.92) and Carlsbad (0.61 → 0.96) from the basins given to Earth, so they
  show that a known basin rates well, not that the model would find it.
- **Versions.** The test that a generator's output changes only with its version compared every bit, and Rust
  1.97, 1.99 and 1.100 round a current and a rain share otherwise in their last one (two values of a 256×128
  world), so no record passed both on GitHub and in Bloomery. It now compares numbers to about four digits.

## 26 December 2026: the repository made ready for main

- Licence: MIT (Trevor), with what others made and its terms in `THIRD_PARTY.md`.
- `just view 42`, and every other task, takes a world by its short name.
- v1's plans, reviews and guides (nine documents), a broken script and its folder are gone; the roadmap's
  sections are in order; the proposals' statuses say what was built and what waits.
- `just check` / `bloomery check` passed in full (`444/444` checks, Nix `2.35.6` pinned in `[devShell]`,
  private intra-doc links and unused dependencies cleaned up, slow Playwright waits replaced with `rAF`
  polling, `geoforge-pipeline` integration tests serialized, quick-slip click made deterministic,
  `.bloomery/test-duration-summary.toml` initialized, and `.bloomery/code-health-summary.toml` refreshed
  across all 48 crates).

## 25 December 2026: dates, weather and places in the viewer

Trevor: "Add date box (local day/year, or earth day/year). Do for skybox, and a weather display", "how do I select a
location?", "can we sort the layer list on a planet to be a bit more easy?"

- **Dates.** The night sky and the weather share one date: a year and a day, counted in the world's own days or in
  Earth's (a calendar date in the Solar System), stepped by one or thirty. The sky's old buttons stepped 24-hour days:
  90 of them are 64 days of a world whose day is 33.5 h. Links carry the date.
- **Weather.** A day's isobars, rain, fronts and storms on the globe or the map; a place's ten days beside it, each one
  a click from being the date. A forecast took 4.4 s, for the storms every place is measured by were drawn anew, then
  2.2 s, for the cache of slow fields read every stored layer's file to know itself; now about 0.4 s.
- **Places.** A click that slipped by 7 pixels was dropped, and on a world not generated yet a click only changed a dim
  line at the foot. Now a quick click may slip 16, every click drops a pin and says in the panel what is there or
  what to do first, and a place can be typed: coordinates or a city.
- **Layers** are listed by what one looks for, each once under a short name; they were in the order they are made, with
  climate in four places.

## 25 December 2026: worlds made by older builds

Trevor: "just world 42 failed for missing field oceanic_area_share", then "I want just world 42 to build new world from
scratch".

- `just world 42` over a world made before 10 December took up the old world and stopped at a setting it did not have.
  Reproduced with a build of that time. `just world`, `quick` and `body` now start from scratch (`geoforge new --fresh`),
  `just clear` removes worlds, and neither touches a world with edits, paint or changed settings unless told to.
- `just generate DIR` brings an older world up to date with its edits kept: settings it lacks are this build's, ones no
  longer there are left out, and both are told, with those it keeps from its old build.
- Every `just` recipe but `test`, `check`, `sync` and `fmt` (which need Nix) was run once.

## 25 December 2026: heights, and the noise under them

Trevor: "Do that next": high ground twice too rough, zigzag ridges, small round islands, and local maps' mountain
country a third too low.

- **Noise ran along the map.** Every octave of the noise that terrain is drawn with lay on one lattice, square to the
  poles and meridians, so sharp ridges ran north–south and east–west and met at right angles: 52% of an octave's
  slopes faced the four points, 33% if by chance. Each octave is now turned its own way (33%). Every world changes;
  their statistics do not (32 worlds each way: land above 3 km 6.0% and 6.0%, mean height 791 and 802 m).
- **Valleys narrower than cells.** Erosion took a whole 20 km cell down to its river. The river's bed is now kept
  apart from the cell's height, which comes down by a quarter at first and by all once the valley fills it. The middling spread
  of heights between neighbours above 3 km: 492 m before, 308 now, 236 on Earth; at 2–3 km 563, 323, 318.
- **Hills in old rock** along each block's grain, growing with height: 1–2 km 141 m on Earth's 170, unchanged; 500 m–1 km
  70 (103); under 200 m 14 (24).
- **Outlines.** Past events were perfect circles and sausages: plume heads, terranes, sutures and rifts now have ragged
  edges, domes fade, and the borders between drawn blocks are ragged down to a cell.
- **Round islands** were old rifts' sags filled to 10 m above the sea though they lay in a shallow one. They fill to the
  ground round them. Islands of 10 to 500 thousand km² that are near circles: 11% before, none now, none on Earth.
- **Local maps**: ground starts as much higher as its valleys will take, worked out for each world cell, and a wet
  country is worn no more than a dry one of the same relief. Middling heights against the world's: southern England 96
  (99 m), the Alps 1872 (1743), southern Norway 239 (315; 175 before), New York 51 (42), Nepal 1894 (1916; 1255 before).
- **A loop without end**, found by the Earth A/B run: two peoples of hunters who met at sea took the same water from
  each other for ever. Of any two at sea one now gives way.
- 20 worlds against Earth (`scorecard.sh`): Earth lies outside the worlds' 10th–90th percentile on 2 of 28 measures
  (land in active settings, steppe).
- **Luck in the known cases.** New draws showed which had passed by the draw of one seed. Deposits are now scored over five
  draws of the rocks: coal, gold, potash, sulfur, tin and uranium fail and are recorded as gaps. Also gaps now, by a hair: the
  Congo's forest, Tehran's warmth, the Baltic's ice, Mars's lowest point, the Sunda shelf. Land above 3 km
  on Earth's plates now overlaps Earth's by 0.62 and is a gap no more.

## 25 December 2026: local maps, and trade

Trevor: "Go to local. Be sure to take into account local climate, resources, population densities. Should we
model trade too? Look at domesday for jobs and populations too." Proposal 0014.

- `geoforge local DIR --lat --lon` and "Map this country" in the viewer: some 80 km at 200 m to a cell, in 6 to 16
  seconds, as a page, pictures, 16-bit heights and GeoJSON. Nothing is stored. Three crates (`local/`): terrain,
  country, map.
- Ground from the world's heights, relief and rivers, worn by its own rain; warmth, rain and what grows by its own
  heights; villages, hamlets, camps and small market towns by Domesday's law; fields, meadow, pasture and
  woods by who lives there; mines from the draws the place report counts; what every household does; lanes to
  market.
- On a plain country with Domesday's people (`tests/local.rs`): 10.4 places on 100 km² (Domesday 10); a tenth of
  them under 3 households, half under 11, a tenth over 39 (3, 15, 48); the next 1.5 km off (1.4); mills in 29% and
  churches in 28%.
- On Earth's real heights, relief within 20 km against the world's: southern England 1.20, the Alps 0.96, southern Norway
  0.95, New York 1.23, Nepal 0.91, Cairo 2.15, where the river cuts deep. Middling heights are the world's on
  plains, a tenth low in the Alps and 35 to 45% low in Norway and Nepal, whose many rivers draw the land down.
- The mountains and rivers of overlapping maps agree but for streams; their villages agree in name, people and spot.
- **Trade**: towns buy what their country lacks from the nearest with it to spare, no further than each good is
  worth hauling, and roads tell what they carry. No prices. How far each good goes, and how much it matters, are
  guesses.
- `countryside` in the place report now follows the same law as the maps.

## 24 December 2026: the climate, until its form ran out

Trevor: "Keep going till you get climate right before we go local".

- A moist annual balance, a real snowpack, soil that lags the rain, an overturning whose heat is
  paid for by the rest of the sea, a rain belt that leans to the warmer hemisphere, and mountains
  that hold back what blows from beyond them.
- Land's annual error 3.02 → 2.86 °C on the model's winds, 2.84 → 2.42 on observed ones; the warmest month's
  3.51 → 3.01. Land in the right one of Köppen's 30 classes 52.1 → 54.7% (55.3 → 57.6).
- `known_cases::earth_climate` 190 → 196 of 253.
- Rain stayed level. Winds of a better kind were tried six ways and none was kept.
- The heat budget and the rain are at the limit of their form: refits stop helping land they have not
  seen. Numbers, and what was dropped: `V2_REALISM.md`.

## 24 December 2026: plateaus that froze over

Trevor: "Do 1. Is that a high altitude spot?" It was: 2,070 m, on a world where 1.58 g cools the
air 10 °C a kilometre. Height made 21 °C of its cold and a runaway in the heat budget the rest.

- Seed 11's plateau at 33° S: −47 → +12 °C, as much warmer than its height as Earth's own plains are.
- Tibet 9 °C too cold → 1 °C too warm; land's annual error 3.19 → 3.02 °C (3.04 → 2.84 on observed
  winds); rain at 35–65° falls in better places (pattern 0.54 → 0.67) and at 12–35° in slightly worse.
- Refitted with a heavy made world beside Earth, since a fit to Earth alone brought the ice back.
- `known_cases::earth_climate` 193 → 190 of 253: six gaps closed, nine cases lost, most by a hair.
- Found on the way: the central United States and the Congo want better winds, not better rain.
- Numbers, and what was tried and dropped: `V2_REALISM.md`.

## 24 December 2026: naming styles, and painting any map, peoples, homelands and towns

Trevor: "Do 1" (painting in the viewer, stage 3), and "a basic namer, as well as themed namers for different
languages. Allowed vowel/consonant blocks or flavors. For example, a Hawaiian namer. We can then distribute
cultures to have certain namers".

- **Naming styles** (`geoforge-names`): 33 come with it, any number are drawn, and one is a few lines of
  text anyone can write: what starts, joins and ends words, how many syllables, endings for harbours, rivers, mines and
  towns, and what its sounds turn into among daughters. From ten names a simple reader tells
  which of the 34 it is more than 95 times in 100. Every people gets its own; its cultures, daughters of it.
  `geoforge names` shows them. The plain namer is unchanged and names the sky and storms.
- **Any of eight maps** is raised, lowered, set, levelled and smoothed in the viewer; what is made from it follows.
- **Peoples** are given land, made and changed, one or a whole family; **homelands** and **towns** are
  pins to drag, change, add and remove. A moved town is an edit of that town alone: the rest still follow
  the world.
- Cultures and towns are now known by where they lie and not their rank, so edits still mean the same one after
  a change upstream.
- Mended: strokes made after erasing all paint, before the world was generated again, took the paint for the
  world's own.
- The painting of worlds moved from the pipeline crate to the strokes crate.
- Terrain and climate are unchanged, so their scores stand.

## 23 December 2026: cities and towns, herders, hunters and wilderness

Trevor: "sizes of towns in certain regions", beside deposits, trade routes and water, telling "what
cities/towns/villages/hamlets produce what resources", villages and hamlets left to the zoom in.

- **A new layer, towns**, with two tables: `settlements` (name, people, culture, why it stands there,
  what it makes, whom it serves) and `roads` (by road, river or sea, and how busy). On two made worlds 7600 and 5400
  towns, 67 and 45 million people in them, 65 and 36 cities of 100,000. It takes 4 to 9 seconds. Shown on their own map, as pins on the viewer's globe,
  under *What is here* and in `geoforge place`, which also counts small markets, villages and hamlets.
- **Herders and hunters** are peoples like the farmers, each holding the ground its living suits;
  what feeds none of them, or cannot be reached, is wilderness.
- **Younger peoples lag** in what they can do; a setting turns it off.
- Against Europe in 1500: 88 cities of 10,000 (95), 37 of 20,000 (43), 13 of 40,000 (18), 4 of
  100,000 (4). Arrivals of farming got a little worse with hunters and herders in the way and South America's
  homeland moved (0.71 from 0.77). Details and gaps: `V2_REALISM.md`, People.
- Ships' ways first ran in steps of 45° from cell to cell; they now sail straight where water lets them.

## 23 December 2026: cultures
Proposal 0013, `People::VERSION` 2. Trevor's rule: a people has a starting place and an age, and spreads,
faster through country like its own.
- **Two new maps**, `cultures` and `settled_years`. Eight homelands are drawn, or set by hand
  in `[[params.people.peoples]]`. On two made worlds some 220 to 270 cultures in eight families fill the old
  continents, frontiers thin out, and whole continents lie empty.
- **Population follows it**: nobody where nobody has come, a frontier nearly empty, old land full. Earth in 1500 comes
  to 477 million where it was 1.5 billion.
- **Languages** (`geoforge_names::Language`): names in a family sound alike, and daughters shift a
  few sounds.
- An abler people that comes later takes the good land and leaves older ones on the rest (Log 50).
- **Found on the way**: at 8 km a year by boat from the start, one people had the whole world
  by sea; boats now get faster and go farther as the world learns. A front that met
  water too wide for its day never tried again; it now waits for the boats.
- 2.5 s at 1024 wide (0.4 before).

## 23 December 2026: people, stage 1: the technology dial and the density
Proposal 0013. A layer `people` (`geoforge-people`) with two maps, `technology` and `population`.
- **The dial** runs from 1 (tribal) to 6 (beyond) and each step is a row of numbers a world can
  change. A new world is 3 everywhere; painted, the density follows, and a painted density stands.
- **The density**: what the land feeds by months of warmth and water, soil, relief and fever, times
  how full it is, drawn from the seed. 0.4 s at 1024 wide.
- **The place report** counts the people round a place and marks the deposits they do not know.
- Fitted to 1500's countries; `earth_people` and `earth_soils` check it (`V2_REALISM.md`, People).
- **Found on the way**: soils had India 45% leached tropical, no silt in Egypt, and 22% of the
  Philippines bare rock, because steepness was measured to the sea floor. Rivers' silt plains,
  the tropics' dry season and the water's edge mended them.
- Fevers first spared all silt and put 49 people on every km² of the Amazon; they now go by
  whether a year has a dry month (Amazon 8, Java 34, Bengal unhurt).

## 23 December 2026: twelve more resources, and a check against Earth

A crate of its own, `geoforge-deposits`, rates 21 kinds where there were nine. New: diamonds (until
now one setting among the gemstones), flint and obsidian, sulfur, saltpeter, oil and gas,
uranium, aluminium, nickel with chromium and platinum, rare earths, lithium, phosphate, potash.
Coal was there. Oil and gas are the first kind found at sea.

- The first check of any resource: 151 of Earth's great deposits, by the share of land rated
  below the ground within 300 km of each (`known_cases/earth_deposits.rs`).
- It found a wrong rule. Diamonds were looked for on bare shield, and rated Kimberley and Siberia
  below average land (0.42; chance is 0.5). They come up through old crust whatever covers it, and
  all nine fields lie on blocks unworked for 1.8 to 2.7 billion years: now 0.81. The same
  measure of age took gold from 0.51 to 0.65, iron from 0.68 to 0.77, nickel 0.40 to 0.59 and lithium 0.50 to
  0.59.
- Silver veins by granite (Potosí, Freiberg) added; sulfur and obsidian where volcanoes work now.
- Oil in platform cover was tried and taken out: real fields rated lower with it (0.69 to 0.60).
- 16 of 21 kinds reach 0.60; five are recorded gaps.

## 23 December 2026: painting in the viewer, stage 2: plates and their directions

Proposal 0012. The Plates tool lays the plates' own map under an arrow for each plate: drag it to
set which way the plate goes and how fast, brush from a plate to give it ground, or cut a new one
out. `geoforge-strokes` has two more tools (`plate`, `drive`); `POST /api/plates` tells every
arrow as the strokes so far leave it (0.5 s on a 1024 grid).

- Measured on one 256×128 world, three plates turned back and hurried in turn: more than 2000 km
  from the plate the ground moved 5–23 m on average, the most 0.8–3 km in a few cells. The
  continents stay; blocks and past events near the edges are drawn anew.
- A way alone is an edit, though no cell changes hands; erased at a plate's middle, or with all
  paint removed, the world is byte for byte what it was.
- Giving away more than half the map takes the partition's way, and the page says so.
- Nothing in the layers changed, so Earth's scores and unpainted worlds stay as they were.

## 23 December 2026: painting in the viewer, stage 1
Proposal 0012. `Geology::VERSION` 43, `Elevation::VERSION` 32; worlds with nothing painted are
unchanged.
- **Paint** in the viewer brushes nine kinds of ground and raises, lowers, levels, smooths and
  erases, on globe or map, with undo; `geoforge-strokes` draws the strokes and
  `pipeline::paint` keeps them as the edits a PNG brings back.
- At 1024 wide on two cores, five strokes (a range, a plateau, a continent in the ocean with its
  own range, an inland sea) showed their heights after 25 s and were done after 77.
- **Land at sea**: a kind of ground tells its crust. Painting `crust_type` for it had redrawn the
  old blocks and past of every continent (3% of the world's ground changed kind, some of it
  moving 2 km); now nothing 3000 km off moves more than 40 m, and that is sea level.
- **Faults found on the way**: `reset` left the edited map stored until the next run, so an edit
  made before it took the old one for the world's own; a painted range sagged the land
  for 3500 km round, as if a slab sank under it.
- A large continent raised from the sea raises sea level (its water has to go somewhere), and low
  plains elsewhere flood.

## 23 December 2026: a relief map
`Erosion::VERSION` 12, `hydrology::relief`, the product `relief`.
- **Metres from valley floor to peak within 20 km**, on land and the sea floor, whatever the
  map's size: a high plateau and a range as high are told apart. Exported, painted and brought in
  as the other fields are; painted heights change it.
- **One law**: 2.7 times the spread of the heights at a place and to its eight sides, less by the
  power 0.49 of the distance. Measured on ETOPO1 at 1.8 km, it holds from 256 to 2048 cells
  wide (gain 2.57–2.75) and, on fine maps, under the sea (3.0). It tells 83% of the variance
  of Earth's relief (in logarithms) at 20 km a cell, 74% at 39 km, 63% at 78 km.
- **What adds next to nothing**: the kind of ground, its age, its crust and its rock, once the heights are
  known (cratons, platforms and old ranges all lie within 5% of the law). Dry land is 0.7 times as rough
  in Africa, Asia and Australia but not in the Americas, so it is left out.
- **Ice** does, in every quarter of the world: 1.5 times where frost and glaciers work, 0.45 under
  an ice sheet.
- Earth (1024 wide, observed heights and climate): 74% of land within a factor of two, 1.10
  times too rough on the whole. Too smooth: the ranges of Yunnan, British Columbia and Siberia's
  dissected plateaus; too rough: plains of young sediment (the Ganges, the Chaco, the Sudd).
- `known_cases::earth_relief` (half a degree) 14 of 16; gaps: 66% of land within a factor of two
  (two thirds wanted), and Tibet's interior at 165 m (598).
- Generated worlds have Earth's middling relief (median 100–157 m, Earth 153, at 512 wide), but
  their ground above 3 km is about twice as rough as Earth's (558 m): their plateaus are not flat.

## 23 December 2026: a faster climate
`Climate::VERSION` 20, `Circulation::VERSION` 19.
- Climate on Earth's plates (512 wide, two cores) 44 → 31 s. Rows of the rain and heat budgets
  are solved side by side, eight cells at a time and by blocks across the cores, from a thread
  of the pool's own (handing it each of 35,000 steps from outside cost more than the work); a
  smoothing's cost no longer grows with its reach. The rest is moving vapour through memory.
- The climates are the same: temperatures within 0.001 °C, rain within 0.1 mm a year, and the
  same to the last bit on any number of threads.
- Tried and dropped: beginning the fine grid's rain from the coarse grid's settled water. It
  took a further 12 s off, but cool land at 45–60° came to it too wet and dries over years, so
  a cool world with a long year had 5 mm a year too much over land (24 mm in that belt); a full
  year's settling from there was still further out than a fresh start.
- Measured at 2048×1024, two cores: 3 min 17 s in all; erosion 58 s, geology 47, climate 39,
  elevation 25, tectonics 13, circulation 8, hydrology 5.

## 23 December 2026: rivers and drainage
`Hydrology::VERSION` 4, `Erosion::VERSION` 11, `hydrology::basins`.
- **Water decides which hollows drain.** A hollow whose lake would spill cuts its rim and
  becomes a valley; one whose lake dries first ends its rivers. Before, a hollow that spilled
  still lost its whole floor's evaporation, so the Congo reached the sea with 1,000 m³/s.
- **Big rivers notch thin rims** (3 m·km of rim for each m³/s), **small seas shut in by more
  than 60 km are lakes** (the Caspian's basin is closed), and basins inside basins are found.
- **Erosion keeps closed basins**: only hollows that spill have their rims cut, and a closed
  floor stands as it fills. Erosion used to erase them: rough heights hold hollows over 5–6% of
  land, as Earth does (6.8%), and eroded ones held 1%.
- On observed rain and heights: Nile 0 → 2,770 m³/s (observed 2,800), Yangtze 14,600 → 21,900
  (30,000), Niger 3,300 → 5,000 (6,000), Zambezi 740 → 4,080 (3,400), Murray 500 → 1,015 (770),
  Mekong 6,500 → 9,400 (16,000). The Congo gathers 48,800 (41,000) but leaves through Gabon.
  Of 21 regions looked at, the basins of the Indus and the Colorado are wrongly closed; their
  gorges and the Amur's are thicker on a 40 km grid than the notch allows.
- Generated worlds (6 seeds, 512): land draining inland 16.6 → 18.3% (Earth, by the same
  measure, 24.0), desert draining inland 58 → 63% (72), the largest basin 8.3 → 6.5 million km²
  (5.8). What is left is worlds whose rough heights hold few hollows (seeds 3, 5, 6).
- `known_cases::earth_climate` 193 of 253 before and after: Khartoum's gap closed (the Nile
  reaches the Mediterranean) and the Congo lost (its middle gets 1290 mm, GPCP 1900, on the
  model's edge between savanna and seasonal forest: a few cells tip it); the Great Basin
  still drains because the model rains 1,600 mm on it; on observed rain it is closed. Heights
  on Earth's plates unchanged (regional error 221 m).
- "Every big-river cell is a wetland" was out of date: 11–29% of them are, 0.7–3.3% of land.

## 23 December 2026: safety
- **Damage shows**: stored products are read against the hash written with them; `status` says
  `damaged` and `generate` makes that layer again (it said "fresh" of a changed file before).
- **Whole files, one writer** (`geoforge-files`): each file takes its place whole; generating,
  importing and resetting take the world's lock.
- **The viewer** (`geoforge-http`): requests naming a host other than `localhost` or an IP
  address, or sent by another site's page, are refused; headers end at 32 KiB (300 MB of them
  took 400 MB of memory before), 64 connections at once, one world generated at a time and
  eight waiting; a request that fails no longer closes the locks it held.
- **8-bit images** brought in for a 16-bit field change only what was painted, and the import
  says how coarse their steps are.
- `serde_json` 1.0.157 and `crossbeam-epoch` 0.9.21 are past their advisories; the overflow in
  `universe/halos.rs` wraps in every build.
- **Checks on every push** (`.github/workflows/check.yml`): formats, Clippy, every crate's tests
  with overflow checks, advisories (weekly too).

## 22 December 2026: painted ground
A review of the whole found that a range painted as a province on land moved the heightmap by
2 m: since heights come from the crust's thickness (proposal 0005), which was worked out from the
geology's own provinces, the painted ones reached only the rocks. Now (`Geology::VERSION` 42,
`crust::painted`) ground whose province is not the one the geology draws stands on its painted
kind's crust. On old plains of an Earth-sized world (512 wide): `collision_orogen` 129 → 2228 m at
0.5 cm/yr and 4194 at 4.5; `orogenic_plateau` 4691; `volcanic_arc` 1536 at 3 cm/yr, 4194 at 8;
`basement_uplift` 1378; `extended_crust` −420; `craton` and `platform` 129. Worlds with nothing
painted are byte for byte what they were.

Each of the 26 raster products was then painted in turn to see what else changed. Two more were
dead ends: painted winds did not move the currents, and painted currents changed nothing. Both
now do (`Circulation::VERSION` 18). And edits to several products of one layer are made in the
order the products come from each other, so blocks painted under painted provinces no longer
vanish.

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
over higher ground. A projection sent
the air round ranges and through gaps (since 22 Dec 2026 the layer's own answer on a turning
world does, `atmosphere/terrain.rs`: see item 5), keeping the rising and sinking the cells and monsoons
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

## 5. Monsoons and storm tracks [8e] — stationary waves done
- Done (20 Dec 2026): stationary circulation (`geoforge-atmosphere::stationary`) builds
  non-divergent rotational eddies (`flow::from_streamfunction`), damped Ekman inflow, Gill
  (1980) equatorial Walker cell, Lindzen–Hou Hadley asymmetry, weak Ferrel/polar drifts, and
  smooth quadratic 6° land drag. Against ERA 850 hPa: 3° div RMS 2.09× → 0.86× (Jan) and
  1.83× → 0.71× (Jul); speed L/S 0.97 → 0.82 / 0.99 → 0.64 (obs 0.70 / 0.61); sea direction
  83.8 → 88.4% / 89.6%.
- Done (21 Dec 2026), monsoons round 1 (`Circulation::VERSION` 15, `Climate::VERSION` 17):
  - each column's ITCZ moves toward the latitude of its strongest summer land heating
    (subtropical, more over high ground, spread over ~8° so it reaches the seas beside a
    large land but not open ocean), all the way for a large land's heating;
  - the rain belt follows deep heating (ground above 1.5–4 km, as Tibet) to the ITCZ and lags
    a lowland heat low by 0.7 of its pull (West Africa);
  - the cross-equatorial cell blows faster over open water the further the rain belt is
    pulled (up to 2.5×), at the zonal strength over land;
  - air comes down west of each monsoon, poleward of its rain belt (Rodwell & Hoskins);
  - poleward low-level flow over land counts as rising air, as over the sea;
  - a column below the rain threshold still rains a little (a 6% sub-grid humidity spread).
  On Earth's map with the model's winds: Köppen cell agreement 0.635 → 0.659, temperature
  RMSE 3.89 → 3.83 °C, range 6.60 → 6.35 °C, land log10-rain RMSE 0.557 → 0.452; July northern
  Indian Ocean wind (5.6, 0.8) → (12.7, 3.8) m/s, ERA (12.6, 2.9); Mumbai 211 → 2031 mm, Delhi
  0 → 377, Dhaka 0 → 1015, Guangzhou 663 → 2505, Beijing 313 → 452. `known_cases::earth_climate`
  193 → 197 of 253; Nairobi and the Mediterranean woodland share become gaps.
- Done (21 Dec 2026), monsoons round 2 (`Circulation::VERSION` 16): between the equator and
  the ITCZ a monsoon's westerlies die away over the land they cross from the sea to the west
  (e-folding 600 km: West Africa's, off the Atlantic, but not India's, off the Arabian Sea);
  the summer monsoon's poleward winds upwell cold water along low-latitude western shores
  (Somalia, Oman; half an eastern shore's). Earth, model winds: Köppen cell agreement 0.659
  → 0.663, station log-rain RMSE 1.19 → 1.01, land log10-rain RMSE 0.452 → 0.426; Niamey 20
  → 436 mm, Kano 310 → 693, Timbuktu 3 → 37; `known_cases::earth_climate` 197 → 199 of 253
  (Timbuktu's rain and the Sahel's savanna pass).
- Done (22 Dec 2026), winds turned by high ground (`Circulation::VERSION` 17): the layer near
  the ground answers high ground as a linear layer on a turning world does, so wind blowing at
  a high coast runs along it as a jet. Winds coupled to the rain's heating (Matsuno–Gill) were
  tried and rejected (`docs/V2_REALISM.md`).
- Done (22 Dec 2026), temperature from a heat budget (`Climate::VERSION` 19, proposal 0011): land
  warmest-month RMSE 6.4 → 3.1 °C, coldest 5.8 → 4.8; Köppen agreement 0.736 → 0.758. Open:
  Tibet's winters, the south-western United States, the Norwegian Sea, eastern Canada and
  Manchuria, Antarctic summer ice.
- Still open:
  - after the closed water budget (22 Dec 2026, `docs/V2_REALISM.md`): East Africa (Nairobi
    2450 mm, Mogadishu 3290 on the 1024 map; 1200 on observed winds), from the winds;
  - the central United States (Chicago 267 mm, observed 950), on observed winds too;
  - the north-eastern Sahara (Cairo 216 mm, observed 25) and Sudan (Khartoum 420, observed 170);
  - steppe on generated worlds a little wide (6 seeds: BW 17.2%, BS 14.0%; Earth 16.2, 11.0).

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

## 7. Rain and temperature misses [8e, 8l, V2_REALISM] — moisture convergence done
- Done (OpenSpec `soil-water-and-bulk-evaporation`): land evaporates its soil water
  (Budyko), the sea by the bulk formula; storm-track eddies at 8 × 10⁵ m²/s; the column's
  capacity on 60% of the ground's swing; sinking air over land exports its vapour.
- Done (20 Dec 2026): **moisture flux convergence** and two-pass Bjerknes Walker SST
  feedback (`Climate::VERSION` 16, `rainout = 0.054`, unit-depth smoothed divergence tapered
  above 500–2000 m, Sverdrup eddy subsidence from flat-ground winds). Earth A/B `chain` land
  rain bias +119.3 → +3.7 mm (RMSE 836.6 → 663.7 mm), `air` linear `r` land 0.593 → 0.700 and
  eq. ocean 0.171 → 0.473; `known_cases::earth_climate` 193/253 (67 → 60 gaps; London,
  Phoenix, Dodge City, Ulaanbaatar, Nairobi, Utqiagvik, land mean, savanna, Cerrado, Great
  Plains, Greece, Canary SST, Siberian high, Antarctic trough, South Atlantic cyclones closed);
  12-seed `drift_clim` large rivers 26.4 → 17.7 (Earth 19, 58th pct), BW desert 14.2 → 16.7%
  (Earth 16.4%, 50th pct).
- Still open:
  - Somali jet / Mumbai (627 mm), East Asian summer monsoon / Beijing (214 mm), Alice Springs
    (0 mm), Summit Greenland (106 mm), Khartoum/Nile drainage on the 1° map.
  - Steppe (BS 13.5% vs Earth 10.9%) and inland drainage (8.7% vs 23.8%) on generated worlds.
  - London still wet on `ab-clim` 1024×512 (1198 mm); Lima 7 °C warm (no stratus deck).
  - The Ob drains far too much on the 1°/1024 map (69 942 m³/s vs 12 500).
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

## 29 December 2026: rivers that ended in ponds below the sea

![Seed 42's two great lows, before and after](images/inland-seas-before-after.png)

The main river of seed 42's southern low ended in a pond of 1,200 km² just below sea level, some 550 km short
of the ocean. Which inland seas the air keeps shut was worked out, but the land was then drained to every cell below
sea level, so a pond whose water overflows ended its river like the ocean. The basins of proposal 0015 put more
ground below the sea; the fault is older.
- **What changed.** Only the ocean and closed seas end a river. Any other sea is a lake on its way: rivers fill
  it, lay silt in it and run on. `Erosion::VERSION` 14, `Hydrology::VERSION` 7, `MethaneCycle::VERSION` 4.
- **Across filled hollows.** With whole lows to cross, rivers ran ruler-straight and silt piled up in streaks along
  them. They now follow the deepest ground and bend more on flats, and silt lies level from the floor up.
- **Land said to reach the sea by a small inland one.** Seed 42 at 2048×1024: 18.9 → 3.6%, what is left behind necks
  of 60 km or less, taken for straits. At 512×256: seed 7 0.3 → 0.0%, 42 17.0 → 0.2%, 1066 7.4 → 5.4%.
- **Earth.** Climate and soils stand; the heights' means move by 25 m at most. Its cities of 10,000 and more in Europe
  go from 61 to 57 (95 were), now a gap like those of 20,000: fewer cells of the plains have a river.

## 30 December 2026: river silt and mountain soils (proposal 0017)

![River silt and thin mountain soil before and after, on Earth and seed 42](images/0017-river-silt.png)

All flat ground within 100 km of a great river counted as its silt, 12.6% of Earth's land against 2.6%.
- **What changed.** A river's plain is as wide as the rock it carries can build, and a cell holds the share of it
  that is silt; fields read the share. Mountains get a thin soil of their own. `People::VERSION` 6.
- **Earth.** Silt 2.2% of land by cells, 3.1% by their shares; thin soil and bare rock 12.1% (12.3%). The Amazon 74 →
  23% silt, the Nile delta 60 → 70%, Bengal 69 → 89%; 533 → 444 million people in 1500 (some 460).
- **Generated worlds.** Silt on seed 7 16.9 → 0.5%, 42 7.6 → 1.7%, 1066 10.8 → 1.1%; their people change by 0, -8 and -6%.
- **Any size of map.** The rock is counted by a river's length: by its cells' areas a finer map had narrower silt.

## 31 December 2026: states, faiths, forts and holy places (proposal 0018)

![States, faiths, forts and holy places on Earth and seed 42](images/0018-states.png)

Trevor: "Consider where natural borders would sit, no limit to one holy site per religion", with a realistic model where
there is one.
- **A new layer, states**, after the towns: `states`, `faiths` and `landmarks`. `States::VERSION` 1. Other layers stand.
- **States** gather the countries of towns within a great town's reach. On Earth the ten greatest hold 55% of people
  (some 63% in 1500), and their borders lie on great rivers 1.15 and among heights 1.22 times as often as other land
  (today's: 1.05 and 1.27).
- **Faiths** go from town to town out of great states; elsewhere every family of cultures keeps its old ways.
- **Forts** stand where roads cross borders, and holy places, one to a million people, at mountains, springs and towns.
- **Generated worlds.** Seeds 42, 7 and 1066 at 512×256: 160, 293 and 269 states. The layer takes 4 s at 2048×1024.

## 31 December 2026: every layer edited and shown in the viewer

![Painting states, laying borders, roads and places over a map, and a world's past as a list](images/viewer-every-layer.png)

Trevor: "Make sure geoforge viewer also can edit every layer, and view everything. And make sure clean, performance, and polished".
- **Editing.** Besides ground, plates, numbers, peoples and towns: kinds (rock, crust, biomes) and regions (blocks,
  provinces, states, faiths) by the brush, and what is said of a region; winds and currents by the way they are combed;
  rivers and roads by drawing them; forts, holy places and deposits set down, moved, changed and removed. A new crate,
  `marks`; each stroke is an edit that rebases when the world is made again.
- **Only told, not painted**: the events a layer writes of its own past, and the plates' journey. The events the
  continents were put together by can still be changed in a file and imported.
- **Seeing.** Borders and roads lie over any map, forts, holy places and deposits are pinned, and Past lists what happened.
- **Speed**, on a world 2048 wide: a body opens in 0.4 s and Paint in 0.5 s. About 1,700 pins take one draw call.
  The first reading at a place took 5 s; its maps are now worked out at once, and ahead when a world is generated.
- **Code.** `raster` came out of the store and `lists` was made apart from the report, to keep each crate small.
