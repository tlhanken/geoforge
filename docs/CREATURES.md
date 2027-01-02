# Animals of your own

Geoforge comes with 156 Earthlike kinds of animal, in `packages/rust/libs/analysis/creatures/src/kinds/`. Each
begins somewhere in a world and spreads over the ground that suits it, so two lands with one climate have different animals.

Add your own, change Earth's or do without some in a universe's `creatures` folder. Every `.toml` file there is read, in the
order of their names, and `own.toml` begins as an example with its marks on. Then generate: only the animals are made
again. To share a set, share its file.

```toml
without = ["lion", "tiger"]     # kinds this universe does without

[[kind]]                        # a new kind, like another but for what it says
id = "frost-wyrm"
like = "polar-bear"
name = "Frost wyrm"
plural = "frost wyrms"
group = "monster"
niche = "wyrm"
moves = "flies"
weight_kg = 2500
lives = { ice_sheet = "rare", tundra = "rare", alpine = "uncommon" }
coldest_month_c = { from = -60, to = -5 }
people_per_km2 = 4
roams = { how = "territory", km = 150 }

[[kind]]                        # a kind there is already: only what changes
id = "wolf"
weight_kg = 90
```

## What each line means

| Line | Meaning |
|---|---|
| `id` | Small letters, digits and dashes. Its place in a world follows from it, so never change it. |
| `like` | The kind it starts as. Without it a new kind needs every line down to `roams`. |
| `name`, `plural` | What one and many are called. |
| `group` | What it is listed with. Earth's are `hunter`, `grazer`, `small`, `ape`, `bird`, `reptile`, `fish` and `sea beast`; any other word makes a new one. |
| `niche` | Its way of life, in any words. Of the kinds in one group that share one, each place has only one. |
| `moves` | `walks`, `swims` or `flies`. High ground slows those that walk, and those that fly cross more water. |
| `weight_kg` | A grown one's weight. |
| `lives` | The biomes and seas it lives in, each `common`, `uncommon` or `rare`. |
| `coldest_month_c` | The coldest month it bears, from and to, as a mean in °C. |
| `people_per_km2` | More people than this drive it out. |
| `roams` | How far it travels (below). |
| `winters` | Where one that migrates spends the winter, if not where it lives: `{ lives = { savanna = "common" }, above_c = 5 }`. |
| `crosses_km` | The widest water it crosses: 25, or 600 if it flies. |
| `barren_km` | The widest ground it crosses that does not feed it: 500, or 1500 if it flies. |
| `spreads_km` | How far it gets from where it began: 16,000. |
| `about` | A note for whoever reads the file. |

**Biomes**: `tundra`, `boreal_forest`, `temperate_grassland`, `temperate_deciduous_forest`, `temperate_rainforest`,
`mediterranean_woodland`, `cold_desert`, `hot_desert`, `savanna`, `tropical_seasonal_forest`, `tropical_rainforest`,
`wetland`, `alpine`, `ice_sheet`, `lake`, and any biome you add.

**Seas**: `cold_coast`, `coast` and `warm_coast` within 150 km of land, and `cold_ocean`, `ocean` and `warm_ocean` beyond.

**Roams**: `how` is `stays`, `territory`, `wanders` or `migrates`, and `km` how wide the ground is that one group uses.
One that migrates has a `journey_km` too, between its two places.

## Settings

`[params.creatures]` in a world's `world.toml`:

- `at_least`: how many kinds of each group a broad land has, where its climate has that many. A land with fewer gets more,
  each from a second home there.
- `at_least_at_sea`: the same for a broad sea.
- `land_km2`: how broad that land or sea is (200,000).
- `added`: kinds for this world alone, in the same form.

## By hand

In the viewer, **Animals** shows one map: pick an animal to see its range, or a place to see who lives there. **Paint**, with
the Animals tool, lets one live where you brush, whether the land suits it or not, or takes it away.
