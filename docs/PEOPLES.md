# Peoples of your own

Geoforge's worlds have only humans. Other kinds of people, such as dwarves, come from a universe's `peoples` folder. Every `.toml` file
there is read, in the order of their names, and `own.toml` begins as an example with its marks on. Then generate. To share a setting,
share its files.

```toml
[[people]]
id = "dwarf"
homelands = 2
namers = ["delver"]
relief_m = { from = 500, to = 9000 }
feeds = 4

[[people]]
id = "elf"
homelands = 2
namers = ["silvan"]
living = "hunting"
technology = 3
lives = ["temperate_deciduous_forest", "temperate_rainforest"]
feeds = 3
```

| Line | Meaning |
|---|---|
| `id` | Small letters, digits and dashes. Each culture of the kind holds it as `kind`; humans hold none. |
| `homelands` | How many a world gets, beside its humans'. |
| `namers` | How its names sound: styles by name (`geoforge names` shows them) or written out. `silvan`, `delver`, `harsh` and `hissing` sound like nobody on Earth, and humans never draw them. |
| `living` | `farming` (as a rule), `herding` or `hunting`. |
| `technology` | What it can do today, 1 to 6. Left out, as much as humans of its age. |
| `lives` | The biomes of its own land. Left out, any. |
| `height_m`, `relief_m` | How high its land lies, and how rough it is within 20 km. |
| `feeds` | People per km² its own land feeds, whatever the soil. Good farmland feeds humans some 10 to 40. |

A kind begins on its own land, and other land feeds it a quarter of the humans it would. A people takes land where it can feed half as
many more than those there, so `feeds` says how well a kind holds its own against others, and `homelands` how common it is.

For a world without humans, set `homelands`, `herders` and `hunters` to 0 under `[params.people]`. A homeland set by hand takes a
`kind` too; where any are set by hand, none are drawn.

![Seed 42 as it was, human only, and with the example's dwarves and elves and orcs beside them](images/peoples-human-by-default.png)
