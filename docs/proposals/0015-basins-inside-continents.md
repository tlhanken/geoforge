# Basins inside continents

- Proposal #: 0015
- Start Date: 2026-12-29
- Status: implemented (accepted by Trevor, 29 December 2026); what it measured is in `docs/DONE.md`
- Origin: stage 4 of proposal 0006 and stage 2 of proposal 0008

![Interior basins on Earth and seeds 42, 7 and 1066, before and after](../images/0015-basins-before-after.png)

## Summary

The interiors of large continents hold broad, old, filled basins: West Siberia, the Paraná,
the Congo, Illinois, Williston. A world should have them too, as low plains over thick sediment,
with the salt, coal, oil and gas that Earth's hold. Most of the parts exist but are not joined.
Two changes join them: the past's old failed rifts are named as basins and given a basin's
rocks, and worlds whose plates run forward get back the basins older than their run.

## Motivation

Two parts of the model speak of basins and never meet. The heights read the past's failed
rifts and fill their sags to the country round them. The provinces, which the rocks and the
deposits read, place an interior basin by a separate draw: one 300 km disc, on 15% of large
continents. Measured on three generated worlds (seeds 42, 7 and 1066 at `78e9677`):

| | Seed 42 | Seed 7 | Seed 1066 |
|---|---|---|---|
| Continental crust, Mkm² | 164 | 201 | 129 |
| Share in the filled sags of failed rifts | 3.1% | 6.4% | 7.5% |
| Share named an interior basin | 0.1% | 0 | under 0.1% |
| Share that is both | 0 | 0 | 0 |

So a third to a half of the ground in those sags shows bare granite, metamorphic rock, basement or
volcanic rock at its surface, and "interior basin oil and gas" can apply nowhere in them.

The failed rifts of generated worlds are also young and narrow. The run covers 250 million years,
and `drifted` keeps none of the drawn rifts, which are 250 to 550 million years old:

| | Failed rifts' age, Ma | Width, km |
|---|---|---|
| Earth's past, as given (11) | 130–700 | 150–800 |
| Generated worlds (45 to 78 pieces each) | 0–244 | 112–153 |

Nine of Earth's eleven failed 250 million years ago or earlier, and eight of those nine are
wider than any of the generated ones. The broad basins are missing, not only their names.

## Design

**1. A filled sag is a basin.** Where the past has a failed rift whose sag has filled, on
stable ground (craton, platform, old orogen), the province is `IntracratonicBasin`, with the
rift's age. Rifted margins, forelands, belts and arcs keep their own provinces, as on Earth.
The random disc is removed. Rocks, deposits and erosion then follow through the rules they
already have for that province; no deposit rule changes here.

**2. Forward worlds keep basins older than their run.** `drifted` keeps the drawn failed rifts
that are older than the run's start, because the run cannot give them. They are drawn as today:
one for each 13 Mkm² of continental crust, 250 to 500 km wide, 600 to 1800 km long. They bend,
where today's drawn ones are straight. The part of one that later events broke up or folded
keeps the province of the later event.

**3. A basin's rocks lie in rings.** Salt and carbonate gather in the middle, where the sea
stood last, and sand and mud round the edge. Today's shares for the province stay; only their
places change.

**4. Earth's past gets the basins it lacks**, with dates and stretching from the literature:
Williston, Michigan, the Permian, the Caspian's north, Chad, Taoudeni, Eyre, the Pampas and Hudson Bay. Those with no
clear rift under them are given as failed rifts of small stretching, and named so in the fixture's
notes.

Heights are left alone. Proposal 0008 found that the basins its past holds already stand at
Earth's height (West Siberia 67 m against 90, the Amazon 78 against 86), and that sinking them
by cooling as well would sink them twice.

### Kept only if

- Generated worlds and Earth have a like share of continental crust in interior basins. Earth's
  share is measured first, from the area of the named basins, before any constant is touched.
- Earth's regional land error is no worse than today's, and the known
  cases lose nothing.
- Oil and gas score no worse against Earth's fields, and fields in the interior basins
  (West Siberia, Williston, Illinois) rate above the ground round them.
- Generated land by height band is no further from Earth's than today.

### What changes for a world already made

Nothing, until it is regenerated. A seed made again has other lowlands, rivers, deposits and towns
in the interiors of its continents; its plates and their edges stay. The versions of the layers
that change go up.

## Alternatives Considered

- **Only part 1.** The smallest change, with no seed's land moved. The basins stay narrow and
  young, so there is still no West Siberia.
- **Run the plates for 550 million years.** It would give old rifts by itself, but it more than
  doubles the run and moves every world's continents, for one kind of feature.
- **Sink the basins by McKenzie's cooling.** Physically whole, but it needs the crust refitted at the
  same time (0008, stages 2 and 3 together), which was tried and lost ground.

## Open Questions

- Whether the depth of the fill should be a product. Deposits (the next item) may want it for
  oil and coal. This proposal leaves it out until a rule needs it.
