# Deposits by the age of the block

- Proposal #: 0016
- Start Date: 2026-12-29
- Status: implemented (accepted by Trevor, 29 December 2026); what it measured is in `docs/DONE.md`
- Origin: item 1 of `docs/TODO.md`

![Coal and tin on Earth's plates, now and proposed, with Earth's great deposits](../images/0016-coal-and-tin.png)

## Summary

Coal, tin, gold and uranium are looked for by the kind of province. Many of Earth's great deposits
lie where the province says little: under thin cover on a young block, or in basins between uplifts.
How long each block has stood is already stored. Reading it places coal clearly better, and tin, gold
and uranium a little better.

## Motivation

A kind's score is the share of land rated below the ground within 300 km of its great deposits: 0.5 is
chance. Five kinds stand between 0.53 and 0.59 on `earth_deposits.csv`, which holds five to nine
deposits of each. A second list of 71 more was made for this proposal; coal, tin and gold do worse on it.
What the ground is at the ones that fail:

- **Coal.** Karaganda, Ekibastuz and Kuznetsk stand in basins between uplifts, and Moatize, Tavan Tolgoi and
  Witbank in or by rifts. Only forelands, plains and interior basins are given coal.
- **Tin.** Cornwall, the Ore Mountains and Panasqueira have 350 million year old blocks, mostly under plains
  or margins. Only granite inside a mountain province is given tin.
- **Gold.** Muruntau and Carlin stand on uplifts, in sediments; Timmins is half under plains.
- **Uranium.** Sandstone rates the same whether or not there is granite beside it to leach.
- **Sulfur.** Volcanoes rate well; Sicily, Poland and the Gulf Coast do not.

## Design

New settings in `geoforge-deposits` (`kinds.rs`), each on land:

| Kind | Setting | Rate, before scaling |
|---|---|---|
| Coal | sandstone and shale between uplifts, 2–360 Ma | 0.5 |
| Coal | rift fill, sandstone and shale in rifts and stretched crust, 2–360 Ma | 0.3 |
| Coal | sandstone and shale up to 360 Ma on blocks 250–600 Ma old | 0.3 |
| Tin | granite on blocks 60–650 Ma old, outside mountain provinces | 0.3 |
| Tin | granite at depth: any ground on such a block | 0.05 |
| Gold | under thin cover on blocks of 2400 Ma and more | 0.1 |
| Gold | in sediments of uplifts and high plateaus | 0.3 |
| Uranium | sandstone beside granite or old basement | 0.3 |
| Uranium | under cover on blocks of 1600 Ma and more | 0.05 |

- **Totals stay.** Each of the four kinds' rates is scaled by 0.60 to 0.64, so that Earth is expected to
  hold as many deposits as now and worlds do not grow richer.
- **Sulfur stays as it is.** None of four rules tried helped.
- **The second list joins the known cases**, scored beside the first, once its places are checked against a
  published source: they were put down from memory, to half a degree or so. (GeoNames, by the town each is
  known by; all but Pitinga, Beverley and Yeelirrie, too far from any.)
- **Buried ore feeds no placer**: granite at depth, and gold under cover, put nothing into rivers.
- `GiantDeposits::VERSION` 4, `Towns::VERSION` 5. The land, rivers and climate do not change. Giant deposits do, and so may the
  towns that stand by ore.

### Measured in a trial

The rules were tried outside Geoforge on the ground of the known cases: Earth's plates, five draws of the
rocks. The ranges are 90% intervals of the gain, from resampling the deposits.

| | First list | Second list | Gain on the second |
|---|---|---|---|
| Coal | 0.58 → 0.69 | 0.47 → 0.61 | +0.03 to +0.24 |
| Tin | 0.57 → 0.77 | 0.41 → 0.49 | +0.01 to +0.16 |
| Gold | 0.52 → 0.60 | 0.42 → 0.47 | −0.01 to +0.11 |
| Uranium | 0.57 → 0.61 | 0.60 → 0.63 | 0.00 to +0.08 |

The second list was seen while choosing among the rules, so it is a fairer test than the first, not a
blind one. Tin and gold stay no better than chance on it.

## Alternatives Considered

- **Tune the rates on the first list.** With five to nine deposits a kind it would fit them and little else.
- **Correct Earth's own blocks.** Bangka and Tasmania are given blocks of 1000 Ma where their tin granites are
  far younger, and Lihir and Pueblo Viejo have no arc. That would raise the scores, but it is input for Earth
  only and does nothing for a generated world.

## Open Questions

- Whether coal should follow the climate of its time, wet and warm or cool, which the model does not keep.
