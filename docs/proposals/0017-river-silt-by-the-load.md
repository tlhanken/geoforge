# River silt by what the river carries

- Proposal #: 0017
- Start Date: 2026-12-30
- Status: draft
- Origin: item 1 of `docs/TODO.md`

![River silt on Earth now and proposed, with thin mountain soils](../images/0017-river-silt.png)

## Summary

River silt covers 12.6% of Earth's land in the model and 2.6% in reality. A river's plain should be as
wide as the rock it carries can build, not 100 km for every river. Mountains, which now have the deep soils of
the plains beside them, get a thin one of their own.

## Motivation

- **Silt is everywhere.** All flat ground within 100 km of a river of 300 m³/s counts, and every cell such a
  river crosses, hills or not. The Amazon is 74% silt where about a sixth is likely. Silt is the best soil
  there is, so fields, people and towns follow it.
- **Flow is the wrong measure.** The Congo carries twice the water of the Mississippi and a tenth of its rock.
- **Mountains have no soil of their own.** Thin, stony soils are the most widespread group on Earth, 12% of
  land; the model has 1.6% of bare rock and ice.
- **The Ukrainian steppe is not a fault of the soils.** The model rains some 960 mm a year there, about twice
  what falls. With the true rain today's rules give grassland and black soil. It stays with the climate's gaps.

World shares are the FAO's (*Lecture notes on the major soils of the world*, 2001: Fluvisols 350, Leptosols
1,655 million hectares), of the 13,400 million hectares outside Antarctica.

## Design

1. **Load.** Each river cell yields rock by its relief to the power 1.5; the river gathers it downstream.
2. **Width.** Silt lies to each side as far as the root of the load, 11 km for the root of each Mt a year, 200 km at
   most and twice as far on ground under 12 m, where deltas fan out. It lies on plains only, no more than 8 m
   above the river.
3. **Shares.** A valley narrower than a cell keeps its share of the cell. The soil map shows what most of a cell
   is; fields and people read the share, so a Nile through a desert still feeds its valley.
4. **Thin mountain soil**, a new class (Leptosol): ground with more than 700 m of relief within 20 km, but for
   ice, permafrost, young ash and silt. Fields already thin out with relief, so people are not charged twice.

`People` and `Towns` get new versions. Land, climate, rivers, biomes and deposits do not change.

### Measured in a trial

Steps 1 and 2 were built and run through the known cases. The two constants were fitted to the world's share.

| | Now | Trial | Real |
|---|---|---|---|
| Silt, share of land | 12.6% | 2.6% | 2.6% |
| Amazon | 74% | 26% | about 15% |
| Nile delta | 60% | 70% | nearly all |
| Lower Ganges and Brahmaputra | 69% | 94% | nearly all |
| People in 1500, millions | 533 | 407 | about 460 |

- **Lost:** two gaps that had come to pass fail again by one: places farmers reached (32 → 31 of 36) and Europe's
  cities of 40,000 (9 → 8).
- **Egypt above the delta** keeps silt in 1 cell of 14. That is what step 3 is for; it is not built yet.
- **Mesopotamia, the Indus and the North China plain** still get none: their rivers are too small in the model.
- **Step 4** was worked out on the same Earth, not built: thin soil on 10.5% of land, 12.1% with bare rock.

## Alternatives Considered

- **Width by flow.** At the same share of land it finds fewer of the real plains: none of Bengal at the narrowest widths.
- **Only a height above the river.** The world's share stays above 9%, as river cells alone make that much.

## Open Questions

- Peat: 0.2% of land in the model, and far more in reality. It needs wetlands the biomes do not give.
