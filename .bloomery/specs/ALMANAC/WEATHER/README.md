---
id: WEATHER
name: Weather
tagline: Storms across the map, weather day by day, droughts and hazards near a place.
description: |
  The weather feature draws a world's weather from its stored climate, seeded by
  date: storms that cross the map, each place's weather and phenomena, wet and
  dry years and soil water, and the hazards near a place.
---

# Weather

The same storms pass over every place, so neighbours share their weather, and over the years
the weather adds up to the climate the layers hold.

Owned by `packages/rust/libs/almanac/weather`.

## Responsibilities

- Make storms where the climate makes them and steer them.
- Draw daily weather that adds up to the climate.
- Read droughts from a slow anomaly.
- Track soil water and snow.
- Give sunrise, sunset and season shares.

## Design documents

- [Storms](design/storms.md)
- [Weather day by day](design/days.md)
- [Wet and dry years](design/drought.md)

## Requirement groups

- `STORMS`
- `DAYS`
- `DROUGHT`
