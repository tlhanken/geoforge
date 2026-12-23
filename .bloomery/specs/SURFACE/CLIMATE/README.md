---
id: CLIMATE
name: Circulation and Climate
tagline: "Winds, ocean currents and the climate layer: temperature and rain."
description: |
  The climate feature fills the circulation layer with seasonal winds, ocean
  currents and sea-surface anomalies, and the climate layer with annual
  temperature, its range and precipitation.
---

# Circulation and Climate

The model is physical in structure and cheap: a zonal energy balance, circulation, currents,
and the year's budgets of heat and water.

Owned by `packages/rust/libs/surface/climate`.

## Responsibilities

- Drive gyres by the wind stress curl with western intensification.
- Stack gyres under each band of westerlies.
- Carry heat across a locked world's terminator.
- Settle temperature and rain together from their budgets.

## Design documents

- [Ocean currents](design/currents.md)
- [Climate](design/climate.md)

## Requirement groups

- `CURRENTS`
- `CLIMATE`
