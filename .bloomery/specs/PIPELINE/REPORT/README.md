---
id: REPORT
name: Reports and Comparisons
tagline: Report pages, statistics against Earth and the A/B comparison page.
description: |
  The report feature writes a page that takes a world's pulse, computes its
  statistics with Earth's alongside, and sets model worlds against an observed
  one.
---

# Reports and Comparisons

Reports are written as a folder with `index.html` and its images.

Owned by `packages/rust/libs/pipeline/report`.

## Responsibilities

- Show every main map with its key.
- Compare products by bias, error, correlation and agreement.
- Leave copied inputs out of comparisons.
- Measure an Earth-like world against Earth.

## Design documents

- [Reports](design/reports.md)

## Requirement groups

- `REPORT`
- `COMPARE`
