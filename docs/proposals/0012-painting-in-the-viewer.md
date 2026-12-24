# Painting in the viewer

- Proposal #: 0012
- Start Date: 2026-12-23
- Status: implemented (stages 1 to 3, 24 December 2026)
- Origin: TODO item 6; the review of 22 December 2026

## Summary

A Paint mode on the viewer's globe and map: pick what to paint (kinds of ground, heights, plates
and their directions), brush it on, press Apply, and watch the world follow. It uses the edits
the command line already has, so a world painted in the page and one painted in Krita are the
same kind of world.

## Motivation

Painting is one of geoforge's two ways of making a world, and today it takes four steps in three
programs: export a PNG and a table, paint it with the exact colour of a row (typed into the table
by hand, with its rate and age), import, generate. Nobody sees what a stroke did until minutes
later. Every part it needs exists and is tested: painted provinces, heights, plates, winds and
currents all shape what is made from them (22 December 2026), and edits are stored as patches
that survive a regeneration.

## Design

### What the person does

1. **Paint** opens a tool strip beside the globe or map: *Ground*, *Heights*, *Plates*, *Erase*.
2. **Ground**: a list of kinds in words (range, high plateau, volcanic arc, old uplands, rift,
   shelf, plain), each with a strength slider that sets the row's rate, and an age. The brush is a
   disc on the globe, 100–2000 km across, true at the poles.
3. **Heights**: raise, lower, level (to the height first touched) and smooth, by metres.
4. **Plates**: a brush that gives ground to the plate first touched, *New plate*, and an arrow to
   drag on each plate for its direction and speed.
5. Strokes show at once as a tint over the map; Undo and Redo step through them.
6. **Apply** saves and runs only as far as the heights, shows them, then carries on to the
   climate, rivers and biomes in the background. **Discard** drops the strokes; **Reset** on a
   layer takes all its paint away.

### Strokes, not pixels

The page sends strokes, not pictures: a tool, its settings and a path of latitudes and longitudes
with a radius in km. The server draws them on the world's own grid. So a stroke is a few hundred
bytes; it is round on the globe and not on the map; it means the same on a 512 and a 4096 grid; and
the page keeps its rule of working out nothing itself.

- `geoforge-strokes` (new, `pipeline` group): `Stroke`, and `apply(&ProductData, &[Stroke], &dyn
  Grid, radius_km) -> ProductData`, a pure function. The result goes through the existing
  `edit::diff` and `merge` into a patch, as an imported PNG does.
- `POST /api/paint?at=…` takes a list of strokes as JSON (at most 1 MiB), checks each, and
  answers with the layers now stale. `POST /api/reset?at=…&product=…`. Both need the page's own
  origin, as `make` and `generate` do, and take the world's lock.
- `POST /api/generate` learns `until=elevation`; the server reads request bodies, which it skips today.
- The server keeps no unsaved strokes: undo lives in the page until Apply. After it, Reset is
  the way back.

### Which height is painted

`rough_elevation`: the climate sees it and rivers then cut it. The final `elevation` is
not offered, as it reaches neither climate nor erosion; the panel says so.

### Stages, each useful alone

1. Ground and Heights, on globe and map; Apply, Discard, Reset; heights first, then the rest.
2. Plates and their arrows.
3. Any other map with one number a place: relief, rain, temperature, crust thickness.

### Tests

Unit tests of `apply` (a disc's area at the pole and the equator, two grids agree, erase restores
exactly); server tests (a foreign page refused, an oversized or malformed stroke refused, a
painted range stands); Playwright: paint a range on a plain, Apply, read the height there.

## Alternatives Considered

- **Upload a painted canvas.** Simple in the page, but megabytes a stroke, tied to one grid size,
  stretched at the poles, and it needs exact colours again.
- **A desktop painting program.** Better brushes, but a second program to build and ship; the PNG
  route stays for those who want Krita.
- **Paint the final heightmap only.** What most tools do; it loses the reason to use geoforge,
  that rocks, climate and rivers follow from the ground.

## Decided

1. The wait is accepted (Trevor, 23 December 2026): the full-fidelity way comes first, the heights
   shown as soon as they are made. A fast way of generating comes later, tested against it.
2. Painting is on by default; the viewer is for this computer.

## What changed in the building

- Erasing gives back what the world made, not what was there before the stroke.
- Land can be painted at sea and sea on land: the painted ground brings its own crust, so the
  plates and the continents' past stay (editing `crust_type` redrew both).
- `POST /api/unpaint` takes off all paint, in place of a reset by product; the server's own two
  steps show the heights first, in place of `until=`.
- Painted ground's edge wanders inside the brush.
- `POST /api/plates` tells which way every plate goes under strokes not yet applied, so the page
  draws the arrows and works out nothing; an arrow is 400 km long for each centimetre a year.
- Giving away more than half the map means painting it afresh: the drift run's past no longer
  fits, the partition's way is taken, and the page says so.
- Stage 3 took in peoples, homelands and towns too: peoples are brushed; towns and homelands are
  pins. A paint request is `{strokes, homelands}`, as homelands are a setting and not a map.
- Towns are edited row by row, so one moved by hand does not hold the others still.
