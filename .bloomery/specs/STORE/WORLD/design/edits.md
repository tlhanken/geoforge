# Edit views and patches

Products as files that mapping and paint software can open, and the way back.

## Views

Continuous fields export as 16-bit greyscale PNG, categories and partitions as RGB in their
palette with a table, catalogues in each row's own colour, timelines and networks as their
document. Every raster has an edit sidecar, a `.pgw` world file and a `.prj`.

## Patches

Import diffs an edited view against the baseline saved at export: only the changed cells
become a patch, which rebases onto a regenerated layer. An untouched export imports as an
empty patch. Painting a new key in a partition, or a new kind from an added catalogue row,
adds it; unused rows are kept.

## Sizes

Views export larger than the grid by repetition and import at any 2:1 size: shrinking
averages continuous values and keeps the commonest colour; other shapes are refused.
Enlarging then shrinking returns the original exactly.

## Eight-bit images

Paint software may save a 16-bit view with 8 bits a channel. Its pixels within one 8-bit step of
the export's keep the export's value, so ground nobody painted stays unchanged, and the import
says how coarse the steps are that the painted ground lies in.

## Polar caps

Caps show the regions poleward of 60° in an azimuthal equidistant projection that
round-trips. An untouched cap changes nothing; paint in a cap patches only the cells near
the pole.
