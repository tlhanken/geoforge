#!/usr/bin/env python3
"""Earth's past events from Hasterok et al. (2022)'s geologic provinces.

    hasterok_events.py GLOBAL_GPRV_SHP OUT_JSON

Reads `global_gprv.shp` (the CC-BY 4.0 release on Zenodo, doi:10.5281/zenodo.6586972) and
writes a GeoJSON FeatureCollection of `past_events`:

- every orogenic belt, accretionary complex, volcanic arc and ophiolite complex whose last
  orogeny has ended becomes a collision (an area) dated by that orogeny, so it leaves a root
  and reworks its lithosphere; provinces of orogenies still running (the Cordilleran,
  Alpine-Himalayan and Scotia margins) are left to today's plates;
- the Afar and Baikal rifts become rifts (wide ones stretched by 1.5, narrow by 1.2).

The provinces give the last orogeny's name, not its date; `OROGENY_MA` dates each from the
textbook (roughly the end of its main collision). Rings are thinned to points ~0.25° apart.
Needs `pyshp`.
"""

import json
import sys

import shapefile

# When each orogeny's main collision ended, Ma (approximate, from the textbook literature).
OROGENY_MA = {
    "Tasmanides": 380, "Tasmanide": 380, "Trans Hudson": 1830, "Grenvillian": 1000,
    "East African": 620, "Caledonian": 420, "Kazakh": 300, "Mongol": 160, "Kuunga": 530,
    "Indo-Sinian": 220, "Variscan-Hercynian": 320, "Brasiliano": 600, "Yavapai-Mazatzal": 1650,
    "Antilles": 50, "Birimian": 2100, "Saharide": 600, "Wopmay": 1880, "Picuris": 1450,
    "Uralian": 290, "Limpopo": 2000,
}
# Rifts dated by their onset, Ma.
RIFT_MA = {"Afar": 30, "Baikal": 30}
ROOTING = {"orogenic belt", "accretionary complex", "volcanic arc", "ophiolite complex"}
RIFT_BETA = {"wide rift": 1.5, "narrow rift": 1.2}
STEP_DEG = 0.25


def thinned(ring):
    out = [ring[0]]
    for p in ring[1:]:
        if abs(p[0] - out[-1][0]) + abs(p[1] - out[-1][1]) >= STEP_DEG:
            out.append(p)
    return [[round(x, 3), round(y, 3)] for x, y in out]


def rings(shape):
    """Each part of a shape: shapefile outer rings run clockwise, holes counter-clockwise."""
    bounds = list(shape.parts) + [len(shape.points)]
    for a, b in zip(bounds, bounds[1:]):
        pts = shape.points[a:b]
        area = sum(x0 * y1 - x1 * y0 for (x0, y0), (x1, y1) in zip(pts, pts[1:] + pts[:1]))
        yield area < 0, pts


def main(shp, out):
    reader = shapefile.Reader(shp, encodingErrors="replace")
    features = []
    for sr in reader.iterShapeRecords():
        rec = sr.record.as_dict()
        orogeny, kind = rec["lastorogen"], rec["prov_type"]
        if rec["crust_type"] == "oceanic":
            continue
        if kind in ROOTING and orogeny in OROGENY_MA:
            props = {"kind": "collision", "age_ma": float(OROGENY_MA[orogeny]), "width_km": 0.0}
        elif kind in RIFT_BETA and orogeny in RIFT_MA:
            props = {"kind": "rift", "age_ma": float(RIFT_MA[orogeny]), "beta": RIFT_BETA[kind], "failed": False}
        else:
            continue
        name = f"{rec['prov_name']} ({orogeny}; Hasterok et al. 2022)"
        for outer, pts in rings(sr.shape):
            ring = thinned(pts)
            if outer and len(ring) >= 3:
                features.append({"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [ring]}, "properties": {"name": name, **props}})
    with open(out, "w") as f:
        json.dump({"type": "FeatureCollection", "features": features}, f)
    print(f"{len(features)} events from {len(reader)} provinces -> {out}")


if __name__ == "__main__":
    main(*sys.argv[1:3])
