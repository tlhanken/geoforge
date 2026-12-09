"""Build Earth's old blocks for the known cases: cratons and the young terranes around them.

usage: python3 -I make_blocks.py OUT_DIR

Writes, on a 720x360 equirectangular grid with pixel-centred cells (row 0 at the north pole):
  earth_blocks_720x360.png   block index per cell, 8-bit (0: none), row order of the CSV
  earth_blocks.csv           index, name, kind (craton, terrane or belt), age (Ma)

The outlines are coarse polygons drawn by hand from textbook maps of Earth's Precambrian
cratons and Phanerozoic orogenic belts, good to a few hundred km: enough to say which
ground is old and strong (the Tarim, the Siberian and Indian cratons) and which is young
and weak (Tibet's terranes, the Central Asian belt, the Cordillera). Cratons are drawn
first; a cell in two outlines takes the first. Old mountain belts (`BELTS`: the
Appalachians, the Urals, the Mongol-Okhotsk belt, the Altai-Sayan) are bands
about their crests, drawn over the blocks they cross. Continental crust in no outline is left to the known case, which makes it one
middle-aged terrane.
"""
import sys
from pathlib import Path

import numpy as np
from matplotlib.path import Path as MPath
from PIL import Image

W, H = 720, 360

# (name, kind, age in Ma, outline as (lon, lat) vertices)
BLOCKS = [
    ("Laurentia", "craton", 2700, [(-105, 32), (-97, 30), (-88, 33), (-85, 35), (-80, 40), (-75, 44), (-70, 47), (-65, 50), (-60, 52), (-56, 53), (-62, 60), (-65, 66), (-70, 70), (-80, 73), (-95, 72), (-110, 70), (-125, 69), (-130, 66), (-123, 60), (-117, 55), (-114, 50), (-112, 48), (-106, 44), (-105, 40), (-104, 36)]),
    ("Greenland", "craton", 2700, [(-73, 78), (-60, 82), (-30, 83), (-20, 78), (-20, 70), (-30, 68), (-43, 60), (-50, 62), (-55, 68), (-60, 75)]),
    ("East European craton", "craton", 2500, [(10, 56), (14, 54), (20, 52), (24, 50), (28, 48), (30, 46), (36, 47), (40, 47), (47, 47), (53, 50), (58, 52), (60, 56), (60, 62), (58, 67), (55, 69), (45, 68), (40, 67), (33, 69), (28, 70), (24, 69), (18, 66), (14, 62), (12, 58)]),
    ("Siberian craton", "craton", 2600, [(88, 56), (92, 55), (100, 53), (106, 51.5), (110, 54), (118, 55), (125, 55), (135, 57), (134, 63), (128, 68), (125, 72), (115, 74), (105, 74), (95, 73), (88, 70), (86, 65), (86, 60)]),
    ("North China craton", "craton", 2500, [(105, 35), (112, 34), (119, 34), (122, 37), (124, 40), (125, 42), (120, 42.5), (112, 41.5), (107, 41), (104, 39), (104, 36)]),
    ("Yangtze craton", "craton", 1800, [(103, 28), (103, 31), (104, 33), (108, 33), (112, 32), (118, 32), (121, 31.5), (121, 29), (117, 28.5), (112, 28), (108, 26), (104, 25), (102, 26)]),
    ("Tarim craton", "craton", 2000, [(76, 38.5), (78, 37), (82, 36.5), (87, 37.5), (90, 38), (92, 39.5), (90, 41), (86, 41.8), (82, 41.5), (78, 40.5), (75, 39.5)]),
    ("Indian craton", "craton", 2500, [(68, 23), (70, 27), (74, 30), (76, 31.5), (80, 29), (84, 27.5), (88, 26.5), (92, 26), (92, 24), (88, 22), (86, 20), (82, 17), (80, 13), (80, 9), (77, 8), (76, 10), (74, 14), (73, 18), (72, 21), (69, 22)]),
    ("Arabian platform", "craton", 800, [(35, 29), (38, 32), (42, 33), (44, 34), (48, 31), (50, 29), (52, 27), (56, 26), (59, 23), (57, 18), (52, 16), (45, 13), (43, 13), (39, 20), (35, 27)]),
    ("West African craton", "craton", 2500, [(-17, 21), (-15, 27), (-8, 29.5), (-2, 28), (1, 24), (2, 20), (1, 14), (2, 10), (-1, 6), (-5, 5), (-8, 4.5), (-12, 7), (-15, 11), (-16.5, 14)]),
    ("Congo craton", "craton", 2500, [(14, 5), (20, 5), (26, 4), (30, 2), (30, -5), (29, -9), (25, -12), (20, -14), (15, -14), (13, -10), (12, -4), (12, 2)]),
    ("Kalahari craton", "craton", 2500, [(19, -31), (25, -31), (30, -29), (32, -24), (32, -18), (28, -16), (24, -18), (20, -20), (18, -24), (17, -28)]),
    ("Tanzania craton", "craton", 2600, [(31, -1), (35, -1), (36, -4), (35, -8), (32, -8), (31, -5)]),
    ("Amazonian craton", "craton", 2000, [(-72, 6), (-62, 9), (-55, 6), (-50, 2), (-48, -3), (-50, -10), (-55, -16), (-60, -17), (-63, -14), (-68, -12), (-72, -8), (-73, -2), (-74, 3)]),
    ("Sao Francisco craton", "craton", 2500, [(-46, -20), (-42, -21), (-39, -15), (-38, -10), (-40, -8), (-44, -10), (-46, -15)]),
    ("Rio de la Plata craton", "craton", 2000, [(-62, -37), (-58, -38), (-53, -33), (-55, -30), (-59, -30), (-62, -33)]),
    ("West Australian craton", "craton", 3000, [(114, -34), (118, -35), (123, -33), (124, -28), (122, -24), (121, -20), (118, -20), (114, -22), (113, -27)]),
    ("North Australian craton", "craton", 1800, [(126, -17), (128, -14), (131, -12), (136, -12), (137, -16), (139, -19), (137, -21), (132, -20), (128, -19)]),
    ("Gawler craton", "craton", 2500, [(132, -34), (136, -35), (138, -33), (137, -29), (134, -28), (131, -30)]),
    ("East Antarctic craton", "craton", 2500, [(-30, -82), (60, -84), (160, -82), (165, -72), (140, -66), (100, -66), (60, -67), (30, -69), (0, -70), (-20, -73), (-30, -78)]),
    # Young terranes: accreted in the Palaeozoic and after, and weak.
    ("Central Asian belt", "terrane", 400, [(56, 40), (56, 47), (58, 52), (61, 56), (68, 62), (80, 66), (86, 66), (88, 60), (88, 56), (92, 55), (100, 53), (106, 51.5), (110, 54), (118, 55), (125, 55), (132, 52), (135, 48), (130, 43), (125, 42), (120, 42.5), (112, 41.5), (107, 41), (104, 39), (98, 39), (92, 39.5), (90, 41), (86, 41.8), (82, 41.5), (78, 40.5), (75, 39.5), (70, 38), (65, 38), (60, 38)]),
    ("Tibetan terranes", "terrane", 200, [(72, 35), (74, 37.5), (78, 37), (82, 36.5), (87, 37.5), (90, 38), (92, 39.5), (98, 39), (104, 39), (104, 36), (104, 33), (103, 31), (103, 28), (102, 26), (100, 23), (98, 24), (97, 28), (92, 28), (88, 27.5), (84, 28.3), (80, 30), (76, 32), (73, 33)]),
    ("Tethyan belt", "terrane", 150, [(26, 36), (26, 42), (30, 42), (36, 42), (42, 42), (48, 43), (50, 40), (53, 37), (58, 38), (62, 36), (66, 38), (70, 38), (72, 35), (73, 33), (74, 30), (70, 27), (68, 23), (62, 25), (58, 25), (56, 26), (52, 27), (50, 29), (48, 31), (44, 34), (42, 37), (36, 37), (32, 36), (28, 36)]),
    ("Indochina", "terrane", 500, [(98, 24), (100, 23), (108, 22), (110, 20), (108, 12), (105, 9), (103, 1), (98, 4), (95, 10), (97, 17), (98, 20)]),
    # Old crust the Cordillera's orogenies reworked rather than built (Whitmeyer & Karlstrom
    # 2007): the Archean Wyoming province under the Laramide ranges, and the Proterozoic
    # Yavapai-Mazatzal crust under the Colorado Plateau, the southern Rockies and the eastern
    # Basin and Range, out to the Precambrian edge (the 0.706 line). Their orogenies, the
    # Laramide's roots and the Basin and Range's stretching are Earth's past events.
    ("Wyoming province", "terrane", 2700, [(-112.5, 41.5), (-105.5, 41), (-104, 42.5), (-104, 45.5), (-106.5, 47), (-111, 47), (-113.5, 45.5)]),
    ("Southwestern Laurentia (Yavapai-Mazatzal)", "terrane", 1700, [(-118, 34.5), (-117.5, 37.5), (-117, 41.5), (-112.5, 41.5), (-105.5, 41), (-104.5, 38), (-104, 36), (-105, 32), (-108, 31.5), (-111, 31.3), (-114.5, 32.3), (-116.5, 33.3)]),
    ("North American Cordillera", "terrane", 200, [(-117, 32), (-108, 31.5), (-105, 32), (-104, 36), (-105, 40), (-106, 44), (-112, 48), (-114, 50), (-117, 55), (-123, 60), (-130, 66), (-141, 69), (-150, 71), (-160, 71), (-168, 66), (-165, 60), (-155, 58), (-145, 60), (-135, 57), (-130, 52), (-125, 48), (-124, 42), (-122, 37), (-118, 33)]),
    ("Western and central Europe", "terrane", 350, [(-10, 36), (-9, 44), (-5, 48), (-6, 50), (-10, 52), (-8, 56), (-5, 59), (3, 60), (5, 62), (10, 64), (14, 68), (20, 70), (24, 69), (18, 66), (14, 62), (12, 58), (10, 56), (14, 54), (20, 52), (24, 50), (28, 48), (30, 46), (29, 41), (26, 40), (24, 38), (20, 40), (18, 40), (12, 38), (10, 37), (3, 37), (-5, 36)]),
    ("Tasmanides", "terrane", 400, [(140, -38), (146, -39), (150, -37), (153, -30), (153, -25), (149, -20), (145, -14), (142, -10), (141, -15), (140, -22), (139, -30), (139, -36)]),
    ("Andean terranes", "terrane", 200, [(-80, 10), (-72, 12), (-72, 6), (-74, 3), (-73, -2), (-72, -8), (-68, -12), (-63, -14), (-63, -22), (-64, -30), (-62, -37), (-62, -40), (-65, -45), (-68, -50), (-66, -55), (-75, -55), (-76, -45), (-74, -35), (-71, -25), (-70, -18), (-76, -14), (-81, -6)]),
]

# (name, age in Ma, width in km, crest as (lon, lat) vertices): when each belt last rose
# (the Alleghanian, ~300 Ma; the Uralian, ~300 Ma). The Laramide Rockies, which rose on
# old crust, are a collision in Earth's past events instead.
BELTS = [
    ("Appalachians", 300, 250, [(-86.5, 33.5), (-84, 35.2), (-81.5, 36.8), (-79, 38.8), (-77, 40.5), (-74.5, 42), (-72.5, 44), (-70, 45.8), (-67, 47), (-63, 47.5), (-58, 48.5)]),
    ("Urals", 300, 200, [(58, 50.5), (59, 53), (59.3, 56), (59.5, 59), (59.5, 62), (60.5, 65), (63, 67.5), (66, 68.5)]),
    # Closed with the Mongol-Okhotsk Ocean ~150 Ma: the Hangay, the Khentii, Transbaikalia.
    ("Mongol-Okhotsk belt", 150, 500, [(96, 46.5), (100, 47.2), (104, 47.8), (108, 48.6), (112, 50.2), (116, 51.6), (121, 52.6), (127, 53.4), (133, 54.2)]),
    # Paleozoic belts rebuilt by India's far-field push since ~20 Ma: the Gobi and Mongolian
    # Altai, the Russian Altai, the Western and Eastern Sayan.
    ("Altai-Sayan", 20, 300, [(103, 44.6), (99, 45.3), (95, 46.6), (91, 48.0), (88, 49.6), (88.5, 51.2), (91, 52.3), (95, 52.6), (99, 52.0), (102, 51.6)]),
]


def band(crest, width_km):
    """An outline `width_km` wide about the crest line, as (lon, lat) vertices."""
    c = np.array(crest, dtype=float)
    half = width_km / 2 / 111.2
    side = []
    for i in range(len(c)):
        a, b = c[max(i - 1, 0)], c[min(i + 1, len(c) - 1)]
        k = np.cos(np.radians(c[i, 1]))
        dx, dy = (b[0] - a[0]) * k, b[1] - a[1]
        n = np.array([-dy, dx]) / np.hypot(dx, dy)
        side.append((n[0] * half / k, n[1] * half))
    left = [tuple(p + d) for p, d in zip(c, side)]
    right = [tuple(p - d) for p, d in zip(c, side)]
    return left + right[::-1]


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    lat = 90 - (np.arange(H) + 0.5) * 180 / H
    lon = -180 + (np.arange(W) + 0.5) * 360 / W
    lo, la = np.meshgrid(lon, lat)
    pts = np.column_stack([lo.ravel(), la.ravel()])
    idx = np.zeros(W * H, np.uint8)
    for i, (_, _, _, ring) in enumerate(BLOCKS):
        inside = MPath(np.array(ring + [ring[0]], dtype=float)).contains_points(pts)
        idx[inside & (idx == 0)] = i + 1
    for j, (_, _, width, crest) in enumerate(BELTS):
        ring = band(crest, width)
        idx[MPath(np.array(ring + [ring[0]])).contains_points(pts)] = len(BLOCKS) + j + 1
    Image.fromarray(idx.reshape(H, W)).save(out / "earth_blocks_720x360.png")
    with open(out / "earth_blocks.csv", "w") as f:
        f.write("index,name,kind,age_ma\n")
        for i, (name, kind, age, _) in enumerate(BLOCKS):
            f.write(f"{i + 1},{name},{kind},{age}\n")
        for j, (name, age, _, _) in enumerate(BELTS):
            f.write(f"{len(BLOCKS) + j + 1},{name},belt,{age}\n")
    print(f"{len(BLOCKS) + len(BELTS)} blocks over {np.count_nonzero(idx)} cells")


if __name__ == "__main__":
    main()
