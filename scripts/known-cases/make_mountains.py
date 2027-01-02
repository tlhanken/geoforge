"""Make the mountains fixture from Terrain Tiles on AWS (terms and sources in THIRD_PARTY.md).

Usage: python3 -I scripts/known-cases/make_mountains.py TILES

TILES is a directory to keep the tiles in (zoom 6, rows 12 to 45, some 150 MB); those there are not
fetched again. Writes `earth_mountains_2048x1024.png`, two 8-bit pictures one below the other: the mean
height of the land as round(m / 35) + 1, 0 at sea, and the metres from the lowest to the highest land
within a square 20 km across as round(28 ln m), what is under 150 m as 100.
"""
import concurrent.futures
import sys
import urllib.request
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

URL = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/6/{}/{}.png"
ROWS, COLUMNS, SIDE = range(12, 46), 64, 256
AROUND = COLUMNS * SIDE
W, H, FINE = 2048, 1024, 8
CELL_KM = 20015.0 / (H * FINE)
WITHIN_KM = 20.0


def fetch(at):
    x, y, path = at
    if not path.exists():
        path.write_bytes(urllib.request.urlopen(URL.format(x, y), timeout=60).read())


def mercator(tiles):
    """The heights of every tile, in one sheet."""
    wanted = [(x, y, tiles / f"{x}_{y}.png") for y in ROWS for x in range(COLUMNS)]
    with concurrent.futures.ThreadPoolExecutor(16) as pool:
        list(pool.map(fetch, wanted))
    sheet = np.empty((len(ROWS) * SIDE, AROUND), "f4")
    for x, y, path in wanted:
        rgb = np.asarray(Image.open(path).convert("RGB")).astype("f4")
        top = (y - ROWS[0]) * SIDE
        sheet[top : top + SIDE, x * SIDE : (x + 1) * SIDE] = rgb @ np.array([256, 1, 1 / 256], "f4") - 32768
    return sheet


def even(sheet):
    """The sheet with its rows evenly spaced in latitude; sea where it has none."""
    rows = H * FINE
    s = np.sin(np.radians(90 - (np.arange(rows) + 0.5) * 180 / rows))
    y = (0.5 - np.log((1 + s) / (1 - s)) / (4 * np.pi)) * AROUND - ROWS[0] * SIDE
    has = (y > 1) & (y < len(sheet) - 2)
    out = np.full((rows, AROUND), -1.0, "f4")
    at = [np.repeat(y[has][:, None] - 0.5, AROUND, 1), np.repeat(np.arange(AROUND)[None], has.sum(), 0)]
    out[has] = ndimage.map_coordinates(sheet, at, order=1)
    return out


def relief(ground):
    low, high = np.where(ground >= 0, ground, 9e9), np.where(ground >= 0, ground, -9e9)
    out = np.zeros((H, W), "f4")
    for r in range(H):
        across = np.cos(np.radians(90 - (r + 0.5) * 180 / H))
        wide = min(max(1, round(WITHIN_KM / CELL_KM / max(across, 0.05))), 801)
        rows = slice(r * FINE, (r + 1) * FINE)
        least = ndimage.minimum_filter1d(low[rows].min(0), wide, mode="wrap")[FINE // 2 :: FINE]
        most = ndimage.maximum_filter1d(high[rows].max(0), wide, mode="wrap")[FINE // 2 :: FINE]
        out[r] = np.where(most > least, most - least, 0)
    return out


def main():
    ground = even(mercator(Path(sys.argv[1])))
    mean, steep = ground.reshape(H, FINE, W, FINE).mean((1, 3)), relief(ground)
    land = mean >= 0
    above = np.where(land, np.minimum(1 + np.round(mean / 35), 255), 0)
    below = np.where(land, np.where(steep < 150, 100, np.round(28 * np.log(np.maximum(steep, 1)))), 0)
    out = Path(__file__).parents[2] / "packages/rust/libs/pipeline/pipeline/tests/fixtures/earth_mountains_2048x1024.png"
    Image.fromarray(np.vstack([above, below]).astype("u1")).save(out, optimize=True)


main()
