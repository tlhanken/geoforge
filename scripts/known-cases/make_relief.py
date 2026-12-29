"""Make the relief fixture from ETOPO1 at 1 arc-minute (NOAA, public domain).

Usage: python3 -I scripts/known-cases/make_relief.py ETOPO1.tif

ETOPO1.tif is the 21601×10801 16-bit uncompressed GeoTIFF of heights. Writes
`earth_relief_720x360.png`: metres from the lowest to the highest land within a square 20 km
across, sampled every 10.5 km and averaged geometrically over each half-degree cell, as
round(28 ln m) in 8 bits (steps of 3.6%); 0 where most of the cell is sea.
"""
import struct
import sys
from pathlib import Path

import numpy as np
from PIL import Image

KM_A_MINUTE = 1.853
WITHIN_KM = 20.0


def heights(path):
    """The heights, from the north-west, read from the TIFF's first directory."""
    with open(path, "rb") as f:
        magic, at = struct.unpack("<4sI", f.read(8))
        assert magic == b"II*\0", "a little-endian TIFF"
        f.seek(at)
        tags = {}
        for _ in range(struct.unpack("<H", f.read(2))[0]):
            tag, _, _, value = struct.unpack("<HHII", f.read(12))
            tags[tag] = value
        assert (tags[256], tags[257], tags[258] & 0xFFFF, tags[259] & 0xFFFF) == (21601, 10801, 16, 1)
        f.seek(tags[273])
        start = struct.unpack("<I", f.read(4))[0]
    return np.memmap(path, "<i2", "r", start, (10801, 21601))


def relief(z, width):
    height = width // 2
    out = np.full((height, width), np.nan)
    half = WITHIN_KM / 2 / KM_A_MINUTE
    columns = ((np.arange(width) + 0.5) * 21600 / width).astype(int)
    for y in range(height):
        lat = 90 - (y + 0.5) * 180 / height
        row = (90 - lat) * 60
        s = np.array(z[max(0, round(row - half)) : min(10800, round(row + half)) + 1, :21600], "i4")
        land = s > 0
        top, bottom = np.where(land, s, -32000).max(0), np.where(land, s, 32000).min(0)
        k = min(round(half / max(np.cos(np.radians(lat)), 0.02)), 2700)
        around = (columns[:, None] + np.arange(-k, k + 1)[None]) % 21600
        high, low, share = top[around].max(1), bottom[around].min(1), land.mean(0)[around].mean(1)
        out[y] = np.where((share >= 0.3) & (high > low), high - low, np.nan)
    return out


def main():
    fine = relief(heights(sys.argv[1]), 2160)
    cells = np.log(fine).reshape(360, 3, 720, 3).transpose(0, 2, 1, 3).reshape(360, 720, 9)
    n = np.isfinite(cells).sum(2)
    mean = np.where(n >= 5, np.nansum(cells, 2) / np.maximum(n, 1), 0.0)
    px = np.clip(np.rint(28 * mean), 0, 255).astype(np.uint8)
    out = Path(__file__).parents[2] / "packages/rust/libs/pipeline/pipeline/tests/fixtures/earth_relief_720x360.png"
    Image.fromarray(px).save(out, optimize=True)
    print(out, out.stat().st_size, "bytes; median", round(float(np.exp(np.median(mean[n >= 5])))), "m")


if __name__ == "__main__":
    main()
