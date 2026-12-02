"""Earth's crust thickness for the known cases, from CRUST1.0.

usage: python3 -I make_crust.py CRUST1_MODEL_DIR OUT_DIR

CRUST1_MODEL_DIR holds CRUST1.0's `crust1.bnds` (Laske, Ma, Masters & Pasyanos 2013): for
each 1° cell, from 89.5°N and 179.5°W, longitude fastest, the tops of its nine layers in km
(water, ice, three sediment layers, three crystalline layers, then the Moho).

Writes `earth_crust_thickness_360x180.png`: the crust's thickness, sediments and crystalline
crust together (the top of the sediments down to the Moho; ice and water left out), 16-bit,
in units of 10 m, on a 360x180 equirectangular grid with pixel-centred cells, row 0 at the
north pole.
"""
import sys
from pathlib import Path

import numpy as np
from PIL import Image


def main():
    tops = np.loadtxt(Path(sys.argv[1]) / "crust1.bnds").reshape(180, 360, 9)
    thickness_km = tops[..., 2] - tops[..., 8]
    out = Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    Image.fromarray(np.round(thickness_km * 100).astype(np.uint16)).save(out / "earth_crust_thickness_360x180.png")
    print(f"crust {thickness_km.min():.1f}–{thickness_km.max():.1f} km")


if __name__ == "__main__":
    main()
