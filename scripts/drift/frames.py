"""Paleo-maps of drift runs: `frames.py OUT.png DIR...`, each DIR the frames
`drift_report` wrote (every other 25-Myr frame, oldest first; one row per run). Continent
tan, ocean floor bluer the younger, plate edges white."""
import glob
import os
import sys

import numpy as np
from PIL import Image, ImageDraw

out, dirs = sys.argv[1], sys.argv[2:]
rows = []
for d in dirs:
    files = sorted(glob.glob(os.path.join(d, "*.bin")), key=lambda f: -int(os.path.basename(f).split("_")[0]))
    tiles = []
    for f in files[::2]:
        ma, w = (int(x) for x in os.path.basename(f)[:-4].split("_"))
        a = np.fromfile(f, np.uint8).reshape(w // 2, w, 3)
        owner, continent, age = a[..., 0].astype(int), a[..., 1] > 0, a[..., 2].astype(float)
        sea = np.stack([40 + 0 * age, 80 + age * 0.3, 160 - age * 0.3], -1)
        img = np.where(continent[..., None], np.array([150, 130, 80]), sea)
        img[(owner != np.roll(owner, 1, 0)) | (owner != np.roll(owner, 1, 1))] = [255, 255, 255]
        tile = Image.fromarray(img.astype(np.uint8)).resize((360, 180), Image.NEAREST)
        ImageDraw.Draw(tile).text((3, 2), f"{ma} Ma", fill="yellow")
        tiles.append(tile)
    rows.append(tiles)
sheet = Image.new("RGB", (max(len(r) for r in rows) * 362, len(rows) * 182), "black")
for y, r in enumerate(rows):
    for x, t in enumerate(r):
        sheet.paste(t, (x * 362, y * 182))
sheet.save(out)
