"""Continents at the end of drift runs: `masses.py DIR...`, each DIR the frames `drift_report`
wrote. Prints each run's masses of unstretched continental crust over 1 million km² (8-connected,
wrapping in longitude), largest first, in million km². Earth's at 1°: 126, 57, 14, 2."""
import glob
import os
import sys

import numpy as np
from scipy import ndimage

for d in sys.argv[1:]:
    f = sorted(glob.glob(os.path.join(d, "000_*.bin")))[0]
    w = int(os.path.basename(f)[:-4].split("_")[1])
    h = w // 2
    continent = np.fromfile(f, np.uint8).reshape(h, w, 3)[..., 1] > 0
    lat = 90 - (np.arange(h) + 0.5) * 180 / h
    area = np.cos(np.radians(lat))[:, None] * np.ones((1, w))
    area *= 510.1 / area.sum()
    label, n = ndimage.label(continent, structure=np.ones((3, 3)))
    for x, y in zip(label[:, 0], label[:, -1]):
        if x and y and x != y:
            label[label == y] = x
    sizes = sorted(ndimage.sum(area, label, index=np.arange(1, n + 1)), reverse=True)
    print(os.path.basename(os.path.normpath(d)), [round(v) for v in sizes if v > 1])
