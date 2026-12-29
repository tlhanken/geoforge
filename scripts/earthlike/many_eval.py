"""Land 60S-60N by height band in many worlds (many.sh), against Earth's.

usage: MANY_DIR=DIR python3 many_eval.py SEEDS LABEL...   (SEEDS comma-separated)

For each label: the per-world L1 distance of the bands from Earth's (mean, median and its
standard error: worlds differ by their plates, so one seed says little), the bands averaged
over the worlds and their L1, the share of land in active settings (belts, plateaus, arcs,
basement uplifts, forelands, rifts; Earth's plates 30%), and the sea's level as ocean-floor
age sets it (the model's own on Earth's plates stands at -27 m by this measure).
"""
import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(__file__))
from world import load  # noqa: E402

OUT = os.environ.get('MANY_DIR', '/tmp')
EDGES = [0, 200, 500, 1000, 2000, 4000, 1e9]
REF = np.array(json.load(open(os.path.join(os.path.dirname(__file__), 'earth_reference.json')))['bands'])
ACTIVE = {'collision_orogen', 'orogenic_plateau', 'volcanic_arc', 'forearc_basin', 'backarc_basin', 'basement_uplift', 'foreland_basin', 'accretionary_wedge', 'continental_rift'}


def gdh1(t):
    return np.where(t < 20, 2600 + 365 * np.sqrt(t), 5651 - 2473 * np.exp(-0.0278 * t))


def world(path):
    d, f = load(path)
    z = f('elevation').astype(float)
    h, w = z.shape
    lat = 90 - (np.arange(h) + 0.5) * 180 / h
    area = np.cos(np.radians(lat))[:, None] * np.ones((1, w))
    land = (z >= 0) & (np.abs(lat)[:, None] <= 60)
    bands = np.array([100 * area[land & (z >= a) & (z < b)].sum() / area[land].sum() for a, b in zip(EDGES, EDGES[1:])])
    table = json.load(open(d + '/provinces.json'))['body']['data']
    kinds = np.vectorize(lambda o: table.get(str(o), {}).get('kind', ''))(f('provinces', '<u4'))
    active = area[land & np.isin(kinds, list(ACTIVE))].sum() / area[land].sum()
    age, crust, rough = f('crust_age').astype(float), f('crust_type', '<u1'), f('rough_elevation').astype(float)
    ocean = crust == 0
    far = ocean & (ndimage.distance_transform_edt(ocean) * 40030 / w > 800)
    sea = float(np.median((-gdh1(age) + 380 * np.minimum(np.sqrt(age / 100), 1.4) - rough)[far]))
    return bands, active, sea


def main():
    seeds = sys.argv[1].split(',')
    for label in sys.argv[2:]:
        rows = [world(f'{OUT}/{label}-{s}') for s in seeds]
        bands = np.array([r[0] for r in rows])
        l1 = np.abs(bands - REF).sum(axis=1)
        mean = bands.mean(axis=0)
        print(f'{label:6s} L1 per world {l1.mean():4.1f} (median {np.median(l1):4.1f}, se {l1.std() / np.sqrt(len(l1)):.1f}) | bands ' + ' '.join(f'{x:4.1f}' for x in mean)
              + f' (L1 {np.abs(mean - REF).sum():4.1f}) | active {np.mean([r[1] for r in rows]):.3f} | sea {np.mean([r[2] for r in rows]):+4.0f} m')
        print('       ' + ' '.join(f'{x:.0f}' for x in l1))
    print('earth  bands ' + ' '.join(f'{x:4.1f}' for x in REF))


if __name__ == '__main__':
    main()
