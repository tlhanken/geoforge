"""Inland profiles of several fields, split by whether the nearest coast is active."""
import sys, json
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from world import load
BINS = [0, 250, 500, 1000, 1500, 2000, 5000]
def run(wd):
    d, f = load(wd)
    el = f('elevation'); H, W = el.shape; R = 6371.0
    s = max(1, W // 720)
    lat = np.radians(90 - (np.arange(H) + 0.5) * 180 / H); lon = np.radians(-180 + (np.arange(W) + 0.5) * 360 / W)
    LA, LO = np.meshgrid(lat, lon, indexing='ij'); LA, LO = LA[::s, ::s], LO[::s, ::s]
    fields = {'elev': el, 'thick': f('crust_thickness'), 'ttage': f('thermotectonic_age')}
    fields = {k: v[::s, ::s] for k, v in fields.items()}
    land = fields['elev'] > 0
    xyz = np.stack([np.cos(LA) * np.cos(LO), np.cos(LA) * np.sin(LO), np.sin(LA)], -1)
    coast = ~land & (np.roll(land, 1, 0) | np.roll(land, -1, 0) | np.roll(land, 1, 1) | np.roll(land, -1, 1))
    pv = f('provinces', '<u4')[::s, ::s]
    T = json.load(open(d + '/provinces.json'))['body']['data']
    act_k = {int(k) for k, v in T.items() if v['kind'] in ('volcanic_arc', 'collision_orogen', 'orogenic_plateau', 'ocean_trench', 'forearc_basin', 'accretionary_wedge')}
    act = np.isin(pv, list(act_k))
    da, _ = cKDTree(xyz[act]).query(xyz[coast]); cact = 2 * np.arcsin(np.clip(da / 2, 0, 1)) * R < 400
    band = land & (np.abs(LA) < np.radians(60))
    dd, idx = cKDTree(xyz[coast]).query(xyz[band]); dist = 2 * np.arcsin(np.clip(dd / 2, 0, 1)) * R
    w = np.cos(LA[band]); near_act = cact[idx]
    out = {}
    for name in ('elev', 'thick', 'ttage'):
        e = fields[name][band]
        for tag, sel in (('all', np.ones_like(near_act)), ('pas', ~near_act), ('act', near_act)):
            row = []
            for a, b in zip(BINS, BINS[1:]):
                m = sel & (dist >= a) & (dist < b)
                row.append(float(np.average(e[m], weights=w[m])) if m.sum() > 20 else float('nan'))
            out[f'{name}-{tag}'] = row
    out['frac_area_by_bin'] = [float(w[(dist >= a) & (dist < b)].sum() / w.sum()) for a, b in zip(BINS, BINS[1:])]
    return out
for wd in sys.argv[1:]:
    print(wd)
    for k, v in run(wd).items():
        print(f'  {k:12s}', ' '.join(f'{x:7.2f}' if k.startswith('frac') else f'{x:7.0f}' for x in v))
