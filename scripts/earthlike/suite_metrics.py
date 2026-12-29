"""Metrics of generated Earth-archetype worlds: hypsometry, drainage, inland rise."""
import sys, json, glob
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from world import load

BINS = [0, 250, 500, 1000, 1500, 2000, 5000]
# Hypsometry of land between 60°S and 60°N, in these bands (m).
HYPS = [0, 200, 500, 1000, 2000, 4000, 1e9]

def metrics(wd):
    d, f = load(wd)
    el = f('elevation'); ws = f('watersheds', '<u4')
    H, W = el.shape; R = 6371.0
    lat = np.radians(90 - (np.arange(H) + 0.5) * 180 / H); lon = np.radians(-180 + (np.arange(W) + 0.5) * 360 / W)
    area = (np.cos(lat) * (np.pi / H) * (2 * np.pi / W) * R * R)[:, None] * np.ones((1, W))
    land = el > 0
    lab, n = ndimage.label(land, structure=[[0, 1, 0], [1, 1, 1], [0, 1, 0]])
    for i in range(H):
        a, b = lab[i, 0], lab[i, -1]
        if a and b and a != b: lab[lab == b] = a
    sizes = np.bincount(lab.ravel(), weights=area.ravel())
    m = land & (ws > 0)
    ks, inv = np.unique(ws[m], return_inverse=True); ba = np.bincount(inv, weights=area[m]); bo = np.argsort(-ba)
    tot = area[land].sum()
    mid = land & (np.abs(lat)[:, None] < np.radians(60))
    bands = [100 * area[mid & (el >= a) & (el < b)].sum() / area[mid].sum() for a, b in zip(HYPS, HYPS[1:])]
    shares = []
    for i in bo[:3]:
        big = ws == ks[i]
        c = np.bincount(lab[big & land].ravel(), weights=area[big & land]).argmax()
        shares.append(ba[i] / sizes[c])
    LA, LO = np.meshgrid(lat, lon, indexing='ij')
    s = max(1, W // 720)
    el2, LA2, LO2, land2 = el[::s, ::s], LA[::s, ::s], LO[::s, ::s], land[::s, ::s]
    xyz = np.stack([np.cos(LA2) * np.cos(LO2), np.cos(LA2) * np.sin(LO2), np.sin(LA2)], -1)
    coast = ~land2 & (np.roll(land2, 1, 0) | np.roll(land2, -1, 0) | np.roll(land2, 1, 1) | np.roll(land2, -1, 1))
    band = land2 & (np.abs(LA2) < np.radians(60))
    dist, _ = cKDTree(xyz[coast]).query(xyz[band]); dist = 2 * np.arcsin(np.clip(dist / 2, 0, 1)) * R
    w = np.cos(LA2[band]); e = el2[band]
    prof = [float(np.average(e[(dist >= a) & (dist < b)], weights=w[(dist >= a) & (dist < b)])) if ((dist >= a) & (dist < b)).any() else float('nan') for a, b in zip(BINS, BINS[1:])]
    pv = f('provinces', '<u4')[::s, ::s]
    T = json.load(open(d + '/provinces.json'))['body']['data']
    act_k = {int(k) for k, v in T.items() if v['kind'] in ('volcanic_arc', 'collision_orogen', 'orogenic_plateau', 'ocean_trench', 'forearc_basin', 'accretionary_wedge')}
    act = np.isin(pv, list(act_k))
    if act.any():
        da, _ = cKDTree(xyz[act]).query(xyz[coast]); da = 2 * np.arcsin(np.clip(da / 2, 0, 1)) * R
        active_coast = float((da < 400).mean())
    else:
        active_coast = 0.0
    return {
        'active_coast': active_coast,
        'land': tot / (4 * np.pi * R * R),
        'above1km': area[land & (el > 1000)].sum() / tot,
        'mean_land': float(np.average(el[land], weights=area[land])),
        'basins_Mkm2': [round(ba[i] / 1e6, 1) for i in bo[:5]],
        'largest_of_land': ba[bo[0]] / tot,
        'largest_of_continent': shares[0],
        'top3_of_continent': shares,
        'continents_Mkm2': [round(x / 1e6, 1) for x in sorted(sizes[1:], reverse=True)[:3]],
        'inland_profile': prof,
        'bands': bands,
        'mean_land_60': float(np.average(el[mid], weights=area[mid])),
    }

if __name__ == '__main__':
    out = {wd: metrics(wd) for wd in sys.argv[1:]}
    json.dump(out, sys.stdout, default=float)
