"""Coast distance to plate boundaries, and continental fill of plates."""
import sys, json
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from world import load
for wd in sys.argv[1:]:
    d, f = load(wd)
    el = f('elevation'); H, W = el.shape; R = 6371.0
    s = max(1, W // 720)
    pl = f('plates', '<u4')[::s, ::s] if True else None
    ct = f('crust_type', '<u1')[::s, ::s]
    el = el[::s, ::s]; h, w = el.shape
    lat = np.radians(90 - (np.arange(h) + 0.5) * 180 / h); lon = np.radians(-180 + (np.arange(w) + 0.5) * 360 / w)
    LA, LO = np.meshgrid(lat, lon, indexing='ij'); A = np.cos(LA)
    xyz = np.stack([np.cos(LA) * np.cos(LO), np.cos(LA) * np.sin(LO), np.sin(LA)], -1)
    land = el > 0
    nb = lambda m: np.roll(m, 1, 0) | np.roll(m, -1, 0) | np.roll(m, 1, 1) | np.roll(m, -1, 1)
    coast = ~land & nb(land)
    bnd = (pl != np.roll(pl, 1, 0)) | (pl != np.roll(pl, 1, 1))
    dd, _ = cKDTree(xyz[bnd]).query(xyz[coast]); dk = 2 * np.arcsin(np.clip(dd / 2, 0, 1)) * R
    q = np.percentile(dk, [10, 25, 50, 75, 90])
    print(wd[-14:], 'coast→boundary km pct10/25/50/75/90', q.round(0), ' frac<300', round(float((dk < 300).mean()), 2))
    cont = ct == 1 if ct.max() <= 2 else None
    vals = np.unique(ct); print('  crust_type values', vals[:6])
    cont = ct == vals[-1] if cont is None else cont
    fills = []
    for p in np.unique(pl):
        m = pl == p; a = A[m].sum()
        fills.append((a / A.sum(), A[m & land].sum() / a))
    fills.sort(reverse=True)
    print('  plates (area share, land fill):', ' '.join(f'{a:.2f}/{c:.2f}' for a, c in fills[:12]))
