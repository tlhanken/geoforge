"""Band-passed relief of interior land: std of elevation between smoothing scales."""
import sys, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from world import load
import cv2
from scipy.spatial import cKDTree
for wd in [a for a in sys.argv[1:] if not a.startswith('--')]:
    d, f = load(wd); el = f('elevation').astype(np.float32); H, W = el.shape
    s = max(1, W // 720); el = el[::s, ::s]; h, w = el.shape
    land = el > 0
    lat = np.radians(90 - (np.arange(h) + 0.5) * 180 / h)
    # smooth on land only (normalised), scale in km at the equator (approx; restrict to |lat|<50)
    km_per_px = 40030 / w
    def sm(x, km):
        k = int(round(km / km_per_px)) | 1
        num = cv2.GaussianBlur(np.where(land, x, 0).astype(np.float32), (0, 0), k / 2.355)
        den = cv2.GaussianBlur(land.astype(np.float32), (0, 0), k / 2.355)
        return num / np.maximum(den, 1e-3)
    LA = np.repeat(lat[:, None], w, 1)
    xyz = np.stack([np.cos(LA) * np.cos(np.linspace(-np.pi, np.pi, w)[None, :]), np.cos(LA) * np.sin(np.linspace(-np.pi, np.pi, w)[None, :]), np.sin(LA)], -1)
    nb = lambda m: np.roll(m, 1, 0) | np.roll(m, -1, 0) | np.roll(m, 1, 1) | np.roll(m, -1, 1)
    coast = ~land & nb(land)
    dd, _ = cKDTree(xyz[coast]).query(xyz); dist = 2 * np.arcsin(np.clip(dd / 2, 0, 1)) * 6371
    sel = land & (np.abs(LA) < np.radians(50)) & (dist > 400)
    import json
    pv = f('provinces', '<u4')[::s, ::s]; T = json.load(open(d + '/provinces.json'))['body']['data']
    kinds = {int(k): v['kind'] for k, v in T.items()}
    stab = np.isin(pv, [k for k, v in kinds.items() if v in ('craton', 'platform', 'paleo_orogen', 'intracratonic_basin', 'basement_uplift')])
    if len(sys.argv) > 1 and '--stable' in sys.argv: sel &= stab
    kk = np.vectorize(lambda x: kinds.get(int(x), 'none'))(pv[sel]); u, c = np.unique(kk, return_counts=True)
    print('   ', ' '.join(f'{a}:{b/c.sum():.2f}' for a, b in sorted(zip(u, c), key=lambda t: -t[1])[:8]))
    scales = [100, 300, 1000, 3000]
    S = [el] + [sm(el, k) for k in scales]
    out = []
    for a, b, lab in zip(S, S[1:], ['<100', '100-300', '300-1000', '1000-3000']):
        x=(a-b)[sel]; out.append(f'{lab}:{np.std(x):5.0f}/{1.4826*np.median(np.abs(x-np.median(x))):4.0f}')
    print(wd[-12:], ' '.join(out), f' interior mean {el[sel].mean():5.0f}')
