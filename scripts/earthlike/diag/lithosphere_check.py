"""How much of the Earth case's height error a lithosphere or a mantle term could remove, at
most: the error at seismic stations against their measured lithosphere thickness (Hoggard et
al. 2021) and continental residual topography (Stephenson et al. 2024), both from the
pointwise file of github.com/sstephenson2/global-residual-topography (MIT,
POINTWISE_RESIDUAL_ELEVATION/res_topo_pointwise.csv). A perfect term in either can remove no
more than a straight-line fit of the error on it removes.
Usage: python3 -I lithosphere_check.py PATH_TO_res_topo_pointwise.csv [elev.f32]"""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import csv, sys, collections
import numpy as np
from PIL import Image
H, W = 360, 720
KC, FX = _G + 'target/known-cases/', _G + 'packages/rust/libs/pipeline/pipeline/tests/fixtures/'
real = np.array(Image.open(FX + 'earth_etopo1_720x360.png')).astype(float) - 12000
model = np.fromfile(sys.argv[2] if len(sys.argv) > 2 else KC + 'tectonics_elevation.f32', '<f4').reshape(H, W).astype(float)
plain = np.fromfile(KC + 'tectonics_crustal_isostasy.f32', '<f4').reshape(H, W).astype(float)
rows = list(csv.DictReader(open(sys.argv[1])))
num = lambda k: np.array([float(r[k]) if r[k] not in ('', 'nan') else np.nan for r in rows])
lon, lat, lab, res = (num('lon') + 180) % 360 - 180, num('lat'), num('tl'), num('residual_topography') * 1000
i, j = np.clip(((90 - lat) / 0.5).astype(int), 0, H - 1), np.clip(((lon + 180) / 0.5).astype(int), 0, W - 1)
ok = np.isfinite(lab) & np.isfinite(plain[i, j]) & (real[i, j] > 0) & (np.abs(lat) < 60)


def bins(deg, least):
    key = np.floor(lat / deg).astype(int) * 1000 + np.floor(lon / deg).astype(int)
    groups = collections.defaultdict(list)
    for n in np.nonzero(ok)[0]:
        groups[key[n]].append(n)
    return [np.array(v) for v in groups.values() if len(v) >= least]


cells = lambda sel, a: np.array([a[i[s], j[s]].mean() for s in sel])
median = lambda sel, a: np.array([np.median(a[s]) for s in sel])
sel = bins(1, 1)
L, need, have = median(sel, lab), cells(sel, real) - cells(sel, plain), cells(sel, model) - cells(sel, plain)
print(f'{len(sel)} one-degree bins with stations on land, 60°S-60°N')
print('lithosphere km   bins   Earth beyond crust   model beyond crust   (median, m)')
for a, b in ((0, 60), (60, 75), (75, 90), (90, 110), (110, 130), (130, 150), (150, 170), (170, 190), (190, 210), (210, 300)):
    m = (L >= a) & (L < b)
    print(f'{a:5d}-{b:<5d}      {m.sum():5d}   {np.median(need[m]):17.0f}   {np.median(have[m]):18.0f}')
print('\nscale  bins  mean|error|  after a fit on lithosphere  after a fit on residual topography')
for deg in (1, 3, 5, 10):
    sel = bins(deg, 1 if deg == 1 else 3)
    err, L, R = cells(sel, real) - cells(sel, model), median(sel, lab), median(sel, res)
    fit = lambda x: np.abs(err - np.polyval(np.polyfit(x, err, 1), x)).mean()
    print(f'{deg:4d}°  {len(sel):5d}  {np.abs(err).mean():10.0f}  {fit(L):26.0f}  {fit(R):34.0f}')
