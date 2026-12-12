"""The heights beyond the crust's own isostasy, Earth's and the model's, against continental
residual topography (Stephenson et al. 2024, MIT: github.com/sstephenson2/global-residual-topography,
BINNED_RESIDUAL_ELEVATION/binned_res_topo_1_deg.dat), at several scales.
Usage: python3 -I residual_test.py PATH_TO_binned_res_topo_1_deg.dat [elev.f32]"""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import sys, numpy as np
from PIL import Image
H, W = 360, 720
KC, FX = _G + 'target/known-cases/', _G + 'packages/rust/libs/pipeline/pipeline/tests/fixtures/'
real = np.array(Image.open(FX + 'earth_etopo1_720x360.png')).astype(float) - 12000
model = np.fromfile(sys.argv[2] if len(sys.argv) > 2 else KC + 'tectonics_elevation.f32', '<f4').reshape(H, W).astype(float)
plain = np.fromfile(KC + 'tectonics_crustal_isostasy.f32', '<f4').reshape(H, W).astype(float)
b = np.loadtxt(sys.argv[1])
lon, lat, res, err = (b[:, 0] + 180) % 360 - 180, b[:, 1], b[:, 3] * 1000, b[:, 4] * 1000
i, j = np.clip(((90 - lat) / 0.5).astype(int), 0, H - 2), np.clip(((lon + 180) / 0.5).astype(int), 0, W - 2)
cell = lambda a: (a[i, j] + a[i + 1, j] + a[i, j + 1] + a[i + 1, j + 1]) / 4
E, M, P = cell(real), cell(model), cell(plain)
ok = (E > 0) & (np.abs(lat) < 60) & (err < 800) & np.isfinite(P)
print(f'{ok.sum()} one-degree bins on land with residual topography known to 800 m')
print(' scale  bins  r(obs, Earth beyond crust)  r(obs, model beyond crust)  |Earth-model|  error if the model\'s support matched obs (fit)')
for deg in (1, 3, 5, 10):
    key = np.floor(lat / deg).astype(int) * 1000 + np.floor(lon / deg).astype(int)
    X, Ye, Ym = [], [], []
    for k in np.unique(key[ok]):
        m = ok & (key == k)
        if deg > 1 and m.sum() < 3:
            continue
        X.append(res[m].mean()); Ye.append((E - P)[m].mean()); Ym.append((M - P)[m].mean())
    X, Ye, Ym = map(np.array, (X, Ye, Ym))
    fit = np.polyval(np.polyfit(X, Ye, 1), X)
    print(f'{deg:4d}°  {len(X):5d}  {np.corrcoef(X, Ye)[0, 1]:+26.2f}  {np.corrcoef(X, Ym)[0, 1]:+26.2f}  {np.abs(Ye - Ym).mean():12.0f}  {np.abs(Ye - fit).mean():8.0f}')
