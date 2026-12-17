"""Sea-floor error mask: the Earth case's height against ETOPO1 where Earth is under the sea,
half-degree. Prints the error by depth and by ocean-floor age, the regions with the largest
regional (~200 km) error, and writes a figure.  usage: sea_errmask.py OUT.png"""
import os
import sys
import numpy as np
from scipy import ndimage
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
KC = os.path.join(ROOT, 'target/known-cases/')
FX = os.path.join(ROOT, 'packages/rust/libs/pipeline/pipeline/tests/fixtures/')
H, W = 360, 720
r = lambda n: np.fromfile(KC + n + '.f32', '<f4').reshape(H, W).astype(float)
model = r('tectonics_elevation')
age = r('tectonics_crust_age')
thick = r('tectonics_crust_thickness')
real = np.array(Image.open(FX + 'earth_etopo1_720x360.png')).astype(float) - 12000.0
lat = 90 - (np.arange(H) + 0.5) * 0.5
lon = -180 + (np.arange(W) + 0.5) * 0.5
LA, LO = np.meshgrid(lat, lon, indexing='ij')
A = np.cos(np.radians(LA))
sea = (real < 0) & (np.abs(LA) <= 70)
e = np.where(sea, np.minimum(model, 0) - real, 0.0)


def smooth(v, m, sig_deg=1.8):
    s = sig_deg * 2
    num = ndimage.gaussian_filter(v * m * A, (s, s), mode=('nearest', 'wrap'))
    den = ndimage.gaussian_filter(m * A, (s, s), mode=('nearest', 'wrap'))
    return np.where(den > 1e-6, num / np.maximum(den, 1e-9), 0.0)


reg = np.where(sea, smooth(e, sea.astype(float)), 0.0)
wavg = lambda v, m: (v * A)[m].sum() / A[m].sum()
print(f'sea floor 70S-70N: mean |error| per cell {wavg(np.abs(e), sea):.0f} m; regional (~200 km) {wavg(np.abs(reg), sea):.0f} m; bias {wavg(e, sea):+.0f} m')
print(f'model mean depth {-wavg(np.minimum(model, 0), sea):.0f} m, Earth {-wavg(real, sea):.0f} m')
print(' Earth depth m    share  bias   |err|   model-land share')
for lo_, hi_ in [(0, 200), (200, 1000), (1000, 2000), (2000, 3000), (3000, 4000), (4000, 5000), (5000, 6000), (6000, 12000)]:
    m = sea & (-real >= lo_) & (-real < hi_)
    print(f' {lo_:5d}-{hi_:5d} {A[m].sum() / A[sea].sum():8.3f} {wavg(e, m):+6.0f} {wavg(np.abs(e), m):6.0f} {A[m & (model > 0)].sum() / A[m].sum():8.3f}')
oc = sea & (thick < 15)
print(' ocean-floor age Ma (crust < 15 km)   share  bias  |err|  model  Earth')
for lo_, hi_ in [(0, 5), (5, 20), (20, 50), (50, 80), (80, 120), (120, 160), (160, 1000)]:
    m = oc & (age >= lo_) & (age < hi_)
    print(f' {lo_:4d}-{hi_:4d} {A[m].sum() / A[oc].sum():30.3f} {wavg(e, m):+6.0f} {wavg(np.abs(e), m):6.0f} {-wavg(model, m):6.0f} {-wavg(real, m):6.0f}')
cm = sea & (thick >= 15)
print(f' continental crust under the sea: share {A[cm].sum() / A[sea].sum():.3f}, bias {wavg(e, cm):+.0f}, |err| {wavg(np.abs(e), cm):.0f}')

lab, n = ndimage.label((np.abs(reg) > 400) & sea, structure=np.ones((3, 3)))
for row in range(H):
    a, b = lab[row, 0], lab[row, -1]
    if a and b and a != b:
        lab[lab == b] = a
km2 = A * (0.5 * 111.2) ** 2
allvol = (np.abs(reg) * km2)[sea].sum()
spots = []
for k in range(1, n + 1):
    m = lab == k
    if km2[m].sum() < 1e5:
        continue
    spots.append((-(np.abs(reg) * km2)[m].sum(), k, m))
spots.sort(key=lambda s: s[0])
print(f'{len(spots)} regions over 400 m hold {100 * -sum(s[0] for s in spots) / allvol:.0f}% of the regional error')
print(' #   lat    lon  Mkm2 share   bias  Earth  model  age  box')
for i, (v, k, m) in enumerate(spots[:16]):
    a = km2[m].sum()
    la = (LA * km2)[m].sum() / a
    lo = np.degrees(np.arctan2((np.sin(np.radians(LO)) * km2)[m].sum(), (np.cos(np.radians(LO)) * km2)[m].sum()))
    ag = np.nanmedian(np.where(thick < 15, age, np.nan)[m]) if (thick < 15)[m].any() else np.nan
    print(f'{i + 1:2d} {la:5.1f} {lo:6.1f} {a / 1e6:5.2f} {100 * -v / allvol:4.0f}% {(reg * km2)[m].sum() / a:+6.0f} {(real * km2)[m].sum() / a:6.0f} {(np.minimum(model, 0) * km2)[m].sum() / a:6.0f} {ag:4.0f}  {LA[m].min():.0f}..{LA[m].max():.0f}N {LO[m].min():.0f}..{LO[m].max():.0f}E')

fig, axs = plt.subplots(2, 1, figsize=(10, 9.6), dpi=90)
ax = axs[0]
im = ax.imshow(np.where(sea, reg, np.nan), cmap='RdBu_r', vmin=-1500, vmax=1500, extent=[-180, 180, -90, 90])
ax.imshow(np.where(real >= 0, 1.0, np.nan), cmap='Greys', vmin=0, vmax=2.5, extent=[-180, 180, -90, 90])
for i, (v, k, m) in enumerate(spots[:16]):
    a = km2[m].sum()
    la = (LA * km2)[m].sum() / a
    lo = np.degrees(np.arctan2((np.sin(np.radians(LO)) * km2)[m].sum(), (np.cos(np.radians(LO)) * km2)[m].sum()))
    ax.text(lo, la, str(i + 1), fontsize=9, ha='center', va='center', weight='bold')
ax.set_title(f'Sea floor, regional error (~200 km), model minus Earth: red too shallow, blue too deep; |err| {wavg(np.abs(reg), sea):.0f} m')
plt.colorbar(im, ax=ax, shrink=0.8, label='m')
ax = axs[1]
im = ax.imshow(np.where(sea, e, np.nan), cmap='RdBu_r', vmin=-2000, vmax=2000, extent=[-180, 180, -90, 90])
ax.imshow(np.where(real >= 0, 1.0, np.nan), cmap='Greys', vmin=0, vmax=2.5, extent=[-180, 180, -90, 90])
ax.set_title(f'Sea floor, per-cell error; |err| {wavg(np.abs(e), sea):.0f} m')
plt.colorbar(im, ax=ax, shrink=0.8, label='m')
plt.tight_layout()
plt.savefig(sys.argv[1])
