"""Earth heightmap: real (ETOPO1) vs the model on Earth's plates, and their difference."""
import sys, numpy as np
ROOT = __import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__file__), '..', '..'))
from PIL import Image
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
H, W = 360, 720
KC = __import__('os').path.join(ROOT, 'target/known-cases/'); FX = __import__('os').path.join(ROOT, 'packages/rust/libs/pipeline/pipeline/tests/fixtures/')
model = np.fromfile(KC + 'tectonics_elevation.f32', '<f4').reshape(H, W)
real = np.array(Image.open(FX + 'earth_etopo1_720x360.png')).astype(np.float32) - 12000
out = sys.argv[1]
# One colour scale for both: blues below sea level, greens to browns to white above.
sea = plt.cm.Blues_r(np.linspace(0.15, 0.85, 128)); land = plt.cm.terrain(np.linspace(0.25, 1.0, 128))
cmap = LinearSegmentedColormap.from_list('topo', np.vstack([sea, land]))
norm = TwoSlopeNorm(vmin=-7000, vcenter=0, vmax=6000)
ext = [-180, 180, -90, 90]
for name, z in (('real', real), ('model', model)):
    fig = plt.figure(figsize=(14, 7.2)); ax = fig.add_axes([0, 0, 1, 1]); ax.axis('off')
    ax.imshow(z, cmap=cmap, norm=norm, extent=ext, interpolation='nearest'); fig.savefig(f'{out}/height_{name}.png', dpi=100); plt.close(fig)
d = model - real
fig = plt.figure(figsize=(14, 7.2)); ax = fig.add_axes([0, 0, 1, 1]); ax.axis('off')
ax.imshow(np.where((real > 0) | (model > 0), d, np.nan), cmap='RdBu_r', vmin=-2000, vmax=2000, extent=ext, interpolation='nearest')
ax.set_facecolor('#d9d9d9'); fig.savefig(f'{out}/height_diff.png', dpi=100); plt.close(fig)
# Shared colour bar strips.
for name, cm, nm, ticks in (('cbar_height', cmap, norm, [-6000, -4000, -2000, 0, 1000, 2000, 4000, 6000]), ('cbar_diff', plt.get_cmap('RdBu_r'), plt.Normalize(-2000, 2000), [-2000, -1000, 0, 1000, 2000])):
    fig, ax = plt.subplots(figsize=(8, 0.6)); fig.subplots_adjust(bottom=0.5, top=0.95, left=0.03, right=0.97)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=nm, cmap=cm), cax=ax, orientation='horizontal', ticks=ticks); cb.ax.tick_params(labelsize=9); cb.set_label('m', fontsize=9)
    fig.savefig(f'{out}/{name}.png', dpi=110); plt.close(fig)
# Hypsometry of land, 60S-60N.
lat = 90 - (np.arange(H) + 0.5) * 0.5; A = np.cos(np.radians(lat))[:, None] * np.ones((1, W)); band = np.abs(lat)[:, None] * np.ones((1, W)) < 60
bins = np.arange(-6000, 6001, 250)
fig, ax = plt.subplots(figsize=(8, 3.4))
for z, lab, c in ((real, 'Earth (ETOPO1)', '#2a6fdb'), (model, 'Model on Earth\'s plates', '#e8590c')):
    h, _ = np.histogram(z[band], bins=bins, weights=A[band]); ax.plot((bins[:-1] + bins[1:]) / 2, h / h.sum() * 100, label=lab, color=c, lw=2)
ax.set_xlabel('height (m)'); ax.set_ylabel('% of surface, 60°S–60°N'); ax.legend(frameon=False); ax.grid(alpha=0.3); ax.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig(f'{out}/hypsometry.png', dpi=110); plt.close(fig)
# Summary numbers.
m = band
def stats(sel):
    e = (model - real)[sel]; w = A[sel]
    return dict(rmse=float(np.sqrt((w * e * e).sum() / w.sum())), mae=float((w * np.abs(e)).sum() / w.sum()), bias=float((w * e).sum() / w.sum()), corr=float(np.corrcoef(model[sel], real[sel])[0, 1]))
lnd = m & ((real > 0) | (model > 0))
import json
res = {'all': stats(m), 'land': stats(lnd), 'ocean': stats(m & (real < -1000) & (model < -1000))}
for z, k in ((real, 'real'), (model, 'model')):
    L = (z > 0) & m
    res[k] = {'land_share': float(A[(z > 0)].sum() / A.sum()), 'mean_land': float((A * z)[L].sum() / A[L].sum()), 'above1k_of_land': float(A[L & (z > 1000)].sum() / A[L].sum()), 'above2k_of_land': float(A[L & (z > 2000)].sum() / A[L].sum()), 'mean_ocean': float((A * z)[(z < 0) & m].sum() / A[(z < 0) & m].sum())}
json.dump(res, open(f'{out}/height_stats.json', 'w'), indent=1); print(json.dumps(res, indent=1))
