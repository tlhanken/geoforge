import sys, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from world import load
from PIL import Image
d, f = load(sys.argv[1]); el = f('elevation'); pl = f('plates', '<u4'); ws = f('watersheds', '<u4')
H, W = el.shape
def cm(e):
    stops = [(0, (70, 120, 60)), (300, (120, 160, 80)), (700, (200, 190, 110)), (1200, (170, 120, 70)), (2000, (130, 90, 60)), (3500, (240, 240, 240))]
    out = np.zeros(e.shape + (3,)); xs = [s[0] for s in stops]
    for c in range(3): out[..., c] = np.interp(e, xs, [s[1][c] for s in stops])
    return out
land = el > 0
img = np.zeros((H, W, 3)); img[land] = cm(el[land]); img[~land] = (25, 50, 100)
area = np.cos(np.radians(90 - (np.arange(H) + 0.5) * 180 / H))[:, None] * np.ones((1, W))
m = land & (ws > 0); ks, inv = np.unique(ws[m], return_inverse=True); ba = np.bincount(inv, weights=area[m]); bo = np.argsort(-ba)
for i, c in zip(bo[:5], [(255, 60, 60), (255, 200, 0), (60, 200, 255), (255, 0, 255), (0, 255, 120)]):
    mm = ws == ks[i]; img[mm] = img[mm] * 0.55 + np.array(c) * 0.45
b = (pl != np.roll(pl, 1, 0)) | (pl != np.roll(pl, 1, 1)); img[b] = (255, 255, 255)
Image.fromarray(img.astype(np.uint8)).resize((1400, 700)).save(sys.argv[2])
