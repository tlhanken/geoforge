"""Mean heights of named regions on Earth's real plates, the model against ETOPO1.

    KNOWN_CASES_DUMP=1 cargo test --release -p geoforge-pipeline --test known_cases tectonics_known_cases
    python3 -I scripts/known-cases/regions.py target/known-cases/tectonics_elevation.f32 \
        packages/rust/libs/pipeline/pipeline/tests/fixtures/earth_etopo1_360x180.png
"""
import sys, struct, numpy as np
from PIL import Image
dump, etopo_png = sys.argv[1], sys.argv[2]
z = np.fromfile(dump, dtype='<f4').reshape(360, 720)
e = np.array(Image.open(etopo_png), dtype=np.float64) - 12000.0  # 180x360, 1°
e = np.repeat(np.repeat(e, 2, axis=0), 2, axis=1)  # to 0.5°
lat = 90 - (np.arange(360) + 0.5) * 0.5
lon = -180 + (np.arange(720) + 0.5) * 0.5
LAT, LON = np.meshgrid(lat, lon, indexing='ij')
area = np.cos(np.radians(LAT))
def box(la0, la1, lo0, lo1):
    return (LAT >= la0) & (LAT <= la1) & (LON >= lo0) & (LON <= lo1)
def mean(f, m): return float((f[m] * area[m]).sum() / area[m].sum())
regions = [
    ('Tibet (check)', 30, 35, 80, 95),
    ('Rocky Mountains', 38, 42, -110, -105),
    ('Colorado Plateau', 35, 38.5, -112, -108),
    ('Great Plains', 35, 45, -102, -97),
    ('Tian Shan', 40, 44, 74, 88),
    ('Central Australian ranges', -25, -22, 128, 136),
    ('Brazilian highlands', -22, -14, -50, -42),
    ('East African plateau', -5, 2, 33, 38),
    ('Ethiopian highlands', 5, 10, 36, 40),
    ('Southern African plateau', -30, -22, 22, 30),
    ('Mongolian plateau', 44, 50, 95, 110),
    ('Canadian Shield', 50, 60, -100, -80),
    ('Siberian craton', 60, 70, 95, 115),
    ('West Siberian plain', 55, 65, 65, 80),
    ('Amazon basin', -5, 0, -65, -55),
]
print(f"{'region':28} {'model':>7} {'ETOPO1':>7}")
for name, a0, a1, o0, o1 in regions:
    m = box(a0, a1, o0, o1)
    print(f"{name:28} {mean(z, m):7.0f} {mean(e, m):7.0f}")
land = (e > 0) & (np.abs(LAT) <= 60)
for t in (500, 1000, 2000):
    print(f"land above {t} m, share of land 60S-60N: model {float((area*((z>t)&land)).sum()/(area*land).sum()):.3f}  ETOPO1 {float((area*((e>t)&land)).sum()/(area*land).sum()):.3f}")
print(f"surface above 1000 m: model {float((area*(z>1000)).sum()/area.sum()):.3f}  ETOPO1 {float((area*(e>1000)).sum()/area.sum()):.3f}")
