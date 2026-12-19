"""Earth-likeness scorecard: the same measures on generated worlds and on Earth, and where
Earth falls among the worlds.

    scorecard.py measure WORLD OUT.json [--active-dump KNOWN_CASES_DIR]
    scorecard.py compare EARTH.json WORLD.json...
    scorecard.py diff EARTH.json DIR LABEL_A LABEL_B
    scorecard.py sheet OUT.png EARTH_WORLD WORLD...

Earth is one draw from the distribution an Earth-like generator should make, not its mean:
`compare` gives, per measure, the worlds' mean with its standard error, their 10th-90th
percentile range, and Earth's percentile among them (outside 10-90 flags a bias). `diff`
pairs DIR/LABEL_A-SEED.json with DIR/LABEL_B-SEED.json seed by seed: two versions of the
generator on the same seeds differ far less than seeds do, so a change too small to show
between means shows in the paired difference and its standard error. Earth's
side is `measure` on the Earth reference world (scripts/real-earth/ab.sh's `real`: ETOPO1
with the observed climate, through the model's hydrology), at the worlds' width; its share
of land in active settings comes from the model on Earth's plates (`--active-dump`: the
directory of `KNOWN_CASES_DUMP=1` earth_tectonics' dump, target/known-cases). `sheet` draws shaded relief and biomes of Earth and the worlds side by side.

Measures, all on the same grid (fields wider than 512 are averaged down to 512 first where
a measure depends on scale):
- land: share of the surface; heights of land 60S-60N in six bands (%); its mean (m);
- rugged: share of land 60S-60N whose height varies by over 1500 m within ~400 km;
- plateaus: land 60S-60N standing over 1500 m in regions over 0.25 million km2 (count and
  share of land);
- islands: land masses of 25 000 km2 to 2.5 million km2;
- drainage (land north of 60S): share draining inland, the five largest basins (million
  km2), basins over 1 million km2, rivers reaching the sea with over 10 000 m3/s (lakes are
  left out: the Earth reference runs with erosion off, so its flats' hollows fill as lakes);
- climate (land 60S-75N): mean rain, rain at 35-55 deg, hot and cold desert (BW) and steppe
  (BS) by a simple Koppen reading, the share of desert draining inland, and the rain more
  than 1000 km inland against the rain within 250 km of the coast (20-55 deg);
- active: share of land 60S-60N in active tectonic settings.
"""

import glob
import json
import os
import sys
from itertools import pairwise

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(__file__))
from world import load

R_KM = 6371.0
EDGES = [0, 200, 500, 1000, 2000, 4000, 1e9]
ACTIVE = {
    "collision_orogen",
    "orogenic_plateau",
    "volcanic_arc",
    "forearc_basin",
    "backarc_basin",
    "basement_uplift",
    "foreland_basin",
    "accretionary_wedge",
    "continental_rift",
}
# The same kinds by their codes (GeologicProvince), as the known cases dump them.
ACTIVE_CODES = {0, 28, 6, 7, 8, 30, 29, 2, 12}


def grid(h, w):
    lat = 90 - (np.arange(h) + 0.5) * 180 / h
    lon = -180 + (np.arange(w) + 0.5) * 360 / w
    cell = (np.pi * R_KM / h) * (2 * np.pi * R_KM / w) * np.cos(np.radians(lat))
    return lat, lon, cell[:, None] * np.ones((1, w))


def down(z, w=512):
    """Block mean down to width w (when wider)."""
    k = z.shape[1] // w
    return (
        z
        if k <= 1
        else z.reshape(z.shape[0] // k, k, z.shape[1] // k, k).mean(axis=(1, 3))
    )


def koppen(t, r, p, ws):
    tw, tc = t + r / 2, t - r / 2
    pth = np.maximum(
        np.where(ws >= 0.7, 20 * t + 280, np.where(ws <= 0.3, 20 * t, 20 * t + 140)), 0
    )
    k = np.full(t.shape, "C", dtype="<U2")
    k[tc < -3] = "D"
    k[tc >= 18] = "A"
    b = p < pth
    k[b & (p < pth / 2)] = "BW"
    k[b & (p >= pth / 2)] = "BS"
    k[tw < 10] = "E"
    return k


def read(path):
    with open(path) as fh:
        return json.load(fh)


def table(d, name):
    return read(f"{d}/{name}.json")["body"]["data"]


def regions(mask, area, lo, hi):
    """Connected regions of mask (8-connected, wrapping east-west) with area in [lo, hi):
    their count and total area."""
    lab, n = ndimage.label(mask, structure=np.ones((3, 3)))
    # Join regions across the dateline.
    for a, b in zip(lab[:, 0], lab[:, -1]):
        if a and b and a != b:
            lab[lab == b] = a
    sizes = ndimage.sum(area, lab, index=np.arange(1, n + 1))
    keep = sizes[(sizes >= lo) & (sizes < hi)]
    return len(keep), float(keep.sum())


def measure(wd, active_dump=None):
    d, f = load(wd)
    z = f("elevation").astype(float)
    h, w = z.shape
    lat, lon, area = grid(h, w)
    la = lat[:, None] * np.ones((1, w))
    land = z > 0
    m60 = land & (np.abs(la) <= 60)
    out = {"width": w, "land": area[land].sum() / area.sum()}
    bands = [
        100 * area[m60 & (z >= a) & (z < b)].sum() / area[m60].sum()
        for a, b in pairwise(EDGES)
    ]
    out["bands"] = bands
    out["mean_land_60"] = float(np.average(z[m60], weights=area[m60]))
    out["above_1km_60"] = float(sum(bands[3:]))

    # Scale-dependent shapes on a 512-wide grid.
    z5 = down(z)
    lat5, _, area5 = grid(*z5.shape)
    land5 = z5 > 0
    m5 = land5 & (np.abs(lat5)[:, None] <= 60)
    span = ndimage.maximum_filter(
        z5, size=5, mode=("nearest", "wrap")
    ) - ndimage.minimum_filter(z5, size=5, mode=("nearest", "wrap"))
    out["rugged"] = 100 * area5[m5 & (span > 1500)].sum() / area5[m5].sum()
    high = m5 & (ndimage.uniform_filter(z5, size=3, mode=("nearest", "wrap")) > 1500)
    n, a = regions(high, area5, 0.25e6, 1e12)
    out["plateaus"], out["plateau_share"] = n, 100 * a / area5[m5].sum()
    out["islands"] = regions(land5, area5, 2.5e4, 2.5e6)[0]

    # Drainage.
    ws = f("watersheds", "<u4")
    wt = table(d, "watersheds")
    north = land & (la > -60)
    endo = np.isin(ws, [int(k) for k, v in wt.items() if not v["reaches_sea"]])
    out["endorheic"] = 100 * area[north & endo].sum() / area[north].sum()
    m = north & (ws > 0)
    _, inv = np.unique(ws[m], return_inverse=True)
    basin = np.bincount(inv, weights=area[m]) / 1e6
    out["basins_Mkm2"] = sorted(basin.tolist(), reverse=True)[:5]
    out["basins_over_1Mkm2"] = int((basin > 1.0).sum())
    nodes = read(f"{d}/rivers.json")["body"]["data"]["nodes"].values()
    flat = ws.ravel()
    peak = {}
    for nd in nodes:
        k = int(flat[nd["cell"]])
        peak[k] = max(peak.get(k, 0.0), nd["discharge_m3_s"])
    out["big_rivers"] = sum(
        1 for k, q in peak.items() if q > 1e4 and wt.get(str(k), {}).get("reaches_sea")
    )

    # Climate.
    t, r, p, wsh = (
        f(n).astype(float)
        for n in (
            "temperature",
            "temperature_range",
            "precipitation",
            "precipitation_warm_share",
        )
    )
    mc = land & (la > -60) & (la < 75)
    kp = koppen(t, r, p, wsh)
    out["rain_land"] = float(np.average(p[mc], weights=area[mc]))
    mid = land & (np.abs(la) >= 35) & (np.abs(la) < 55)
    out["rain_35_55"] = float(np.average(p[mid], weights=area[mid]))
    for c in ("BW", "BS"):
        out[c] = 100 * area[mc & (kp == c)].sum() / area[mc].sum()
    bw = mc & (kp == "BW")
    out["BW_endorheic"] = 100 * area[bw & endo].sum() / max(area[bw].sum(), 1e-9)
    phi, lam = np.radians(la), np.radians(lon)[None, :] * np.ones((h, 1))
    xyz = np.stack(
        [np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)], -1
    )
    coast = ~land & (
        np.roll(land, 1, 0)
        | np.roll(land, -1, 0)
        | np.roll(land, 1, 1)
        | np.roll(land, -1, 1)
    )
    dist = 2 * np.arcsin(np.clip(cKDTree(xyz[coast]).query(xyz)[0] / 2, 0, 1)) * R_KM
    band = land & (np.abs(la) >= 20) & (np.abs(la) < 55)
    inner, outer = band & (dist > 1000), band & (dist < 250)
    out["inland_rain_ratio"] = (
        float(
            np.average(p[inner], weights=area[inner])
            / np.average(p[outer], weights=area[outer])
        )
        if area[inner].sum() > 0
        else float("nan")
    )

    # Tectonic settings; Earth's from the model on Earth's plates (the known cases' dump).
    if active_dump:
        kind = (
            np.fromfile(f"{active_dump}/tectonics_provinces.f32", "<f4")
            .reshape(360, 720)
            .astype(int)
        )
        z2 = np.fromfile(f"{active_dump}/tectonics_elevation.f32", "<f4").reshape(
            360, 720
        )
        names = ACTIVE_CODES
    else:
        pt = table(d, "provinces")
        kind = np.vectorize(lambda o: pt.get(str(o), {}).get("kind", ""), otypes=[str])(
            f("provinces", "<u4")
        )
        z2, names = z, ACTIVE
    lat2, _, area2 = grid(*z2.shape)
    l2 = (z2 > 0) & (np.abs(lat2)[:, None] <= 60)
    out["active"] = 100 * area2[l2 & np.isin(kind, list(names))].sum() / area2[l2].sum()
    return out


# Measures to compare: (key, label, format); bands and basins are expanded.
ROWS = [
    ("land", "land, share of surface", "{:.3f}"),
    *[
        (
            f"bands.{i}",
            f"land 60S-60N at {a}-{b} m, %"
            if b < 1e9
            else f"land 60S-60N above {a} m, %",
            "{:.1f}",
        )
        for i, (a, b) in enumerate(pairwise(EDGES))
    ],
    ("bands_l1", "height bands, L1 from Earth", "{:.1f}"),
    ("mean_land_60", "mean land height 60S-60N, m", "{:.0f}"),
    ("above_1km_60", "land above 1 km, %", "{:.1f}"),
    ("rugged", "rugged land (1500 m within ~400 km), %", "{:.1f}"),
    ("plateaus", "plateaus over 1500 m and 0.25 Mkm2", "{:.1f}"),
    ("plateau_share", "plateau land, %", "{:.1f}"),
    ("islands", "islands 25 000 km2 - 2.5 Mkm2", "{:.1f}"),
    ("active", "land in active settings, %", "{:.1f}"),
    ("endorheic", "land draining inland, %", "{:.1f}"),
    *[
        (f"basins_Mkm2.{i}", f"drainage basin #{i + 1}, Mkm2", "{:.1f}")
        for i in range(5)
    ],
    ("basins_over_1Mkm2", "basins over 1 Mkm2", "{:.1f}"),
    ("big_rivers", "rivers to the sea over 10 000 m3/s", "{:.1f}"),
    ("rain_land", "land rain 60S-75N, mm", "{:.0f}"),
    ("rain_35_55", "land rain 35-55 deg, mm", "{:.0f}"),
    ("inland_rain_ratio", "rain >1000 km inland / coast (20-55 deg)", "{:.2f}"),
    ("BW", "desert (BW), % of land", "{:.1f}"),
    ("BS", "steppe (BS), % of land", "{:.1f}"),
    ("BW_endorheic", "desert draining inland, %", "{:.0f}"),
]


def value(m, key, earth=None):
    if key == "bands_l1":
        return float(np.abs(np.array(m["bands"]) - np.array(earth["bands"])).sum())
    if "." in key:
        k, i = key.split(".")
        v = m[k]
        return v[int(i)] if int(i) < len(v) else 0.0
    return m[key]


def compare(earth_path, paths):
    earth = read(earth_path)
    worlds = [read(p) for p in paths]
    n = len(worlds)
    print(
        f"{n} worlds; Earth at width {earth['width']}, worlds at {worlds[0]['width']}"
    )
    print(
        f"{'measure':44s} {'Earth':>8s} {'worlds':>16s} {'10th-90th':>17s} {'Earth pct':>9s}"
    )
    flagged = []
    for key, label, fmt in ROWS:
        e = value(earth, key, earth)
        v = np.array([value(m, key, earth) for m in worlds], dtype=float)
        v = v[np.isfinite(v)]
        mean, se = v.mean(), v.std(ddof=1) / np.sqrt(len(v))
        lo, hi = np.percentile(v, [10, 90])
        pct = 100 * ((v < e).sum() + 0.5 * (v == e).sum()) / len(v)
        flag = (
            ""
            if key == "bands_l1"
            else (" <<" if pct < 10 else " >>" if pct > 90 else "")
        )
        if flag:
            flagged.append(label)
        print(
            f"{label:44s} {fmt.format(e):>8s} {fmt.format(mean):>8s} ±{fmt.format(se):>6s} {fmt.format(lo):>8s}-{fmt.format(hi):<8s} {pct:8.0f}{flag}"
        )
    print(
        f"\nEarth outside the worlds' 10th-90th percentile on {len(flagged)} of {len(ROWS) - 1} measures "
        "(<< Earth below nearly every world, >> above):"
    )
    for x in flagged:
        print("  " + x)


def diff(earth_path, folder, a, b):
    earth = read(earth_path)
    seeds = sorted(
        {p[len(f"{folder}/{a}-") : -5] for p in glob.glob(f"{folder}/{a}-*.json")}
        & {p[len(f"{folder}/{b}-") : -5] for p in glob.glob(f"{folder}/{b}-*.json")},
        key=lambda x: int(x) if x.isdigit() else x,
    )
    pa = [read(f"{folder}/{a}-{s}.json") for s in seeds]
    pb = [read(f"{folder}/{b}-{s}.json") for s in seeds]
    print(f"{len(seeds)} seeds paired; {b} minus {a}; toward Earth marked +")
    print(f"{'measure':44s} {'Earth':>8s} {a:>9s} {b:>9s} {'change':>16s}")
    for key, label, fmt in ROWS:
        e = value(earth, key, earth)
        va = np.array([value(m, key, earth) for m in pa], dtype=float)
        vb = np.array([value(m, key, earth) for m in pb], dtype=float)
        ok = np.isfinite(va) & np.isfinite(vb)
        d = vb[ok] - va[ok]
        se = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else float("nan")
        closer = (
            abs(vb[ok].mean() - e) < abs(va[ok].mean() - e)
            if key != "bands_l1"
            else d.mean() < 0
        )
        sig = abs(d.mean()) > 2 * se
        mark = ("+" if closer else "-") if sig else " "
        print(
            f"{label:44s} {fmt.format(e):>8s} {fmt.format(va[ok].mean()):>9s} {fmt.format(vb[ok].mean()):>9s} {fmt.format(d.mean()):>7s} ±{fmt.format(se):>6s} {mark}"
        )
    print(
        "(+/-: the change exceeds twice its standard error and moves toward/away from Earth)"
    )


def relief_rgb(z):
    """Shaded relief: sea blue by depth, land green to brown to white by height."""
    zz = down(z.astype(float), 512)
    gy, gx = np.gradient(zz)
    shade = np.clip(0.75 + (gx - gy) / 2500, 0.35, 1.25)
    land_c = np.interp(zz, [0, 200, 500, 1000, 2000, 3500, 6000], [0, 1, 2, 3, 4, 5, 6])
    pal = np.array(
        [
            [96, 140, 74],
            [140, 165, 92],
            [196, 190, 120],
            [184, 150, 98],
            [150, 112, 82],
            [200, 190, 185],
            [250, 250, 250],
        ],
        float,
    )
    i = np.clip(land_c.astype(int), 0, 5)
    frac = (land_c - i)[..., None]
    land_rgb = pal[i] * (1 - frac) + pal[i + 1] * frac
    sea_rgb = np.stack(
        [
            np.interp(zz, [-6000, -200, 0], c)
            for c in ([20, 60, 120], [40, 100, 175], [70, 150, 205])
        ],
        -1,
    )
    rgb = np.where((zz > 0)[..., None], land_rgb * shade[..., None], sea_rgb)
    return np.clip(rgb, 0, 255).astype(np.uint8)


def biome_rgb(wd):
    d, f = load(wd)
    b = f("biome", "<u4")
    t = table(d, "biome")
    lut = np.zeros((int(b.max()) + 1, 3), np.uint8)
    for k, v in t.items():
        c = v["color"].lstrip("#")
        if int(k) < len(lut):
            lut[int(k)] = [int(c[i : i + 2], 16) for i in (0, 2, 4)]
    rgb = lut[b]
    k = rgb.shape[1] // 512
    return rgb[::k, ::k] if k > 1 else rgb


def sheet(out, earth, worlds):
    from PIL import Image, ImageDraw

    tiles = [("Earth", earth)] + [(os.path.basename(w.rstrip("/")), w) for w in worlds]
    cols, tw, th = 4, 512, 256
    rows = (len(tiles) + cols - 1) // cols
    img = Image.new("RGB", (cols * tw, rows * (2 * th + 20)), "white")
    draw = ImageDraw.Draw(img)
    for i, (name, wd) in enumerate(tiles):
        x, y = (i % cols) * tw, (i // cols) * (2 * th + 20)
        _, f = load(wd)
        img.paste(
            Image.fromarray(relief_rgb(f("elevation"))).resize((tw, th)), (x, y + 18)
        )
        img.paste(
            Image.fromarray(biome_rgb(wd)).resize((tw, th), Image.NEAREST),
            (x, y + 18 + th),
        )
        draw.text((x + 4, y + 3), name, fill="black")
    img.save(out, quality=85)


def main():
    cmd = sys.argv[1]
    if cmd == "measure":
        src = (
            sys.argv[sys.argv.index("--active-dump") + 1]
            if "--active-dump" in sys.argv
            else None
        )
        with open(sys.argv[3], "w") as fh:
            json.dump(measure(sys.argv[2], src), fh)
    elif cmd == "compare":
        compare(sys.argv[2], sorted(sys.argv[3:]))
    elif cmd == "diff":
        diff(*sys.argv[2:6])
    elif cmd == "sheet":
        sheet(sys.argv[2], sys.argv[3], sys.argv[4:])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
