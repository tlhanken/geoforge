"""Rain over land against GPCP, by latitude band, year and half-year.

    rain_score.py REAL LABEL=WORLD ...

REAL is the world with GPCP's rain put in (ab.sh writes it as OUT/real). Each figure is the RMSE of
log10 rain with the pattern correlation in brackets. The first line gives every latitude its
observed mean and nothing else: a model that does worse than that does not place rain. Then
the shares of land that are Köppen desert and steppe, with the observed temperatures.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "earthlike"))
from world import load  # noqa: E402

BANDS = [("all", 0, 65), ("0-12", 0, 12), ("12-35", 12, 35), ("35-65", 35, 65)]


def fields(path):
    f = load(path)[1]
    rain = f("precipitation").astype(float)
    return f, rain, f("precipitation_warm_share").astype(float)


def score(a, b, w):
    a, b = np.log10(np.maximum(a, 10)), np.log10(np.maximum(b, 10))
    da, db = a - np.average(a, weights=w), b - np.average(b, weights=w)
    spread = np.sqrt(np.average(da**2, weights=w) * np.average(db**2, weights=w)) + 1e-12
    return np.sqrt(np.average((a - b) ** 2, weights=w)), np.average(da * db, weights=w) / spread


def dryness(rain, warm, temp):
    line = 20 * temp + np.where(warm >= 0.7, 280, np.where(warm <= 0.3, 0, 140))
    line = np.maximum(line, 1)
    return rain < line / 2, (rain >= line / 2) & (rain < line)


def main():
    f, real, warm0 = fields(sys.argv[1])
    land, temp = f("elevation") > 0, f("temperature").astype(float)
    h, w = real.shape
    lat = np.repeat(90 - (np.arange(h) + 0.5)[:, None] * 180 / h, w, 1)
    area = np.cos(np.radians(lat))
    counted = land & (np.abs(lat) < 60)

    def line(label, rain, warm):
        out = []
        for name, lo, hi in BANDS:
            m = land & (np.abs(lat) >= lo) & (np.abs(lat) < hi)
            out.append("%s %.2f (%.2f)" % (name, *score(rain[m], real[m], area[m])))
        m = land & (np.abs(lat) < 65)
        for name, a, b in [("warm half", warm, warm0), ("cold half", 1 - warm, 1 - warm0)]:
            out.append("%s %.2f (%.2f)" % (name, *score(2 * (rain * a)[m], 2 * (real * b)[m], area[m])))
        dry = [100 * np.average(d[counted], weights=area[counted]) for d in dryness(rain, warm, temp)]
        print(f"{label:16s}", " | ".join(out), "| desert %.1f%% steppe %.1f%%" % tuple(dry))

    zonal = np.where(land, real, np.nan)
    zonal = np.repeat(np.nanmean(np.where(land.any(1)[:, None], zonal, 0), 1)[:, None], w, 1)
    line("latitude alone", zonal, warm0)
    line("observed", real, warm0)
    for arg in sys.argv[2:]:
        label, path = arg.split("=", 1)
        line(label, *fields(path)[1:])


if __name__ == "__main__":
    main()
