# -*- coding: utf-8 -*-
# EN: Accumulated precipitation fields, centroids for several thresholds and latitude profiles (Fig. 14, Table S7).
"""
30_redistribution_extra.py -- Rev1: ek yeniden dagilim olculeri, alti kosu.

  * kara uzerindeki yagisin zamanla birikimi (km3), 9 Agu 00 - 13 Agu 00 UTC, saatlik
  * kiyi deniz seridi (karaya 20 km'den yakin deniz noktalari) yagisinin birikimi
  * enleme gore kara yagisi dagilimi (faz toplami, 0.05 derece seritler)
  * centroid varyantlari (faz: 10 Agu 12 - 11 Agu 14 UTC baslangicli saatler):
      h5_mean : saatlik >= 5 mm/h kara noktalarinin agirlikli merkezi, saatlerin basit ortalamasi
      h1_mean : ayni, esik >= 1 mm/h
      h1_mass : >= 1 mm/h saatlik yagislarin hepsinin birlikte agirlikli merkezi
                (her saat kendi yagis miktari kadar agirlik alir)
      acc_all : faz toplami, tum kara noktalari, agirlikli
"""
import os, sys, io, json
from glob import glob
import numpy as np
from netCDF4 import Dataset
from scipy.ndimage import binary_dilation

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
from paths import CAL, DATA, OBS, IDEAL
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(DATA, "redistribution_extra.json")
RUNS = {"MP6 ON": "era5_micro6_sstoff", "MP8 ON": "era5_micro8_sstoff", "MP9 ON": "era5_micro9_sstoff",
        "MP10 ON": "era5_micro10_sstoff", "MP28 ON": "era5_micro28new_sstoff",
        "MP28 OFF": "era5_micro28_sstoff_mountainoff"}
PHASE = ("2021-08-10 12:00:00", "2021-08-11 14:00:00")
KM = 111.19


def load(run):
    T, A = [], []
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    for f in files:
        nc = Dataset(f)
        T += ["".join(r.astype(str)).replace("_", " ") for r in nc["Times"][:]]
        A.append(np.asarray(nc["RAINNC"][:] + nc["RAINC"][:]))
        if f == files[0]:
            LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0]); LM = np.asarray(nc["LANDMASK"][0])
        nc.close()
    A = np.concatenate(A)
    return T, A - A[0], LAT, LON, LM


def wcent(p, LAT, LON):
    m = p.sum()
    return (float((p * LAT).sum() / m), float((p * LON).sum() / m)) if m > 0 else (np.nan, np.nan)


def main():
    res = {"phase": PHASE}
    for name, run in RUNS.items():
        T, A, LAT, LON, LM = load(run)
        land = LM == 1
        coast_sea = (~land) & binary_dilation(land, iterations=20)
        r = {"times": T,
             "cum_land_km3": (A[:, land].sum(1) * 1e-6).tolist(),
             "cum_coastsea_km3": (A[:, coast_sea].sum(1) * 1e-6).tolist()}
        h = np.clip(np.diff(A, axis=0), 0, None); th = T[:-1]
        idx = [k for k, t in enumerate(th) if PHASE[0] <= t <= PHASE[1]]
        hp = h[idx]
        tot = hp.sum(0)
        bins = np.arange(40.25, 42.15, 0.05)
        r["lat_bins"] = (0.5 * (bins[1:] + bins[:-1])).tolist()
        r["lat_share"] = [float(tot[land & (LAT >= a) & (LAT < b)].sum() / tot[land].sum())
                          for a, b in zip(bins[:-1], bins[1:])]
        c = {}
        for thr in (5.0, 1.0):
            cs = []
            for k in range(hp.shape[0]):
                p = np.where(land & (hp[k] >= thr), hp[k], 0.0)
                if (p > 0).sum() >= 20:
                    cs.append(wcent(p, LAT, LON))
            cs = np.array(cs)
            c[f"h{thr:.0f}_mean"] = [float(cs[:, 0].mean()), float(cs[:, 1].mean())]
        c["h1_mass"] = wcent(np.where(land[None] & (hp >= 1.0), hp, 0.0).sum(0), LAT, LON)
        c["acc_all"] = wcent(np.where(land, tot, 0.0), LAT, LON)
        r["centroids"] = c
        r["phase_land_km3"] = float(tot[land].sum() * 1e-6)
        r["phase_coastsea_km3"] = float(tot[coast_sea].sum() * 1e-6)
        res[name] = r
        print(f"{name:9s} faz: kara {r['phase_land_km3']:.2f} km3, kiyi denizi {r['phase_coastsea_km3']:.2f} km3 | "
              + " | ".join(f"{k} {v[0]:.3f}N" for k, v in c.items()))
    print("\nMP28 ON - OFF enlem farki (km) ve bes ON kosusunun yayilimi (km):")
    for k in res["MP28 ON"]["centroids"]:
        on = [res[n]["centroids"][k][0] for n in RUNS if "ON" in n]
        d = (res["MP28 ON"]["centroids"][k][0] - res["MP28 OFF"]["centroids"][k][0]) * KM
        print(f"  {k:8s}: MP28 ON-OFF {d:5.1f} km | bes ON ortalamasi-OFF {(np.mean(on)-res['MP28 OFF']['centroids'][k][0])*KM:5.1f} km | yayilim {(max(on)-min(on))*KM:5.1f} km")
    json.dump(res, open(OUT, "w", encoding="utf-8"))
    print(f"kaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
