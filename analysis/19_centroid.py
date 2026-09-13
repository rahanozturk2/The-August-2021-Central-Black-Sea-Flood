# -*- coding: utf-8 -*-
"""
19_centroid.py -- saatlik yagis alaninin agirlik merkezi (Fig. 13 verisi).

  lat_c(t) = sum(P_ij * lat_ij) / sum(P_ij)
  lon_c(t) = sum(P_ij * lon_ij) / sum(P_ij)

esik ustundeki (varsayilan 5 mm/h) gridler uzerinden, D02 icinde.

KARA / DENIZ SECIMI:
  Bilimsel soru "yagmur bariyere gore nerede dusuyor" oldugu icin birincil hesap
  SADECE KARA uzerinde yapilir. Deniz iki kosumda da duzlestirilmedigi icin ortak
  bir bilesendir ve ON-OFF kontrastini seyreltir; ayrica ON kosumunda kuzeydoguda
  buyuk bir deniz maksimumu var, centroid'i kuzeye ceker.
  Kontrol icin "tum noktalar" versiyonu da hesaplanir; sonucun secime bagli
  olmadigi gosterilir.

Cikti: her kosum icin saatlik centroid, esik ustu nokta sayisi ve toplam kutle.
"""
import os
import sys
import io
import json
from glob import glob

import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
OUT = os.path.join(DATA, "centroid.json")

RUNS = {
    "MP6 ON":  "era5_micro6_sstoff",
    "MP8 ON":  "era5_micro8_sstoff",
    "MP9 ON":  "era5_micro9_sstoff",
    "MP10 ON": "era5_micro10_sstoff",
    "MP28 ON": "era5_micro28new_sstoff",
    "MP28 OFF": "era5_micro28_sstoff_mountainoff",
}
THRESH = 5.0
MIN_PTS = 20          # centroid'in anlamli sayilmasi icin gereken en az grid
KM_PER_DEG = 111.19
# yogunlasma fazi -- metindeki "intensification phase"
PHASE = ("2021-08-10 12:00:00", "2021-08-11 14:00:00")


def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]


def centroids(run, land_only):
    files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
    ts, acc, LAT, LON, LM = [], [], None, None, None
    for i, f in enumerate(files):
        nc = Dataset(f)
        ts += times_of(nc)
        acc.append(np.asarray(nc.variables["RAINC"][:]) +
                   np.asarray(nc.variables["RAINNC"][:]))
        if i == 0:
            LAT = np.asarray(nc.variables["XLAT"][0])
            LON = np.asarray(nc.variables["XLONG"][0])
            LM = np.asarray(nc.variables["LANDMASK"][0])
        nc.close()
    a = np.concatenate(acc, 0)
    h = np.diff(a, axis=0)
    h = np.where(h >= 0, h, 0.0)                 # sol kenar etiketli
    base = (LM > 0.5) if land_only else np.ones_like(LM, bool)

    out = []
    for k in range(h.shape[0]):
        p = np.where(base & (h[k] >= THRESH), h[k], 0.0)
        n = int((p > 0).sum())
        m = float(p.sum())
        if n < MIN_PTS or m <= 0:
            out.append((ts[k], None, None, n, m, None))
            continue
        la = float((p * LAT).sum() / m)
        lo = float((p * LON).sum() / m)
        out.append((ts[k], la, lo, n, m, float(h[k][base].max())))
    return out


def stats(rows, phase):
    sel = [r for r in rows if r[1] is not None and phase[0] <= r[0] <= phase[1]]
    if len(sel) < 2:
        return None
    la = np.array([r[1] for r in sel])
    lo = np.array([r[2] for r in sel])
    # net yer degistirme (ilk -> son) ve toplam yol uzunlugu
    dy = (la[-1] - la[0]) * KM_PER_DEG
    dx = (lo[-1] - lo[0]) * KM_PER_DEG * np.cos(np.deg2rad(la.mean()))
    net = float(np.hypot(dx, dy))
    steps = np.hypot(np.diff(lo) * KM_PER_DEG * np.cos(np.deg2rad(la[:-1])),
                     np.diff(la) * KM_PER_DEG)
    return dict(n=len(sel), lat_min=float(la.min()), lat_max=float(la.max()),
                lat_range_km=float((la.max() - la.min()) * KM_PER_DEG),
                lat_start=float(la[0]), lat_end=float(la[-1]),
                net_disp_km=net, southward_km=float((la[0] - la[-1]) * KM_PER_DEG),
                path_km=float(steps.sum()))


if __name__ == "__main__":
    store = {}
    for mode, land in (("land", True), ("all", False)):
        print("\n" + "=" * 88)
        print(f"{'SADECE KARA' if land else 'TUM NOKTALAR (deniz dahil)'}   "
              f"esik {THRESH} mm/h   faz {PHASE[0][5:16]} - {PHASE[1][5:16]}")
        print("=" * 88)
        print(f"  {'kosum':10s} {'n_saat':>7s} {'lat araligi':>16s} {'bant km':>8s} "
              f"{'basl->son':>16s} {'guneye km':>10s} {'yol km':>8s}")
        print("  " + "-" * 84)
        for name, run in RUNS.items():
            rows = centroids(run, land)
            store.setdefault(mode, {})[name] = rows
            st = stats(rows, PHASE)
            if st is None:
                print(f"  {name:10s}  yetersiz veri")
                continue
            print(f"  {name:10s} {st['n']:7d} "
                  f"{st['lat_min']:7.3f}-{st['lat_max']:6.3f} {st['lat_range_km']:8.1f} "
                  f"{st['lat_start']:7.3f}->{st['lat_end']:6.3f} "
                  f"{st['southward_km']:10.1f} {st['path_km']:8.1f}")
            store.setdefault(mode + "_stats", {})[name] = st

    json.dump(dict(thresh=THRESH, phase=PHASE, data=store),
              open(OUT, "w", encoding="utf-8"))
    print(f"\n  kaydedildi -> {OUT}")
