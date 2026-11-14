# -*- coding: utf-8 -*-
"""
23_fig8_box_series.py -- Rev1: yeni Fig. 8 icin MP8 / MP28 kutu-ortalamasi zaman serileri.

NEDEN: eski Fig. 8 her semayi tek grid noktasinda, tek anda gosteriyordu (MP28 10 UTC,
MP8 09 UTC). Graupel farki (~3x) secilen ana bagli cikti: MP8'in graupel'i tam 09 UTC'de
gecici olarak dusuk. Hakem 1 (madde 6) bunu "farkli yer ve zamanda secilmis kolonlar"
diye elestirdi.

YONTEM:
  * Her sema KENDI olay-toplami maksimumunda (kara, 41.7N kuzeyi, 33.5-34.5E; bkz.
    13_fig7_series.py) merkezlenen 9 x 9 grid (9 km x 9 km) kutu.
  * Saatlik yagis: accum(t+1) - accum(t), sol kenar etiketli (Fig. 7 ile ayni).
  * Kolon toplamlari (kg m-2): q * dp / g, saat basindaki anlik deger.
  * MP28 bulut damlasi sayisi: QNCLOUD * rho, bulutlu noktalarda (QCLOUD > 0.01 g/kg)
    medyan (cm-3). MP8'de damla sayisi sabit 100 cm-3 (WRF v4.4.1 module_mp_thompson.F,
    Nt_c = 100.E6); ciktida QNCLOUD yok.
"""
import os, sys, io, json
from glob import glob
import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(DATA, "fig8_box9_all.json")   # Rev1: bes sema (eski iki-semali: fig8_box9.json)
RUNS = {"MP6": "era5_micro6_sstoff", "MP8": "era5_micro8_sstoff", "MP9": "era5_micro9_sstoff",
        "MP10": "era5_micro10_sstoff", "MP28": "era5_micro28new_sstoff"}
REGION = dict(lat_min=41.7, lon=(33.5, 34.5))
HALF = 4                                  # 9 x 9
G = 9.81
PATHS = ("QCLOUD", "QRAIN", "QSNOW", "QGRAUP", "QICE", "QHAIL")   # QHAIL yalniz MP9; digerlerinde 0
EPISODES = {"E1: 10 Aug 16-21 UTC": ("2021-08-10 16", "2021-08-10 21"),
            "E2: 11 Aug 05-10 UTC": ("2021-08-11 05", "2021-08-11 10")}


def center(files):
    a, b = Dataset(files[0]), Dataset(files[-1])
    LAT = np.asarray(a["XLAT"][0]); LON = np.asarray(a["XLONG"][0]); LM = np.asarray(a["LANDMASK"][0])
    tot = np.asarray(b["RAINNC"][-1] + b["RAINC"][-1]) - np.asarray(a["RAINNC"][0] + a["RAINC"][0])
    m = (LAT >= REGION["lat_min"]) & (LON >= REGION["lon"][0]) & (LON <= REGION["lon"][1]) & (LM == 1)
    j, i = np.unravel_index(np.argmax(np.where(m, tot, -1)), tot.shape)
    return int(j), int(i), float(LAT[j, i]), float(LON[j, i]), float(tot[j, i])


def main():
    res = {}
    for name, run in RUNS.items():
        files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
        J, I, la, lo, tot = center(files)
        sj, si = slice(J - HALF, J + HALF + 1), slice(I - HALF, I + HALF + 1)
        T, ACC, P = [], [], {k: [] for k in PATHS + ("NC",)}
        for f in files:
            nc = Dataset(f)
            ts = ["".join(r.astype(str)).replace("_", " ") for r in nc["Times"][:]]
            for t in range(len(ts)):
                if not ("2021-08-10 06" <= ts[t] <= "2021-08-11 23"):
                    continue
                T.append(ts[t])
                ACC.append(float(np.asarray(nc["RAINNC"][t, sj, si] + nc["RAINC"][t, sj, si]).mean()))
                Pr = np.asarray(nc["P"][t, :, sj, si] + nc["PB"][t, :, sj, si])
                dp = np.abs(np.gradient(Pr, axis=0))
                for v in PATHS:
                    if v not in nc.variables:
                        P[v].append(0.0); continue
                    q = np.asarray(nc[v][t, :, sj, si])
                    P[v].append(float((q * dp / G).sum(0).mean()))
                if "QNCLOUD" in nc.variables:
                    th = np.asarray(nc["T"][t, :, sj, si]) + 300.0
                    qv = np.asarray(nc["QVAPOR"][t, :, sj, si])
                    rho = Pr / (287.04 * th * (Pr / 1e5) ** 0.2857 * (1 + 0.61 * qv))
                    qc = np.asarray(nc["QCLOUD"][t, :, sj, si])
                    n = np.asarray(nc["QNCLOUD"][t, :, sj, si]) * rho / 1e6
                    m = qc > 1e-5
                    P["NC"].append(float(np.median(n[m])) if m.any() else None)
                else:
                    P["NC"].append(None)
            nc.close()
        acc = np.array(ACC)
        rain = np.append(np.diff(acc), np.nan).clip(min=0)       # sol kenar etiketli
        res[name] = dict(center=dict(j=J, i=I, lat=la, lon=lo, total=tot),
                         times=T, rain=rain.tolist(), **{k: P[k] for k in P})
        print(f"{name}: merkez j={J} i={I} ({la:.3f}N {lo:.3f}E), olay toplami {tot:.1f} mm")

    # epizot ortalamalari
    summ = {}
    for ep, (t0, t1) in EPISODES.items():
        summ[ep] = {}
        for name, r in res.items():
            idx = [k for k, t in enumerate(r["times"]) if t0 <= t[:13] <= t1]
            d = {"rain": float(np.nanmean(np.array(r["rain"])[idx]))}
            for v in PATHS:
                d[v] = float(np.mean(np.array(r[v])[idx]))
            nc_ = [r["NC"][k] for k in idx if r["NC"][k] is not None]
            d["NC_median"] = float(np.median(nc_)) if nc_ else None
            summ[ep][name] = d
    res["_episodes"] = summ
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f)
    print()
    for ep, d in summ.items():
        print(ep)
        for name, v in d.items():
            print("  " + name + "  " + "  ".join(f"{k}={v[k]:.2f}" for k in v if v[k] is not None))
    print(f"\nkaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
