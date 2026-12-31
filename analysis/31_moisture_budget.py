# -*- coding: utf-8 -*-
# EN: Water-vapour budget of the land area of D02 and the inflow across the coastline (Fig. 14b, d, f; Section 4.3).
"""
31_moisture_budget.py -- Rev1: ic domainin KARA bolgesi icin
su buhari butcesi, MP28 Mountain-ON ve Mountain-OFF.

Kiyi cizgisinin yonu (35-35.5E'de kuzey-guney) sorun olmasin diye akı sabit bir enlemde degil,
model gridinde kara hucresi ile deniz hucresini ayiran HER hucre yuzunden hesaplanir:
  F_u = sum_k qv * U * dp / g   (u-yuzleri),  F_v = sum_k qv * V * dp / g   (v-yuzleri)
  qv ve dp yuz uzerine komsu iki kutle noktasinin ortalamasi ile tasinir; yuz uzunlugu 1 km.
  Kiyi girisi  : deniz -> kara yonundeki akı (pozitif = karaya giris)
  Kenar girisi : domainin kenarindaki kara hucrelerinden giris (bati, dogu, guney kenarlari)
Butce (faz boyunca, km3 su esdegeri; 1 km3 = 1e12 kg):
  giris_kiyi + giris_kenar + E - P - dW = artik (yogusma urunlerinin tasinimi, ornekleme hatasi)
  E : QFX (kg m-2 s-1), P : RAINNC + RAINC, W : kolon su buhari (kara uzerinde)
Saatlik anlik alanlar 1 saat boyunca sabit kabul edilir.
Faz: 10 Agu 12:00 - 11 Agu 15:00 UTC (28 anlik alan, 27 saatlik aralik).
Ayrica kiyi girisi uc boylam bolumune ayrilir: bati < 34.0E, orta 34.0-34.8E, dogu > 34.8E.
"""
import os, sys, io, json
from glob import glob
import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
from paths import CAL, DATA, OBS, IDEAL
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(DATA, "moisture_budget.json")
RUNS = {"MP28 ON": "era5_micro28new_sstoff", "MP28 OFF": "era5_micro28_sstoff_mountainoff"}
T0, T1 = "2021-08-10_12:00:00", "2021-08-11_15:00:00"
G, DX, DT = 9.81, 1000.0, 3600.0
SEG = {"west <34.0E": (-1, 34.0), "central 34.0-34.8E": (34.0, 34.8), "east >34.8E": (34.8, 99)}


def main():
    res = {}
    for name, run in RUNS.items():
        items = []
        for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
            nc = Dataset(f)
            for k, r in enumerate(nc["Times"][:]):
                t = "".join(r.astype(str))
                if T0 <= t <= T1:
                    items.append((t, f, k))
            nc.close()
        nc = Dataset(items[0][1])
        LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0]); LM = np.asarray(nc["LANDMASK"][0]) == 1
        nc.close()
        ny, nx = LM.shape
        # kiyi yuzleri: u-yuzu i (i=1..nx-1) hucre i-1 ile i arasinda
        u_in = np.zeros((ny, nx + 1)); v_in = np.zeros((ny + 1, nx))
        u_in[:, 1:nx] = np.where(LM[:, 1:] & ~LM[:, :-1], 1, 0) - np.where(~LM[:, 1:] & LM[:, :-1], 1, 0)
        v_in[1:ny, :] = np.where(LM[1:, :] & ~LM[:-1, :], 1, 0) - np.where(~LM[1:, :] & LM[:-1, :], 1, 0)
        # domain kenari (yalniz kara hucreleri)
        ue = np.zeros((ny, nx + 1)); ve = np.zeros((ny + 1, nx))
        ue[:, 0] = LM[:, 0]; ue[:, nx] = -LM[:, nx - 1].astype(float)
        ve[0, :] = LM[0, :]; ve[ny, :] = -LM[ny - 1, :].astype(float)
        lon_u = np.zeros((ny, nx + 1)); lon_u[:, 1:nx] = 0.5 * (LON[:, 1:] + LON[:, :-1])
        lon_v = np.zeros((ny + 1, nx)); lon_v[1:ny, :] = 0.5 * (LON[1:, :] + LON[:-1, :])
        ser = {"time": [], "coast_in": [], "edge_in": [], "E": [], "W": [], "acc": [],
               **{f"coast_{s}": [] for s in SEG}}
        ivt_u = np.zeros((ny, nx)); ivt_v = np.zeros((ny, nx))
        for t, f, k in items:
            nc = Dataset(f)
            q = np.asarray(nc["QVAPOR"][k]); p = np.asarray(nc["P"][k] + nc["PB"][k])
            U = np.asarray(nc["U"][k]); V = np.asarray(nc["V"][k])
            qfx = np.asarray(nc["QFX"][k]); acc = np.asarray(nc["RAINNC"][k] + nc["RAINC"][k])
            nc.close()
            dp = np.abs(np.gradient(p, axis=0))
            qd = q * dp / G                                   # kg m-2 per layer
            # yuzlere tasima
            qd_u = np.zeros((qd.shape[0], ny, nx + 1)); qd_u[:, :, 1:nx] = 0.5 * (qd[:, :, 1:] + qd[:, :, :-1])
            qd_u[:, :, 0] = qd[:, :, 0]; qd_u[:, :, nx] = qd[:, :, -1]
            qd_v = np.zeros((qd.shape[0], ny + 1, nx)); qd_v[:, 1:ny, :] = 0.5 * (qd[:, 1:, :] + qd[:, :-1, :])
            qd_v[:, 0, :] = qd[:, 0, :]; qd_v[:, ny, :] = qd[:, -1, :]
            Fu = (qd_u * U).sum(0); Fv = (qd_v * V).sum(0)      # kg m-1 s-1
            cin_u = Fu * u_in * DX; cin_v = Fv * v_in * DX       # kg s-1, + = karaya giris
            ser["time"].append(t)
            ser["coast_in"].append(float(cin_u.sum() + cin_v.sum()))
            for s, (a, b) in SEG.items():
                ser[f"coast_{s}"].append(float(cin_u[(lon_u >= a) & (lon_u < b)].sum() +
                                               cin_v[(lon_v >= a) & (lon_v < b)].sum()))
            ser["edge_in"].append(float((Fu * ue * DX).sum() + (Fv * ve * DX).sum()))
            ser["E"].append(float(qfx[LM].sum() * DX * DX))      # kg s-1
            ser["W"].append(float(qd.sum(0)[LM].sum() * DX * DX))  # kg
            ser["acc"].append(float(acc[LM].sum() * DX * DX))    # kg (1 mm = 1 kg m-2)
            ivt_u += 0.5 * (Fu[:, 1:] + Fu[:, :-1]); ivt_v += 0.5 * (Fv[1:, :] + Fv[:-1, :])
        n = len(items) - 1                                       # saatlik aralik sayisi
        km3 = lambda x: x / 1e12
        flux = lambda key: km3(sum(ser[key][:-1]) * DT)          # sol kenar: her anlik deger 1 saat
        b = {"coast_in": flux("coast_in"), "edge_in": flux("edge_in"), "E": flux("E"),
             "P": km3(ser["acc"][-1] - ser["acc"][0]), "dW": km3(ser["W"][-1] - ser["W"][0]),
             **{f"coast_{s}": flux(f"coast_{s}") for s in SEG}}
        b["inflow_total"] = b["coast_in"] + b["edge_in"]
        b["residual"] = b["inflow_total"] + b["E"] - b["P"] - b["dW"]
        b["efficiency_P_over_inflow_plus_E"] = b["P"] / (b["inflow_total"] + b["E"])
        res[name] = dict(budget_km3=b, series=ser, n_hours=n)
        np.savez_compressed(os.path.join(DATA, f"ivt_mean_{name.replace(' ', '_')}.npz"),
                            u=ivt_u / len(items), v=ivt_v / len(items), lat=LAT, lon=LON, land=LM)
        print(f"\n{name} ({n} saat), km3 su esdegeri:")
        for kk, vv in b.items():
            print(f"  {kk:32s} {vv:8.3f}")
    json.dump(res, open(OUT, "w", encoding="utf-8"))
    print(f"\nkaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
