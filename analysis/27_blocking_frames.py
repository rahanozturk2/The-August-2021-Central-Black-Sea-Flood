# -*- coding: utf-8 -*-
"""
27_blocking_frames.py -- Rev1 (Hakem 1, madde 7; Hakem 2, Bolum 4.2): bloklama izleri.

Mountain-ON (MP28) ve Mountain-OFF icin saatlik:
  * 10 m ruzgar (hiz + ok), saatlik yagis >= 10 mm/h konturu
  * deniz seviyesi basinci (SLP) ve ON - OFF farki
SLP: en alt model seviyesinden standart indirgeme,
     SLP = p1 * (1 + 0.0065 z1 / Tv1) ** (g / (Rd * 0.0065)),  z1 = seviye yuksekligi (ASL).
Cikti: Rev1/blocking_gif/wind_ON_OFF.gif, slp_ON_OFF.gif (+ kareler) ve
       notes/blocking_series.json (kiyi seridi diagnostikleri).
"""
import os, sys, io, json
from glob import glob
import numpy as np
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, BASE, TERRAIN_CMAP

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
from paths import CAL, DATA, OBS, IDEAL
RUNS = {"ON": "era5_micro28new_sstoff", "OFF": "era5_micro28_sstoff_mountainoff"}
from paths import FIG
OUTD = os.path.join(FIG, "blocking_gif")
NOTES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "notes", "blocking_series.json")
T0, T1 = "2021-08-10_12", "2021-08-11_14"
G, RD, GAM = 9.81, 287.04, 0.0065


def index(run):
    idx = []
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        nc = Dataset(f)
        for k, r in enumerate(nc["Times"][:]):
            idx.append(("".join(r.astype(str)), f, k))
        nc.close()
    return idx


def fields(f, k, f_next, k_next):
    nc = Dataset(f)
    u10 = np.asarray(nc["U10"][k]); v10 = np.asarray(nc["V10"][k])
    p1 = np.asarray(nc["P"][k, 0] + nc["PB"][k, 0])
    th1 = np.asarray(nc["T"][k, 0]) + 300.0
    qv1 = np.asarray(nc["QVAPOR"][k, 0])
    zw = (np.asarray(nc["PH"][k, :2]) + np.asarray(nc["PHB"][k, :2])) / G
    z1 = 0.5 * (zw[0] + zw[1])
    a0 = np.asarray(nc["RAINNC"][k] + nc["RAINC"][k])
    nc.close()
    tv1 = th1 * (p1 / 1e5) ** 0.2857 * (1 + 0.61 * qv1)
    slp = p1 * (1 + GAM * z1 / tv1) ** (G / (RD * GAM)) / 100.0
    n2 = Dataset(f_next); a1 = np.asarray(n2["RAINNC"][k_next] + n2["RAINC"][k_next]); n2.close()
    return u10, v10, slp, np.clip(a1 - a0, 0, None)


def main():
    use_style()
    os.makedirs(OUTD, exist_ok=True)
    ix = {k: index(r) for k, r in RUNS.items()}
    nc = Dataset(ix["ON"][0][1]); LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0])
    HGT = np.asarray(nc["HGT"][0]); LM = np.asarray(nc["LANDMASK"][0]); nc.close()
    times = [t for t, _, _ in ix["ON"] if T0 <= t[:13] <= T1]
    sk = (slice(None, None, 14), slice(None, None, 14))
    # kiyi diagnostikleri: 34.0-34.6E, deniz bandi 0-15 km aciktan kiyiya, ve 15-45 km
    band = (LON >= 34.0) & (LON <= 34.6)
    ser = {"times": times, "ON": {}, "OFF": {}}
    wframes, pframes = [], []
    for n, t in enumerate(times):
        F = {}
        for k in RUNS:
            pos = [i for i, (tt, _, _) in enumerate(ix[k]) if tt == t][0]
            _, f, kk = ix[k][pos]; _, fn, kn = ix[k][pos + 1]
            F[k] = fields(f, kk, fn, kn)
        # --- ruzgar karesi
        fig, axs = plt.subplots(1, 2, figsize=(22, 9.5), sharey=True)
        for ax, k in zip(axs, RUNS):
            u, v, slp, pr = F[k]
            sp = np.hypot(u, v)
            cf = ax.pcolormesh(LON, LAT, sp, cmap="viridis", vmin=0, vmax=16, shading="auto")
            ax.contour(LON, LAT, LM, [0.5], colors="w", linewidths=1.6)
            ax.contour(LON, LAT, HGT, [500, 1000, 1500], colors="0.85", linewidths=0.9,
                       linestyles="-" if k == "ON" else "--")
            ax.contour(LON, LAT, pr, [10, 30], colors=["#ff4fd8", "#ff0000"], linewidths=[1.6, 2.4])
            ax.quiver(LON[sk], LAT[sk], u[sk], v[sk], color="w", scale=260, width=0.0025)
            ax.set_title(f"Mountain-{k}   10-m wind,  {t[:13].replace('_', ' ')}:00 UTC", fontsize=BASE - 2)
            ax.set_xlabel("Longitude (°E)")
        axs[0].set_ylabel("Latitude (°N)")
        cb = fig.colorbar(cf, ax=axs, pad=0.01, shrink=0.9); cb.set_label("10-m wind speed (m s$^{-1}$)")
        fig.text(0.5, 0.01, "pink / red contours: precipitation 10 / 30 mm h$^{-1}$ in the following hour;  "
                 "grey: 500/1000/1500 m terrain of the control run (dashed in OFF)", ha="center", fontsize=BASE - 6)
        p = os.path.join(OUTD, f"wind_{n:02d}.png"); fig.savefig(p, dpi=70); plt.close(fig); wframes.append(p)
        # --- basinc karesi
        fig, axs = plt.subplots(1, 3, figsize=(30, 9.5), sharey=True)
        for ax, k in zip(axs[:2], RUNS):
            slp = F[k][2]
            cf = ax.pcolormesh(LON, LAT, slp, cmap="RdYlBu_r", vmin=1000, vmax=1014, shading="auto")
            cs = ax.contour(LON, LAT, slp, np.arange(996, 1020, 1), colors="k", linewidths=0.8)
            ax.clabel(cs, fmt="%d", fontsize=BASE - 9)
            ax.contour(LON, LAT, LM, [0.5], colors="k", linewidths=1.8)
            ax.set_title(f"Mountain-{k}  SLP (hPa)", fontsize=BASE - 2)
        fig.colorbar(cf, ax=axs[:2], pad=0.01, shrink=0.85).set_label("SLP (hPa)")
        d = F["ON"][2] - F["OFF"][2]
        cd = axs[2].pcolormesh(LON, LAT, d, cmap="RdBu_r", vmin=-4, vmax=4, shading="auto")
        axs[2].contour(LON, LAT, LM, [0.5], colors="k", linewidths=1.8)
        axs[2].contour(LON, LAT, HGT, [500, 1000, 1500], colors="0.4", linewidths=0.8)
        axs[2].set_title(f"ON − OFF  SLP,  {t[:13].replace('_', ' ')}:00 UTC", fontsize=BASE - 2)
        fig.colorbar(cd, ax=axs[2], pad=0.01, shrink=0.85).set_label("ΔSLP (hPa)")
        p = os.path.join(OUTD, f"slp_{n:02d}.png"); fig.savefig(p, dpi=60); plt.close(fig); pframes.append(p)
        # --- kiyi seridi diagnostikleri (denizde, kiyiya uzaklik bantlari)
        for k in RUNS:
            u, v, slp, pr = F[k]
            sea = (LM == 0) & band
            near = sea & (LAT < 42.08); far = sea & (LAT >= 42.20) & (LAT < 42.45)
            ser[k].setdefault("v_near", []).append(float(v[near].mean()))
            ser[k].setdefault("v_far", []).append(float(v[far].mean()))
            ser[k].setdefault("u_near", []).append(float(u[near].mean()))
            ser[k].setdefault("slp_near", []).append(float(slp[near].mean()))
            ser[k].setdefault("slp_far", []).append(float(slp[far].mean()))
        print(f"{t}  ON v_near {ser['ON']['v_near'][-1]:5.1f} v_far {ser['ON']['v_far'][-1]:5.1f} u_near {ser['ON']['u_near'][-1]:5.1f} "
              f"dSLP(near-far) {ser['ON']['slp_near'][-1]-ser['ON']['slp_far'][-1]:5.2f} | "
              f"OFF v_near {ser['OFF']['v_near'][-1]:5.1f} v_far {ser['OFF']['v_far'][-1]:5.1f} u_near {ser['OFF']['u_near'][-1]:5.1f} "
              f"dSLP {ser['OFF']['slp_near'][-1]-ser['OFF']['slp_far'][-1]:5.2f}")
    for name, frames in (("wind_ON_OFF.gif", wframes), ("slp_ON_OFF.gif", pframes)):
        ims = [Image.open(p).convert("P", palette=Image.ADAPTIVE) for p in frames]
        ims[0].save(os.path.join(OUTD, name), save_all=True, append_images=ims[1:], duration=900, loop=0)
    json.dump(ser, open(NOTES, "w", encoding="utf-8"))
    print("GIF'ler ->", OUTD)


if __name__ == "__main__":
    main()
