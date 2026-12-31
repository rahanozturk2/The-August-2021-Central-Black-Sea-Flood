# -*- coding: utf-8 -*-
# EN: Froude number with the moist stability in saturated layers, 34.32E section (Section 4.2).
"""
36_froude_moist.py -- Rev1: Froude hucreleri nerede, alt katman doymus mu,
doymus seviyelerde nemli kararlilik (Durran & Klemp 1982) kullanilinca Fr ne oluyor?

Kesit 16_froude.py ile ayni: 34.32E, 41.95-42.90N (0.05 derece, 20 enlem), saatlik, 0-1655 m (yer ustu).
Seviye bazinda N^2 (ardisik model seviyeleri arasi):
  doymamis : Nd^2 = g/th * dth/dz
  doymus   : Nm^2 = g/T (dT/dz + Gm)(1 + Lv qs/(Rd T)) - g/(1+qw) dqw/dz   (Durran & Klemp 1982)
             qw = qv + qc (bulut suyu); Gm nemli adyabatik azalma orani.
  Doymus seviye: RH >= 100 % (sayisal tolerans 99.5 %) veya QCLOUD >= 0.01 g/kg (iki komsu seviye de).
Katman N^2 = seviye N^2'lerinin kalinlik agirlikli ortalamasi. N^2 <= 0 ise Fr tanimsiz.
Karsilastirma icin ayni yontemle yalniz kuru N^2 de hesaplanir.
Cikti: notes/froude_moist.json, out/demo_froude_cells_map.png, out/demo_froude_moist.png
"""
import os, sys, io, json
from glob import glob
import numpy as np
import pandas as pd
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cikofig import use_style, save, BASE, TERRAIN_CMAP, TERRAIN_NORM

from paths import CAL, DATA, OBS, IDEAL
RUN = "era5_micro28new_sstoff"
LON0, LATS, H = 34.32, np.arange(41.95, 42.95, 0.05), 1655.0
G, LV, CP, RD, EPS = 9.81, 2.5e6, 1004.0, 287.0, 0.622
RH_SAT, QC_SAT = 99.5, 1e-5
CACHE = os.path.join(DATA, "froude_moist.json")
XLIM = ("2021-08-09 12:00", "2021-08-12 06:00")
COAST = 41.949


def qsat(tk, p):
    es = 611.2 * np.exp(17.67 * (tk - 273.15) / (tk - 29.65))
    return EPS * es / (p - es)


def compute():
    files = sorted(glob(os.path.join(CAL, RUN, "wrfout_d02*")))
    nc = Dataset(files[0]); LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0])
    LM = np.asarray(nc["LANDMASK"][0]); nc.close()
    j = int(np.argmin(np.abs(LON[LAT.shape[0] // 2, :] - LON0)))
    ii = [int(np.argmin(np.abs(LAT[:, j] - la))) for la in LATS]
    Z, TH, TK, QV, QC, P, V, T = [], [], [], [], [], [], [], []
    for f in files:
        nc = Dataset(f)
        T += ["".join(r.astype(str)).replace("_", " ") for r in nc["Times"][:]]
        zw = (np.asarray(nc["PH"][:, :, ii, j]) + np.asarray(nc["PHB"][:, :, ii, j])) / G
        hgt = np.asarray(nc["HGT"][0, ii, j]); Z.append(0.5 * (zw[:, :-1] + zw[:, 1:]) - hgt[None, None, :])
        th = np.asarray(nc["T"][:, :, ii, j]) + 300.0
        p = np.asarray(nc["P"][:, :, ii, j]) + np.asarray(nc["PB"][:, :, ii, j])
        TH.append(th); P.append(p); TK.append(th * (p / 1e5) ** 0.2857)
        QV.append(np.asarray(nc["QVAPOR"][:, :, ii, j])); QC.append(np.asarray(nc["QCLOUD"][:, :, ii, j]))
        v = np.asarray(nc["V"][:, :, :, j]); V.append(0.5 * (v[:, :, ii] + v[:, :, [k + 1 for k in ii]]))
        nc.close()
    Z, TH, TK, QV, QC, P, V = map(np.concatenate, (Z, TH, TK, QV, QC, P, V))
    nt, _, nl = Z.shape
    QS = qsat(TK, P); RH = 100 * QV / QS
    SAT = (RH >= RH_SAT) | (QC >= QC_SAT)
    out = {k: np.full((nt, nl), np.nan) for k in ("fr_dry", "fr_mix", "n2_dry", "n2_mix", "satfrac", "rh_mean")}
    for t in range(nt):
        for L in range(nl):
            z = Z[t, :, L]
            k = np.where(z <= H)[0]; k = k[k + 1 < len(z)]
            k = k[(z[k + 1] <= H + 0.5 * (z[k + 1] - z[k]))]          # yari seviyesi katman icinde
            if len(k) < 3:
                continue
            dz = z[k + 1] - z[k]
            thm = 0.5 * (TH[t, k, L] + TH[t, k + 1, L]); tm = 0.5 * (TK[t, k, L] + TK[t, k + 1, L])
            qsm = 0.5 * (QS[t, k, L] + QS[t, k + 1, L])
            qw = QV[t, :, L] + QC[t, :, L]; qwm = 0.5 * (qw[k] + qw[k + 1])
            nd2 = G / thm * (TH[t, k + 1, L] - TH[t, k, L]) / dz
            gm = G * (1 + LV * qsm / (RD * tm)) / (CP + LV ** 2 * qsm * EPS / (RD * tm ** 2))
            nm2 = (G / tm * ((TK[t, k + 1, L] - TK[t, k, L]) / dz + gm) * (1 + LV * qsm / (RD * tm))
                   - G / (1 + qwm) * (qw[k + 1] - qw[k]) / dz)
            sat = SAT[t, k, L] & SAT[t, k + 1, L]
            n2mix = np.where(sat, nm2, nd2)
            u = np.mean(-V[t, (z >= 0) & (z <= H), L])
            for key, n2 in (("dry", nd2), ("mix", n2mix)):
                N2 = float(np.sum(n2 * dz) / np.sum(dz))
                out[f"n2_{key}"][t, L] = N2
                out[f"fr_{key}"][t, L] = u / (np.sqrt(N2) * H) if N2 > 0 else np.nan
            out["satfrac"][t, L] = float(np.sum(dz * sat) / np.sum(dz))
            out["rh_mean"][t, L] = float(np.mean(RH[t, (z >= 0) & (z <= H), L]))
    pts = dict(lat=[float(LAT[i, j]) for i in ii], lon=[float(LON[i, j]) for i in ii],
               land=[int(LM[i, j] > 0.5) for i in ii])
    J = dict(times=T, lats=LATS.tolist(), points=pts,
             **{k: np.where(np.isnan(v), None, np.round(v, 6)).tolist() for k, v in out.items()})
    json.dump(J, open(CACHE, "w", encoding="utf-8"))
    return J


def arr(J, k):
    return np.array([[np.nan if v is None else v for v in r] for r in J[k]], float)


def report(J):
    t = pd.to_datetime(J["times"]); keep = t < pd.Timestamp("2021-08-13")      # 16_froude ile ayni: 96 saat
    sf, rh = arr(J, "satfrac")[keep], arr(J, "rh_mean")[keep]
    fd, fm, n2m = arr(J, "fr_dry")[keep], arr(J, "fr_mix")[keep], arr(J, "n2_mix")[keep]
    n = sf.size
    print(f"hucre: {n}  | noktalar karada: {sum(J['points']['land'])}/20")
    print(f"katman ort. RH: medyan {np.nanmedian(rh):.0f}%, aralik {np.nanmin(rh):.0f}-{np.nanmax(rh):.0f}%")
    print(f"doymus kalinlik orani: medyan {np.nanmedian(sf):.2f}; hic doymamis {np.mean(sf == 0)*100:.0f}%, "
          f">%50 doymus {np.mean(sf > 0.5)*100:.0f}%, tamamen doymus {np.mean(sf >= 0.999)*100:.0f}%")
    print(f"Fr kuru (seviye yontemi): tanimli {np.isfinite(fd).sum()}/{n}, maks {np.nanmax(fd):.2f}, >1: {np.nansum(fd > 1)}")
    print(f"Fr karisik (doymus seviyede Nm): tanimli {np.isfinite(fm).sum()}/{n}, maks {np.nanmax(fm):.2f}, "
          f">1: {np.nansum(fm > 1)}, N2<=0: {np.sum(n2m <= 0)}")
    ev = (t[keep] >= "2021-08-10 12:00") & (t[keep] <= "2021-08-11 15:00")
    print(f"olay (10 Ag 12 - 11 Ag 15): doymus oran medyan {np.nanmedian(sf[ev]):.2f}, "
          f"Fr karisik tanimsiz {np.mean(~np.isfinite(fm[ev]))*100:.0f}%, >1 {np.nansum(fm[ev] > 1)}")


def plot_map(J):
    nc = Dataset(sorted(glob(os.path.join(CAL, RUN, "wrfout_d02*")))[0])
    LA = np.asarray(nc["XLAT"][0]); LO = np.asarray(nc["XLONG"][0]); HG = np.asarray(nc["HGT"][0])
    LMk = np.asarray(nc["LANDMASK"][0]); nc.close()
    fig, ax = plt.subplots(figsize=(13, 11.5))
    ax.set_facecolor("#CFE4F2")
    cf = ax.contourf(LO, LA, np.where(LMk > 0.5, HG, np.nan), levels=TERRAIN_NORM.boundaries,
                     cmap=TERRAIN_CMAP, norm=TERRAIN_NORM, extend="max")
    ax.contour(LO, LA, LMk, [0.5], colors="k", linewidths=1.4)
    p = J["points"]
    ax.plot(p["lon"], p["lat"], "-", color="#B2182B", lw=2, zorder=4)
    ax.plot(p["lon"], p["lat"], "o", ms=9, mfc="#B2182B", mec="k", mew=1, zorder=5,
            label="Froude points (20, every 0.05°)")
    for la in (42.0, 42.2, 42.45, 42.7, 42.9):
        k = int(np.argmin(np.abs(np.array(p["lat"]) - la)))
        ax.plot(p["lon"][k], p["lat"][k], "o", ms=17, mfc="none", mec="k", mew=2.2, zorder=6)
    ax.plot([], [], "o", ms=17, mfc="none", mec="k", mew=2.2, label="Latitudes of Fig. 10a")
    ax.plot(34.32, 41.82, "*", ms=26, mfc="#FFD700", mec="k", mew=1.4, zorder=7,
            label="Analysis point (41.82°N, 34.32°E)")
    ax.set_xlim(33.3, 35.3); ax.set_ylim(41.3, 43.0)
    ax.set_aspect(1 / np.cos(np.radians(42)))
    ax.set_xlabel("Longitude (°E)", fontsize=BASE); ax.set_ylabel("Latitude (°N)", fontsize=BASE)
    ax.tick_params(labelsize=BASE - 2)
    ax.annotate("≈105 km", xy=(34.42, 42.42), fontsize=BASE - 2, rotation=90, va="center")
    ax.legend(loc="upper left", fontsize=BASE - 2, framealpha=0.95)
    cb = fig.colorbar(cf, ax=ax, shrink=0.75, pad=0.02); cb.set_label("Terrain (m)", fontsize=BASE)
    cb.ax.tick_params(labelsize=BASE - 2)
    save(fig, "demo_froude_cells_map"); plt.close(fig)


def plot_fields(J):
    t = pd.to_datetime(J["times"]); lats = np.array(J["lats"])
    sf, fd, fm, n2m = arr(J, "satfrac"), arr(J, "fr_dry"), arr(J, "fr_mix"), arr(J, "n2_mix")
    FR_LEVELS = np.arange(0.0, 1.01, 0.1)
    FR_CMAP = LinearSegmentedColormap.from_list("fr", ["#5E3C99", "#8073AC", "#B2ABD2", "#D8DAEB", "#F7F7F7",
                                                       "#FEE0B6", "#FDB863", "#E08214", "#B35806", "#7F3B08"])
    fig, axs = plt.subplots(3, 1, figsize=(19, 17), sharex=True)
    # (a) doymus kalinlik orani
    cf0 = axs[0].contourf(t, lats, sf.T, levels=np.arange(0, 1.01, 0.1), cmap="Blues")
    c = fig.colorbar(cf0, ax=axs[0], pad=0.01); c.set_label("Saturated fraction", fontsize=BASE)
    c.ax.tick_params(labelsize=BASE - 2)
    # (b) kuru Fr, (c) doyma durumuna gore Fr
    norm = BoundaryNorm(FR_LEVELS, ncolors=256, extend="max")
    for ax, f, n2 in ((axs[1], fd, None), (axs[2], fm, n2m)):
        cf = ax.contourf(t, lats, f.T, levels=FR_LEVELS, cmap=FR_CMAP, norm=norm, extend="max")
        ax.contour(t, lats, f.T, levels=[1.0], colors="k", linewidths=2.5)
        if n2 is not None:
            und = (n2 <= 0).astype(float)
            ax.contourf(t, lats, und.T, levels=[0.5, 1.5], colors="none", hatches=["///"], zorder=4)
            ax.contourf(t, lats, und.T, levels=[0.5, 1.5], colors=["0.55"], alpha=0.55, zorder=3)
        c = fig.colorbar(cf, ax=ax, pad=0.01, ticks=FR_LEVELS[::2]); c.set_label("Fr", fontsize=BASE)
        c.ax.tick_params(labelsize=BASE - 2)
    labs = ["(a) Saturated fraction of the 0–1655 m layer (RH ≥ 100% or cloud water)",
            "(b) Fr with the dry stability at all levels",
            "(c) Fr with the moist stability (Durran and Klemp, 1982) at saturated levels; grey hatched: N² ≤ 0, Fr undefined"]
    for ax, lab in zip(axs, labs):
        ax.axhline(COAST, color="k", lw=2, ls="-.")
        ax.set_ylabel("Latitude (°N)", fontsize=BASE); ax.tick_params(labelsize=BASE - 2)
        ax.text(0.005, 1.02, lab, transform=ax.transAxes, fontsize=BASE - 2, fontweight="bold", va="bottom")
        ax.set_xlim(pd.Timestamp(XLIM[0]), pd.Timestamp(XLIM[1]))
        ax.xaxis.set_major_locator(mdates.HourLocator(interval=12))
        ax.xaxis.set_minor_locator(mdates.HourLocator(interval=3))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M"))
    axs[-1].set_xlabel("Time (UTC)", fontsize=BASE)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.96, bottom=0.07, hspace=0.25)
    save(fig, "demo_froude_moist"); plt.close(fig)


if __name__ == "__main__":
    J = compute() if not os.path.exists(CACHE) or "--recompute" in sys.argv else json.load(open(CACHE, encoding="utf-8"))
    report(J); plot_map(J); plot_fields(J)
