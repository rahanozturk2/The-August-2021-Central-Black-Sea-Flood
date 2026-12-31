# -*- coding: utf-8 -*-
# EN: Froude number over the upstream sea area 33.75-34.75E (Section 4.2).
"""
37_froude_area.py -- Rev1: Froude analizini cizgiden ALANA genislet.
Alan: 33.75-34.75E, kiyi - 42.90N, yalniz deniz noktalari; d02'de her 5. grid noktasi (~5 km).
Zaman: 96 saat (9 Ag 00 - 12 Ag 23 UTC; 16_froude.py ile ayni, son cikti haric).
Yontem 36_froude_moist.py ile ayni: 0-1655 m, U = -V katman ortalamasi, h = 1655 m,
  kuru N^2 her seviyede; "karisik" N^2: doymus seviyede Durran & Klemp (1982) Nm^2.
  Doymus: RH >= 99.5 % veya QCLOUD >= 0.01 g/kg (iki komsu seviye). theta_e gradyani da raporlanir.
Cikti: notes/froude_area.json, out/demo_froude_area.png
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
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cikofig import use_style, save, BASE

from paths import CAL, DATA, OBS, IDEAL; RUN = "era5_micro28new_sstoff"
LONR, LATR, STEP, H, NZ = (33.75, 34.75), (41.94, 42.905), 5, 1655.0, 22
G, LV, CP, RD, EPS = 9.81, 2.5e6, 1004.0, 287.0, 0.622
CACHE = os.path.join(DATA, "froude_area.json")


def qsat(tk, p):
    es = 611.2 * np.exp(17.67 * (tk - 273.15) / (tk - 29.65))
    return EPS * es / (p - es)


def compute():
    files = sorted(glob(os.path.join(CAL, RUN, "wrfout_d02*")))
    nc = Dataset(files[0]); LAT = np.asarray(nc["XLAT"][0]); LON = np.asarray(nc["XLONG"][0])
    LM = np.asarray(nc["LANDMASK"][0]); nc.close()
    box = (LAT >= LATR[0]) & (LAT <= LATR[1]) & (LON >= LONR[0]) & (LON <= LONR[1])
    I, J = np.where(box); i0, i1, j0, j1 = I.min(), I.max() + 1, J.min(), J.max() + 1
    sub = np.zeros_like(box); sub[i0:i1:STEP, j0:j1:STEP] = True
    pick = box & sub & (LM < 0.5)
    pi, pj = np.where(pick); pi_, pj_ = pi - i0, pj - j0
    print(f"nokta: {len(pi)} deniz noktasi (alan {i1-i0} x {j1-j0} grid)")
    Z, TH, TK, QV, QC, P, V, T = ([] for _ in range(8))
    for f in files:
        nc = Dataset(f)
        T += ["".join(r.astype(str)).replace("_", " ") for r in nc["Times"][:]]
        g = lambda n: np.asarray(nc[n][:, :NZ + 1 if n in ("PH", "PHB") else NZ, i0:i1, j0:j1])[:, :, pi_, pj_]
        zw = (g("PH") + g("PHB")) / G
        hgt = np.asarray(nc["HGT"][0, i0:i1, j0:j1])[pi_, pj_]
        Z.append(0.5 * (zw[:, :-1] + zw[:, 1:]) - hgt[None, None, :])
        th = g("T") + 300.0; p = g("P") + g("PB")
        TH.append(th); P.append(p); TK.append(th * (p / 1e5) ** 0.2857)
        QV.append(g("QVAPOR")); QC.append(g("QCLOUD"))
        v = np.asarray(nc["V"][:, :NZ, i0:i1 + 1, j0:j1])
        V.append(0.5 * (v[:, :, pi_, pj_] + v[:, :, pi_ + 1, pj_]))
        nc.close()
    Z, TH, TK, QV, QC, P, V = map(np.concatenate, (Z, TH, TK, QV, QC, P, V))
    keep = np.array([t < "2021-08-13" for t in T])                     # 96 saat
    Z, TH, TK, QV, QC, P, V = (a[keep] for a in (Z, TH, TK, QV, QC, P, V)); T = [t for t, k in zip(T, keep) if k]
    QS = qsat(TK, P); RH = 100 * QV / QS; SAT = (RH >= 99.5) | (QC >= 1e-5)
    QW = QV + QC; TE = TH * np.exp(LV * QV / (CP * TK))
    lo, up = slice(None, -1), slice(1, None)
    dz = Z[:, up] - Z[:, lo]
    inl = (Z[:, up] <= H + 0.5 * dz) & (Z[:, lo] >= 0)                  # yari seviye katman icinde
    tm = 0.5 * (TK[:, lo] + TK[:, up]); qsm = 0.5 * (QS[:, lo] + QS[:, up])
    nd2 = G / (0.5 * (TH[:, lo] + TH[:, up])) * (TH[:, up] - TH[:, lo]) / dz
    gm = G * (1 + LV * qsm / (RD * tm)) / (CP + LV ** 2 * qsm * EPS / (RD * tm ** 2))
    nm2 = (G / tm * ((TK[:, up] - TK[:, lo]) / dz + gm) * (1 + LV * qsm / (RD * tm))
           - G / (1 + 0.5 * (QW[:, lo] + QW[:, up])) * (QW[:, up] - QW[:, lo]) / dz)
    sat = SAT[:, lo] & SAT[:, up]
    w = dz * inl
    N2d = (nd2 * w).sum(1) / w.sum(1)
    N2m = (np.where(sat, nm2, nd2) * w).sum(1) / w.sum(1)
    N2e = (G / (0.5 * (TE[:, lo] + TE[:, up])) * (TE[:, up] - TE[:, lo]) / dz * w).sum(1) / w.sum(1)
    satf = (sat * w).sum(1) / w.sum(1)
    inm = (Z >= 0) & (Z <= H)
    U = (-V * inm).sum(1) / inm.sum(1)
    RHm = (RH * inm).sum(1) / inm.sum(1)
    Frd = np.where(N2d > 0, U / (np.sqrt(np.abs(N2d)) * H), np.nan)
    Frm = np.where(N2m > 0, U / (np.sqrt(np.abs(N2m)) * H), np.nan)
    J_ = dict(times=T, lat=LAT[pi, pj].tolist(), lon=LON[pi, pj].tolist())
    for k, a in (("fr_dry", Frd), ("fr_mix", Frm), ("n2_mix", N2m), ("n2_e", N2e), ("satfrac", satf), ("rh", RHm), ("u", U)):
        J_[k] = np.where(np.isnan(a), None, np.round(a, 6)).tolist()
    json.dump(J_, open(CACHE, "w", encoding="utf-8"))
    return J_


def A(J, k):
    return np.array([[np.nan if v is None else v for v in r] for r in J[k]], float)


def main():
    J = compute() if not os.path.exists(CACHE) or "--recompute" in sys.argv else json.load(open(CACHE, encoding="utf-8"))
    t = pd.to_datetime(J["times"]); la, lo = np.array(J["lat"]), np.array(J["lon"])
    fd, fm, n2m, n2e, sf, rh = (A(J, k) for k in ("fr_dry", "fr_mix", "n2_mix", "n2_e", "satfrac", "rh"))
    n = fd.size
    print(f"hucre: {fd.shape[0]} saat x {fd.shape[1]} nokta = {n}")
    print(f"katman RH medyan {np.nanmedian(rh):.0f}% | hic doymus seviye yok {np.mean(sf == 0)*100:.0f}% | "
          f">yarisi doymus {np.mean(sf > 0.5)*100:.1f}%")
    print(f"theta_e ile N2<0 (potansiyel kararsiz): {np.mean(n2e < 0)*100:.0f}%")
    print(f"KURU Fr: maks {np.nanmax(fd):.2f}, 99. yuzdelik {np.nanpercentile(fd, 99):.2f}, >1: {np.nansum(fd > 1)} "
          f"({np.nansum(fd > 1)/n*100:.2f}%), N2<=0: {np.isnan(fd).sum()}")
    print(f"KARISIK Fr: <1 olan {np.nansum(fm < 1)/n*100:.1f}%, >1: {np.nansum(fm > 1)} ({np.nansum(fm > 1)/n*100:.2f}%), "
          f"tanimsiz: {np.isnan(fm).sum()} ({np.isnan(fm).sum()/n*100:.2f}%)")
    ev = (t >= "2021-08-10 12:00") & (t <= "2021-08-11 15:00")
    print(f"olay (10 Ag 12 - 11 Ag 15): kuru Fr>1 {np.nansum(fd[ev] > 1)}, karisik Fr<1 {np.nansum(fm[ev] < 1)/fm[ev].size*100:.1f}%")
    near = la < 42.1
    print(f"kiyiya 15 km icindeki noktalar ({near.sum()}): kuru Fr maks {np.nanmax(fd[:, near]):.2f}, "
          f"karisik Fr<1 {np.nansum(fm[:, near] < 1)/fm[:, near].size*100:.1f}%")

    s = sf > 0
    print(f"doymus seviyesi olan hucre: {s.sum()} ({s.mean()*100:.1f}%); bunlarin icinde nemli Fr>=1 "
          f"{np.nansum(fm[s] >= 1)/s.sum()*100:.0f}%, tanimsiz {np.isnan(fm[s]).sum()/s.sum()*100:.0f}%; "
          f"doymus seviyesi olmayan hucrede nemli Fr>=1: {np.nansum(fm[~s] >= 1)}")
    use_style()
    fig = plt.figure(figsize=(24, 16))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 0.8], left=0.05, right=0.97, top=0.95, bottom=0.07,
                          wspace=0.32, hspace=0.3)
    from matplotlib.colors import ListedColormap
    # Fr skalasi: 0-1 mor->turuncu, >= 1 ayri pembe-bordo tonlar
    FR_LEV = [0, .2, .4, .5, .6, .7, .8, .9, 1.0, 1.5, 2.0, 3.0]
    FR_CM = ListedColormap(["#5E3C99", "#8C7BBA", "#C9C1E0", "#F2EEF7", "#FEE0B6", "#FDB863", "#E08214", "#B35806",
                            "#E7298A", "#B5006B", "#67001F"])
    FR_CM.set_over("#2B0010")
    sat_any = sf > 0
    maps = (("(a) Max. dry Fr", np.nanmax(fd, 0), FR_LEV, FR_CM, "Fr"),
            ("(b) Max. Fr, moist stability\n     at saturated levels", np.nanmax(fm, 0), FR_LEV, FR_CM, "Fr"),
            ("(c) Hours with moist Fr ≥ 1\n     or undefined", 100 * np.mean(~(fm < 1), 0),
             [0, 1, 2, 3, 4, 5, 6, 8, 10], plt.get_cmap("Reds", 8), "% of hours"),
            ("(d) Hours with a saturated\n     level below 1655 m", 100 * np.mean(sat_any, 0),
             [0, 5, 10, 15, 20, 25, 30, 40], plt.get_cmap("Blues", 7), "% of hours"))
    for k, (lab, val, lev, cmap, cl) in enumerate(maps):
        ax = fig.add_subplot(gs[0, k]); ax.set_facecolor("0.85")
        sc = ax.scatter(lo, la, c=val, cmap=cmap, norm=BoundaryNorm(lev, cmap.N), s=230,
                        marker="s", edgecolor="none")
        ax.set_xlim(33.72, 34.78); ax.set_ylim(41.93, 42.93); ax.set_aspect(1 / np.cos(np.radians(42.4)))
        ax.set_xticks([33.8, 34.2, 34.6]); ax.set_yticks([42.0, 42.2, 42.4, 42.6, 42.8])
        ax.tick_params(labelsize=BASE - 2)
        ax.text(0, 1.02, lab, transform=ax.transAxes, fontsize=BASE - 2, fontweight="bold", va="bottom")
        c = fig.colorbar(sc, ax=ax, shrink=0.9, pad=0.03, extend="max",
                         ticks=lev if len(lev) < 10 else [0, .4, .6, .8, 1, 1.5, 2, 3])
        c.ax.tick_params(labelsize=BASE - 2); c.set_label(cl, fontsize=BASE - 2)
    ax = fig.add_subplot(gs[1, :])
    ax2 = ax.twinx()
    gt1 = 100 * np.mean(fm >= 1, 1); und = 100 * np.mean(np.isnan(fm), 1); sat_p = 100 * np.mean(sat_any, 1)
    ax2.bar(t, gt1, width=1 / 26, color="#E7298A", alpha=0.8, label="Moist Fr ≥ 1, % of cells")
    ax2.bar(t, und, width=1 / 26, bottom=gt1, color="0.4", alpha=0.8, label="Moist Fr undefined (N² ≤ 0), % of cells")
    ax2.plot(t, sat_p, color="#2171B5", lw=2.5, label="Cells with a saturated level, %")
    ax2.set_ylim(0, 60); ax2.set_ylabel("Cells (%)", fontsize=BASE); ax2.tick_params(labelsize=BASE - 2)
    ax.plot(t, np.nanmax(fd, 1), color="#B35806", lw=3.5, label="Dry Fr, maximum over the area", zorder=5)
    ax.plot(t, np.nanmedian(fd, 1), color="#5E3C99", lw=3.5, label="Dry Fr, median over the area", zorder=5)
    ax.axhline(1, color="k", lw=1.5, ls=":")
    ax.set_zorder(ax2.get_zorder() + 1); ax.patch.set_visible(False)
    ax.set_ylim(0, 1.5); ax.set_ylabel("Dry Fr", fontsize=BASE); ax.tick_params(labelsize=BASE - 2)
    ax.set_xlim(pd.Timestamp("2021-08-09 12:00"), pd.Timestamp("2021-08-12 06:00"))
    ax.xaxis.set_major_locator(mdates.HourLocator(interval=12))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M"))
    ax.set_xlabel("Time (UTC)", fontsize=BASE)
    ax.text(0, 1.02, "(e) Time evolution over the area", transform=ax.transAxes, fontsize=BASE - 2,
            fontweight="bold", va="bottom")
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=BASE - 2, ncol=2, framealpha=0.95)
    save(fig, "demo_froude_area"); plt.close(fig)


if __name__ == "__main__":
    main()
