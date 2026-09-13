# -*- coding: utf-8 -*-
"""
fig10_froude.py -- Figure 10: upstream Froude sayisi ve yagis.

(a) Secilmis upstream enlemlerde Fr zaman serisi + analiz noktasindaki saatlik yagis
(b) Fr'nin enlem-zaman alani -- kiyidan acik denize gecisi gosterir

Fr = U_cross / (N*h),  h = 1655 m (makalenin Agnesi uydurmasinin etkin dag
yuksekligi, §2.4). Eski notebook 1500 m kullaniyordu; fark Fr'de yaklasik +%10.

Zaman ekseni: yagis sutunlari SOL KENAR etiketli (Fig. 7 ile ayni konvansiyon),
saatin ortasina cizilir. Fr anlik bir buyukluk oldugu icin tam saatte cizilir.
"""
import os
import sys
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE
from paths import DATA

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(DATA, "froude.json")

HKEY = "h1655"
SHOW_LATS = [42.0, 42.2, 42.45, 42.7, 42.9]
LINE_COLORS = ["#B2182B", "#D6604D", "#4393C3", "#2166AC", "#053061"]
XLIM = ("2021-08-09 12:00", "2021-08-12 06:00")
DEG = "°"

FR_LEVELS = np.arange(0.0, 1.01, 0.1)
FR_CMAP = LinearSegmentedColormap.from_list("fr", [
    "#5E3C99", "#8073AC", "#B2ABD2", "#D8DAEB", "#F7F7F7",
    "#FEE0B6", "#FDB863", "#E08214", "#B35806", "#7F3B08"])


def main():
    use_style()
    D = json.load(open(CACHE, encoding="utf-8"))
    t = pd.to_datetime(D["times"])
    lats = np.array(D["lats"])
    fr = np.array([[np.nan if v is None else v for v in row] for row in D["fr"][HKEY]])
    pr = np.array(D["hourly"], float)
    HALF = pd.Timedelta(minutes=30)

    fig = plt.figure(figsize=(19.0, 12.8))
    axA = fig.add_axes([0.075, 0.545, 0.845, 0.395])
    axB = fig.add_axes([0.075, 0.115, 0.845, 0.345])
    cax = fig.add_axes([0.932, 0.115, 0.016, 0.345])

    # ---------------- (a) secilmis enlemlerde Fr + yagis ----------------
    axP = axA.twinx()
    axP.bar(t + HALF, pr, width=1 / 26, color="#9DBDD6", alpha=0.75,
            edgecolor="#5A7E96", lw=0.6, zorder=1,
            label="Hourly precipitation at 41.82$\\degree$N, 34.32$\\degree$E")
    axP.set_ylabel("Hourly precipitation (mm h$^{-1}$)", fontsize=BASE - 1,
                   color="#3A6C8C")
    axP.tick_params(axis="y", labelcolor="#3A6C8C", labelsize=BASE - 4)
    axP.set_ylim(0, 78)
    axP.grid(False)

    for la, c in zip(SHOW_LATS, LINE_COLORS):
        k = int(np.argmin(np.abs(lats - la)))
        axA.plot(t, fr[:, k], color=c, lw=3.0 if abs(la - 42.0) < 1e-6 else 2.0,
                 zorder=5, label=f"{lats[k]:.2f}{DEG}N")
    axA.axhline(1.0, color="#111111", lw=2.2, ls="--", zorder=4)
    axA.text(pd.Timestamp(XLIM[1]) - pd.Timedelta(hours=2), 1.025,
             "critical value  Fr = 1", fontsize=BASE - 5, fontweight="bold",
             ha="right", va="bottom", zorder=6)
    axA.set_ylim(0, 1.13)
    axA.set_ylabel("Froude number  Fr = U/(Nh)", fontsize=BASE - 1)
    axA.set_zorder(axP.get_zorder() + 1)
    axA.patch.set_visible(False)
    axA.grid(True, ls=":", alpha=0.45)
    axA.set_title("(a)  Upstream Froude number at selected latitudes, with the "
                  "precipitation at the analysis point",
                  fontsize=BASE, fontweight="bold", pad=10)

    h1, l1 = axA.get_legend_handles_labels()
    h2, l2 = axP.get_legend_handles_labels()
    axA.legend(h1 + h2, l1 + l2, loc="upper left", ncol=6, fontsize=BASE - 7,
               framealpha=0.96, columnspacing=1.0, handlelength=1.8,
               handletextpad=0.5, borderpad=0.45)

    # ---------------- (b) enlem-zaman alani ----------------
    norm = BoundaryNorm(FR_LEVELS, ncolors=256, extend="max")
    cf = axB.contourf(t, lats, fr.T, levels=FR_LEVELS, cmap=FR_CMAP, norm=norm,
                      extend="max", zorder=2)
    cl = axB.contour(t, lats, fr.T, levels=[0.3, 0.5, 0.7], colors="#222222",
                     linewidths=[0.9, 1.5, 0.9], zorder=3)
    axB.clabel(cl, fmt="%.1f", fontsize=BASE - 8, inline=True)
    axB.axhline(41.949, color="#111111", lw=2.4, ls="-.", zorder=4)
    axB.text(pd.Timestamp(XLIM[1]) - pd.Timedelta(hours=2), 41.985, "coastline",
             fontsize=BASE - 6, ha="right", va="bottom", style="italic", zorder=5,
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="none", alpha=0.85))
    axB.set_ylabel("Latitude along 34.32$\\degree$E (" + DEG + "N)", fontsize=BASE - 1)
    axB.set_xlabel("Time (UTC)", fontsize=BASE)
    axB.grid(True, ls=":", alpha=0.35)
    axB.set_title("(b)  Latitude" + "–" + "time evolution of the Froude number "
                  "upstream of the barrier",
                  fontsize=BASE, fontweight="bold", pad=10)

    cb = fig.colorbar(cf, cax=cax, ticks=FR_LEVELS[::2])
    cb.set_label("Fr", fontsize=BASE - 1)
    cb.ax.tick_params(labelsize=BASE - 5)

    for ax in (axA, axB):
        ax.set_xlim(pd.Timestamp(XLIM[0]), pd.Timestamp(XLIM[1]))
        ax.xaxis.set_major_locator(mdates.HourLocator(interval=6))
        ax.xaxis.set_minor_locator(mdates.HourLocator(interval=1))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M"))
        ax.tick_params(axis="x", labelsize=BASE - 5)
    axA.set_xticklabels([])
    axA.set_xlabel("")

    save(fig, "figure_10_froude")
    plt.close(fig)

    k42 = int(np.argmin(np.abs(lats - 42.0)))
    m = (t >= "2021-08-11 06:00") & (t <= "2021-08-11 14:00")
    print(f"  h = 1655 m")
    print(f"  42.0N  9-10 Agu ort  : {np.nanmean(fr[(t < '2021-08-11'), k42]):.2f}")
    print(f"  42.0N  11 Agu 06-14  : {np.nanmin(fr[m, k42]):.2f} - {np.nanmax(fr[m, k42]):.2f}")
    print(f"  tum alan maksimumu   : {np.nanmax(fr):.2f}  (Fr>1 hucre: {int(np.nansum(fr>1))})")


if __name__ == "__main__":
    main()
