# -*- coding: utf-8 -*-
"""
fig14_redistribution.py -- Figure 14: precipitation over land, vapour transport, latitude profile and vapour inflow
across the coastline, Mountain-ON (MP28) and Mountain-OFF. Data: 29, 30, 31 and 38.
"""
import os, sys, json, importlib.util
from paths import DATA, REPO
import numpy as np
import pandas as pd
import matplotlib
from netCDF4 import Dataset
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import LinearSegmentedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cikofig import use_style, save, PRECIP_CMAP, SCHEMES
spec = importlib.util.spec_from_file_location("rd", os.path.join(HERE, "29_redistribution.py"))
rd = importlib.util.module_from_spec(spec); spec.loader.exec_module(rd)
spec = importlib.util.spec_from_file_location("bp", os.path.join(HERE, "38_box_precip.py"))
bp = importlib.util.module_from_spec(spec); spec.loader.exec_module(bp)
X =json.load(open(os.path.join(DATA, "redistribution_extra.json"), encoding="utf-8"))
B = json.load(open(os.path.join(DATA, "moisture_budget.json"), encoding="utf-8"))
FS = 20; FSS = 18                                          # metin / en kucuk yazi
EDGES = [41.2, 41.6, 41.8]
C_ON, C_OFF = SCHEMES["MP28 (Aerosol)"]["color"], "0.15"
STY = {"MP28 ON": (C_ON, "-", 3.6), "MP28 OFF": (C_OFF, "-", 3.6)}
GEO_OFF = os.path.join(REPO, "model", "geo_em_mountain_off", "geo_em.d02.nc")
IVT_LIM = (150.0, 700.0)
_STOPS = [(150, "#ffffcc"), (220, "#d9f0a3"), (290, "#78c679"), (340, "#31a354"), (380, "#41b6c4"),
          (420, "#1d91c0"), (460, "#225ea8"), (500, "#0c2c84"), (560, "#fd8d3c"), (620, "#f03b20"), (700, "#bd0026")]
IVT_CMAP = LinearSegmentedColormap.from_list(
    "ivt", [((v - IVT_LIM[0]) / (IVT_LIM[1] - IVT_LIM[0]), c) for v, c in _STOPS], N=256)
EXT = (32.65, 36.3, 40.27, 42.92)


def name(k):
    return k.replace("MP28 ON", "Mountain-ON").replace("MP28 OFF", "Mountain-OFF")


def mapax(ax, left, bottom):
    ax.set_xlim(EXT[:2]); ax.set_ylim(EXT[2:]); ax.set_aspect(1 / np.cos(np.radians(41.5)))
    ax.set_xticks([33, 34, 35, 36]); ax.tick_params(labelsize=FSS)
    if bottom:
        ax.set_xlabel("Longitude (°E)", fontsize=FSS)
    else:
        ax.set_xticklabels([])
    if left:
        ax.set_ylabel("Latitude (°N)", fontsize=FSS)
    else:
        ax.set_yticklabels([])


def main():
    use_style()
    F = {k: rd.load(rd.RUNS[k]) for k in ("MP28 ON", "MP28 OFF")}
    fig = plt.figure(figsize=(19, 19))
    # haritalar | yagis renk cubugu | bosluk | IVT renk cubugu | haritalar
    top = fig.add_gridspec(2, 5, left=0.075, right=0.985, top=0.975, bottom=0.465,
                           width_ratios=[1, 0.045, 0.40, 0.045, 1], hspace=0.16, wspace=0.04)
    bot = fig.add_gridspec(1, 2, left=0.08, right=0.98, top=0.40, bottom=0.06, wspace=0.28)
    lev = [0, 10, 25, 50, 75, 100, 150, 200, 300, 400, 500]
    sk = (slice(None, None, 22), slice(None, None, 22))
    for c, k in enumerate(("MP28 ON", "MP28 OFF")):
        h, T, LAT, LON, LM, AREA = F[k]
        ax = fig.add_subplot(top[c, 0]); ax.set_facecolor("#CFE4F2")
        cf = ax.contourf(LON, LAT, np.where(LM == 1, h.sum(0), np.nan), levels=lev, cmap=PRECIP_CMAP, extend="max")
        ax.contour(LON, LAT, LM, [0.5], colors="k", linewidths=1.2)
        for e in EDGES:
            ax.axhline(e, color="k", ls=":", lw=1.2)
        mland, msea = bp.masks(LAT, LON, LM)
        ax.contour(LON, LAT, mland.astype(float), [0.5], colors="#C51B7D", linewidths=3.0, zorder=5)
        ax.contour(LON, LAT, msea.astype(float), [0.5], colors="#08519C", linewidths=3.0, linestyles="--", zorder=5)
        ax.text(33.05, 41.05, "land box", color="#C51B7D", fontsize=FSS, fontweight="bold", va="bottom", zorder=6,
                bbox=dict(boxstyle="round,pad=0.12", fc="w", ec="none", alpha=0.85))
        ax.text(35.95, 42.74, "sea box", color="#08519C", fontsize=FSS, fontweight="bold", ha="right", va="top", zorder=6,
                bbox=dict(boxstyle="round,pad=0.12", fc="w", ec="none", alpha=0.85))
        la, lo = X[k]["centroids"]["acc_all"]
        ax.plot(lo, la, "o", ms=18, mfc="w", mec="k", mew=2.6, zorder=6)
        ax.annotate(f"{la:.2f}°N", (lo, la), xytext=(14, -5) if k == "MP28 ON" else (-14, -5),
                    textcoords="offset points", ha="left" if k == "MP28 ON" else "right", fontsize=FSS, fontweight="bold", bbox=dict(boxstyle="round,pad=0.15", fc="w", ec="k", alpha=0.9))
        if k == "MP28 OFF":                       # Mountain-OFF arazisinin D02 icinde yukseldigi serit (> 30 m)
            with Dataset(GEO_OFF) as nc:
                z = np.asarray(nc["HGT_M"][0]); tr = (z > 30) & (LM == 1); tr[:, :270] = False
            ax.contourf(LON, LAT, tr.astype(float), levels=[0.5, 1.5], colors="none", hatches=["////"], zorder=4)
            ax.contour(LON, LAT, tr.astype(float), [0.5], colors="k", linewidths=1.6, zorder=5)
        mapax(ax, True, c == 1)
        ax.set_title(f"({'ac'[c]}) {name(k)}: precipitation", fontsize=FSS, loc="left")
    for c, k in enumerate(("MP28 ON", "MP28 OFF")):
        d = np.load(os.path.join(DATA, f"ivt_mean_{k.replace(' ', '_')}.npz"))
        ax = fig.add_subplot(top[c, 4])
        pc = ax.pcolormesh(d["lon"], d["lat"], np.hypot(d["u"], d["v"]), cmap=IVT_CMAP,
                           vmin=IVT_LIM[0], vmax=IVT_LIM[1], shading="auto")
        ax.contour(d["lon"], d["lat"], d["land"].astype(float), [0.5], colors="k", linewidths=1.4)
        ax.quiver(d["lon"][sk], d["lat"][sk], d["u"][sk], d["v"][sk], color="k", scale=7000, width=0.004)
        mapax(ax, False, c == 1)
        ax.set_title(f"({'bd'[c]}) {name(k)}: vapour transport", fontsize=FSS, loc="left")
    cb = fig.colorbar(cf, cax=fig.add_subplot(top[:, 1]), orientation="vertical")
    cb.set_label("Precipitation over land (mm)", fontsize=FSS); cb.ax.tick_params(labelsize=FSS)
    cb = fig.colorbar(pc, cax=fig.add_subplot(top[:, 3]), orientation="vertical", extend="both")
    cb.ax.yaxis.set_ticks_position("left"); cb.ax.yaxis.set_label_position("left")
    cb.set_label("Vapour transport (kg m$^{-1}$ s$^{-1}$)", fontsize=FSS); cb.ax.tick_params(labelsize=FSS)

    ax = fig.add_subplot(bot[:, 0])
    for k, (c, ls, lw) in STY.items():
        ax.plot(1e3 * X[k]["phase_land_km3"] * np.array(X[k]["lat_share"]), X[k]["lat_bins"], color=c, ls=ls, lw=lw,
                label=name(k))
    for e in EDGES:
        ax.axhline(e, color="k", ls=":", lw=1.2)
    ax.set_ylim(40.25, 42.15)
    ax.set_ylabel("Latitude (°N)", fontsize=FSS)
    ax.set_xlabel("Land precipitation per 0.05° (10$^{-3}$ km³)", fontsize=FSS)
    ax.set_title("(e) Land precipitation by latitude", fontsize=FSS, loc="left")
    ax.tick_params(labelsize=FSS); ax.set_xlim(0, 175); ax.legend(fontsize=FSS, loc="lower right", bbox_to_anchor=(1.0, 0.16), framealpha=0.95)
    ax.grid(True, ls=":", alpha=0.5)

    ax = fig.add_subplot(bot[0, 1])  # (f) yalniz buhar girisi
    for k, col in (("MP28 ON", C_ON), ("MP28 OFF", C_OFF)):
        s = B[k]["series"]
        t = pd.to_datetime([x.replace("_", " ") for x in s["time"]])
        tag = name(k).replace("Mountain-", "")
        ax.plot(t, np.array(s["coast_in"]) * 3600 / 1e12, color=col, lw=3.4, label=name(k))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M")); ax.xaxis.set_major_locator(mdates.HourLocator(interval=8))
    ax.set_ylabel("km³ h$^{-1}$", fontsize=FSS); ax.tick_params(labelsize=FSS); ax.grid(True, ls=":", alpha=0.5)
    ax.set_title("(f) Vapour inflow across the coastline", fontsize=FSS, loc="left")
    ax.legend(fontsize=FSS, loc="upper left", framealpha=0.95); ax.set_ylim(0, 0.5)
    ax.set_xlabel("Time (UTC)", fontsize=FSS)

    save(fig, "figure_14_redistribution")
    plt.close(fig)
    print("ok")


if __name__ == "__main__":
    main()
