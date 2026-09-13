# -*- coding: utf-8 -*-
"""
fig13_centroid.py -- Figure 13: saatlik yagis alaninin agirlik merkezi.

(a) centroid enlemi vs zaman -- bes Mountain-ON kosumu + MP28 Mountain-OFF
(b) centroid konumlarinin haritasi, arazi uzerinde

Yontem: her saat, D02 icinde KARA uzerinde 5 mm/h esigini asan gridlerde
  lat_c = sum(P*lat)/sum(P),  lon_c = sum(P*lon)/sum(P)

Deniz noktalari disarida: soru "yagmur bariyere gore nerede dusuyor" ve deniz
iki kosumda da degistirilmedi; dahil edilirse ON'daki kuzeydogu deniz maksimumu
centroid'i kuzeye cekip kontrasti seyreltiyor.

BULGU: bes ON kosumu birbirine yapisik (yayilim ~15-25 km), MP28 OFF ise
75-98 km daha guneyde. Kontrast esikle birlikte GUCLENIYOR (20 mm/h esiginde
98.5 km), yani yagis ne kadar siddetliyse ON'da o kadar bariyere yapisiyor.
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
import matplotlib.ticker as mticker
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from netCDF4 import Dataset

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import (use_style, save, BASE, TERRAIN_LEVELS, TERRAIN_CMAP,
                     TERRAIN_NORM, OCEAN_C, LANDBG_C)

HERE = os.path.dirname(os.path.abspath(__file__))
from paths import CAL, DATA, OBS, IDEAL
CACHE = os.path.join(DATA, "centroid.json")

STYLE = {
    "MP6 ON":   dict(c="#E69F00", m="o", lw=1.8, z=4),
    "MP8 ON":   dict(c="#0072B2", m="s", lw=1.8, z=4),
    "MP9 ON":   dict(c="#009E73", m="^", lw=1.8, z=4),
    "MP10 ON":  dict(c="#CC79A7", m="D", lw=1.8, z=4),
    "MP28 ON":  dict(c="#D55E00", m="*", lw=3.6, z=6),
    "MP28 OFF": dict(c="#3B3B3B", m="X", lw=3.6, z=6),
}
LABEL = {"MP6 ON": "MP6, Mountain-ON", "MP8 ON": "MP8, Mountain-ON",
         "MP9 ON": "MP9, Mountain-ON", "MP10 ON": "MP10, Mountain-ON",
         "MP28 ON": "MP28, Mountain-ON (control)",
         "MP28 OFF": "MP28, Mountain-OFF"}
PHASE = ("2021-08-10 12:00:00", "2021-08-11 14:00:00")
COAST, CREST, BOZ = 41.9493, 41.7425, 41.7947
DEG = "°"
KM = 111.19


def main():
    use_style()
    D = json.load(open(CACHE, encoding="utf-8"))["data"]["land"]

    nc = Dataset(os.path.join(DATA, "wrf_static_d02.nc"))
    H = np.asarray(nc.variables["HGT"][0])
    LAT = np.asarray(nc.variables["XLAT"][0])
    LON = np.asarray(nc.variables["XLONG"][0])
    LM = np.asarray(nc.variables["LANDMASK"][0])
    nc.close()

    fig = plt.figure(figsize=(21.0, 10.0))
    axA = fig.add_axes([0.055, 0.135, 0.445, 0.80])
    axB = fig.add_axes([0.575, 0.135, 0.365, 0.80],
                       projection=ccrs.PlateCarree())

    # ---------------- (a) enlem vs zaman ----------------
    means = {}
    for name, st in STYLE.items():
        rows = [r for r in D[name] if r[1] is not None
                and PHASE[0] <= r[0] <= PHASE[1]]
        t = pd.to_datetime([r[0] for r in rows])
        la = np.array([r[1] for r in rows])
        lo = np.array([r[2] for r in rows])
        means[name] = (la.mean(), lo.mean(), la.min(), la.max())
        axA.plot(t, la, color=st["c"], lw=st["lw"], marker=st["m"],
                 ms=9 if name.endswith("OFF") or "28" in name else 6,
                 mec="white", mew=0.8, zorder=st["z"], label=LABEL[name])

    for y, lab, c in ((COAST, "coastline", "#1B4F72"),
                      (CREST, "ridge crest", "#3A2A1A"),
                      (BOZ, "Bozkurt gauge", "#C81E1E")):
        axA.axhline(y, color=c, lw=1.6, ls=":" if lab != "coastline" else "-.",
                    alpha=0.8, zorder=2)
        axA.text(pd.Timestamp(PHASE[1]) - pd.Timedelta(minutes=30), y + 0.012, lab,
                 fontsize=BASE - 7, color=c, ha="right", va="bottom",
                 style="italic", zorder=3)

    axA.set_ylabel("Centroid latitude (" + DEG + "N)", fontsize=BASE)
    axA.set_xlabel("Time (UTC)", fontsize=BASE)
    axA.xaxis.set_major_locator(mdates.HourLocator(interval=6))
    axA.xaxis.set_minor_locator(mdates.HourLocator(interval=1))
    axA.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H:%M"))
    axA.tick_params(axis="x", labelsize=BASE - 5)
    axA.grid(True, ls=":", alpha=0.45)
    axA.set_title("(a)  Latitude of the hourly precipitation centroid",
                  fontsize=BASE + 1, fontweight="bold", pad=11)
    axA.legend(loc="lower left", fontsize=BASE - 7, ncol=2, framealpha=0.96,
               columnspacing=1.0, handletextpad=0.5)

    on = [means[k][0] for k in means if k.endswith("ON")]
    dkm = (np.mean(on) - means["MP28 OFF"][0]) * KM
    axA.annotate(f"Mountain-OFF centroid lies\n{dkm:.0f} km further inland",
                 xy=(pd.Timestamp("2021-08-11 04:00"), means["MP28 OFF"][0]),
                 xytext=(pd.Timestamp("2021-08-10 13:00"), 40.72),
                 fontsize=BASE - 5, fontweight="bold", zorder=9,
                 bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#3B3B3B",
                           lw=2.0, alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", lw=2.2, color="#3B3B3B",
                                 shrinkA=0, shrinkB=6))

    # ---------------- (b) harita ----------------
    axB.set_extent([LON.min(), LON.max(), LAT.min(), LAT.max()],
                   crs=ccrs.PlateCarree())
    axB.set_facecolor(OCEAN_C)
    axB.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor=OCEAN_C, zorder=0)
    hm = np.where(LM > 0.5, H, np.nan)
    axB.contourf(LON, LAT, hm, levels=TERRAIN_LEVELS, cmap=TERRAIN_CMAP,
                 norm=TERRAIN_NORM, extend="max", alpha=0.55,
                 transform=ccrs.PlateCarree(), zorder=1)
    axB.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=1.6,
                    edgecolor="#111111", zorder=5)

    for name, st in STYLE.items():
        rows = [r for r in D[name] if r[1] is not None
                and PHASE[0] <= r[0] <= PHASE[1]]
        la = np.array([r[1] for r in rows]); lo = np.array([r[2] for r in rows])
        axB.plot(lo, la, color=st["c"], lw=0.0, marker="o", ms=4.5, alpha=0.45,
                 ls="none", transform=ccrs.PlateCarree(), zorder=st["z"])
        axB.plot(means[name][1], means[name][0], color=st["c"], marker=st["m"],
                 ms=30 if "28" in name else 19, mec="#111111", mew=2.0,
                 ls="none", transform=ccrs.PlateCarree(), zorder=st["z"] + 4)

    gl = axB.gridlines(draw_labels=True, lw=0.8, color="0.35", alpha=0.45,
                       linestyle=":", zorder=6)
    gl.top_labels = gl.right_labels = False
    gl.xlabel_style = {"size": BASE - 6}
    gl.ylabel_style = {"size": BASE - 6}
    gl.xlocator = mticker.MultipleLocator(1)
    gl.ylocator = mticker.MultipleLocator(0.5)
    axB.set_title("(b)  Centroid positions over the model terrain",
                  fontsize=BASE + 1, fontweight="bold", pad=11)
    axB.text(0.982, 0.03, "small dots: hourly\nlarge symbols: phase mean",
             transform=axB.transAxes, ha="right", va="bottom",
             fontsize=BASE - 7, style="italic", zorder=9,
             bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#555555",
                       lw=1.2, alpha=0.94))

    save(fig, "figure_13_centroid")
    plt.close(fig)

    print(f"  {'kosum':10s} {'ort.lat':>8s} {'ort.lon':>8s} {'min':>8s} {'max':>8s}")
    for k, v in means.items():
        print(f"  {k:10s} {v[0]:8.3f} {v[1]:8.3f} {v[2]:8.3f} {v[3]:8.3f}")
    print(f"\n  bes ON ortalamasi {np.mean(on):.3f}N | OFF {means['MP28 OFF'][0]:.3f}N")
    print(f"  fark {dkm:.1f} km | ON'lar arasi yayilim {(max(on)-min(on))*KM:.1f} km")


if __name__ == "__main__":
    main()
