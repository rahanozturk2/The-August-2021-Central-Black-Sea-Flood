# -*- coding: utf-8 -*-
"""
fig12_onoff.py -- Figure 12: Mountain-ON eksi Mountain-OFF fark alanlari.

(a) olay toplam yagisi farki (mm)
(b) 3000 m AMSL'de dusey hiz farki (m/s), 11 Agu 10:00 UTC

Iki panelde de kesikli siyah cizgi, arazinin fiilen duzlestirildigi bolgenin
sinirini gosterir (ON - OFF arazi farki 50 m). Bu onemli: duzlestirme sadece
Kure Daglarini degil, D02'nin %59.6'sini kapsiyor.

Panel (b) renk sinirlari hakkinda:
  Eski script vlim = max(3.0, p95) kullaniyordu, yani colorbar +-3'te doyuyordu
  ama metin maksimumu (14.46 m/s) aliniyordu. Burada olcek +-5'te tutulur
  (yapinin gorunmesi icin) ama extend="both" ile asilan degerler belli edilir ve
  maksimum noktasi ayrica isaretlenip degeriyle etiketlenir.
"""
import os
import sys
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from matplotlib.colors import BoundaryNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE

HERE = os.path.dirname(os.path.abspath(__file__))
from paths import CAL, DATA, OBS, IDEAL
CACHE = os.path.join(DATA, "onoff.json")
DEG = "°"

PLEV = np.array([-500, -400, -300, -200, -100, -50, -25, 25, 50,
                 100, 200, 300, 400, 500])
WLEV = np.arange(-15, 15.1, 1.5)          # Rev1: +-15 (eskiden +-5, 14.46'lik maksimum doyuyordu)


def add_grid(ax):
    gl = ax.gridlines(draw_labels=True, lw=0.8, color="0.35", alpha=0.45,
                      linestyle=":", zorder=8)
    gl.top_labels = gl.right_labels = False
    gl.xlabel_style = {"size": BASE - 2}
    gl.ylabel_style = {"size": BASE - 2}
    gl.xlocator = mticker.MultipleLocator(1)
    gl.ylocator = mticker.MultipleLocator(0.5)


def main():
    use_style()
    D = json.load(open(CACHE, encoding="utf-8"))
    LAT = np.array(D["lat"]); LON = np.array(D["lon"])
    dp = np.array(D["dprecip"])
    dw = np.array([[np.nan if v is None else v for v in r] for r in D["dw"]])

    # duzlestirilen bolge siniri
    from netCDF4 import Dataset
    nc = Dataset(os.path.join(DATA, "wrf_static_d02.nc"))
    h = {"ON": np.asarray(nc.variables["HGT"][0]), "OFF": np.asarray(nc.variables["HGT_OFF"][0])}
    nc.close()
    dh = h["ON"] - h["OFF"]

    proj = ccrs.PlateCarree()
    fig = plt.figure(figsize=(20, 8.4))
    axA = fig.add_axes([0.05, 0.215, 0.44, 0.765], projection=proj)
    axB = fig.add_axes([0.545, 0.215, 0.44, 0.765], projection=proj)
    caxA = fig.add_axes([0.08, 0.10, 0.38, 0.035])
    caxB = fig.add_axes([0.575, 0.10, 0.38, 0.035])

    for ax in (axA, axB):
        ax.set_extent([LON.min(), LON.max(), LAT.min(), LAT.max()], crs=proj)
        ax.set_facecolor("#F2F2F2")
        add_grid(ax)

    # ---------------- (a) yagis farki ----------------
    cfa = axA.contourf(LON, LAT, dp, levels=PLEV, cmap="BrBG", extend="both",
                       norm=BoundaryNorm(PLEV, 256, extend="both"),
                       transform=proj, zorder=2)
    i = np.unravel_index(np.nanargmax(np.where(h["ON"] > 1, dp, -9e9)), dp.shape)
    axA.plot(LON[i], LAT[i], marker="*", ms=30, mfc="#F2C200", mec="#111111",
             mew=2.0, ls="none", transform=proj, zorder=9)
    axA.annotate(f"+{dp[i]:.0f} mm", xy=(LON[i], LAT[i]), xytext=(33.35, 42.60),
                 fontsize=BASE - 2, fontweight="bold", transform=proj, zorder=10,
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#111111",
                           lw=1.8, alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", lw=2.0, color="#111111",
                                 shrinkA=0, shrinkB=8))
    axA.text(0.012, 0.975, "(a)", transform=axA.transAxes, fontsize=BASE, fontweight="bold", va="top",
             zorder=12, bbox=dict(boxstyle="round,pad=0.15", fc="w", ec="none", alpha=0.85))

    # ---------------- (b) dusey hiz farki ----------------
    cfb = axB.contourf(LON, LAT, dw, levels=WLEV, cmap="RdBu_r", extend="both",
                       norm=BoundaryNorm(WLEV, 256, extend="both"),
                       transform=proj, zorder=2)
    j = np.unravel_index(np.nanargmax(dw), dw.shape)
    axB.plot(LON[j], LAT[j], marker="o", ms=17, mfc="none", mec="#111111",
             mew=3.0, ls="none", transform=proj, zorder=9)
    axB.annotate(f"maximum  $\\Delta w$ = {dw[j]:+.2f} m s$^{{-1}}$\n"
                 f"{LAT[j]:.2f}{DEG}N, {LON[j]:.2f}{DEG}E",
                 xy=(LON[j], LAT[j]), xytext=(33.35, 42.55),
                 fontsize=BASE - 2, fontweight="bold", transform=proj, zorder=10,
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#B2182B",
                           lw=1.8, alpha=0.96),
                 arrowprops=dict(arrowstyle="-|>", lw=2.0, color="#B2182B",
                                 shrinkA=0, shrinkB=10))
    axB.text(0.012, 0.975, "(b)", transform=axB.transAxes, fontsize=BASE, fontweight="bold", va="top",
             zorder=12, bbox=dict(boxstyle="round,pad=0.15", fc="w", ec="none", alpha=0.85))

    # ---------------- ortak katmanlar ----------------
    for ax in (axA, axB):
        ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=1.6,
                       edgecolor="#111111", zorder=6)
        ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=1.0,
                       edgecolor="#555555", zorder=6)

    cb = fig.colorbar(cfa, cax=caxA, orientation="horizontal", ticks=PLEV[::2])
    cb.set_label("$\\Delta$ precipitation, ON $-$ OFF (mm)", fontsize=BASE)
    cb.ax.tick_params(labelsize=BASE - 2)
    cb2 = fig.colorbar(cfb, cax=caxB, orientation="horizontal",
                       ticks=np.arange(-15, 15.1, 5))
    cb2.set_label("$\\Delta w$, ON $-$ OFF (m s$^{-1}$)", fontsize=BASE)
    cb2.ax.tick_params(labelsize=BASE - 2)

    save(fig, "figure_12_on_off")
    plt.close(fig)

    print(f"  (a) kara maksimumu {dp[i]:+.1f} mm @ {LAT[i]:.3f}N {LON[i]:.3f}E")
    print(f"  (b) dw maksimumu   {dw[j]:+.2f} m/s @ {LAT[j]:.3f}N {LON[j]:.3f}E")
    print(f"      duzlestirilen alan: {100*(dh > 50).mean():.1f}% of D02")


if __name__ == "__main__":
    main()
