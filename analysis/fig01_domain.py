# -*- coding: utf-8 -*-
"""
fig01_domain.py -- Figure 1: WRF model setup (domain configuration and terrain).

Panel (a) D01 (dx = 3 km) genel gorunum, D02 kutusu isaretli.
Panel (b) D02 (dx = 1 km) yakin plan; 34.32E analiz kesiti, kilit istasyonlar
          ve model yagis maksimumu isaretli.

Arazi kaynagi: KONTROL run'inin kendi HGT alani (era5_micro28new_sstoff),
boylece figur modelin gercekten kullandigi orografiyi gosterir.
DIKKAT: Calisma/geo_em.d02.nc Mountain-OFF dosyasidir (max 244 m), kullanilmaz.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from netCDF4 import Dataset

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import use_style, save, BASE

from paths import CAL, DATA, OBS, IDEAL
RUN = os.path.join(CAL, "era5_micro28new_sstoff")
WRFF = "wrfout_{dom}_2021-08-11_00_00_00"

# --- analiz geometrisi (bu oturumda dogrulandi) ---
XSEC_LON = 34.32
XSEC_N, XSEC_S = 42.2551, 41.4007      # Fig.2 mesafe ekseninin 0 km ve 95 km uclari
PMAX = (41.823, 34.324)                # MP28 kontrol run'inda simule yagis maksimumu

STATIONS = [
    ("Bozkurt/Mamatlar", 41.7947, 34.1275, 457.5),
    ("Devrekani", 41.7728, 34.0442, 391.2),
]

OCEAN = "#CFE4F2"
LANDBG = "#E8E3DB"
RED = "#C81E1E"

TERRAIN = LinearSegmentedColormap.from_list("kure", [
    (0.000, "#4F8B55"), (0.100, "#79A95E"), (0.200, "#A8C36A"),
    (0.320, "#D8D389"), (0.460, "#CBA968"), (0.620, "#B08350"),
    (0.780, "#8E6440"), (0.900, "#A98D7C"), (1.000, "#F0EAE4"),
])
LEVELS = np.array([0, 100, 200, 400, 600, 800, 1000, 1250,
                   1500, 1750, 2000, 2250, 2500, 2750])

DEG = "\u00b0"


def load(dom):
    # static fields shipped with the repo (extracted from wrfout, see 22_make_public_fields.py)
    nc = Dataset(os.path.join(DATA, f"wrf_static_{dom}.nc"))
    h = np.asarray(nc.variables["HGT"][0])
    la = np.asarray(nc.variables["XLAT"][0])
    lo = np.asarray(nc.variables["XLONG"][0])
    lm = np.asarray(nc.variables["LANDMASK"][0])
    nc.close()
    return h, la, lo, lm


def outline(la, lo):
    x = np.concatenate([lo[0, :], lo[:, -1], lo[-1, ::-1], lo[::-1, 0]])
    y = np.concatenate([la[0, :], la[:, -1], la[-1, ::-1], la[::-1, 0]])
    return x, y


def draw_base(ax, h, la, lo, lm, norm):
    ax.set_facecolor(OCEAN)
    ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor=OCEAN, zorder=0)
    ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor=LANDBG, zorder=0)
    hm = np.where(lm > 0.5, h, np.nan)
    cf = ax.contourf(lo, la, hm, levels=LEVELS, cmap=TERRAIN, norm=norm,
                     extend="max", transform=ccrs.PlateCarree(), zorder=1)
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=1.6,
                   edgecolor="#1A1A1A", zorder=4)
    ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=1.2,
                   edgecolor="#444444", zorder=4)
    return cf


def add_grid(ax, dx, dy):
    gl = ax.gridlines(draw_labels=True, lw=0.8, color="0.35", alpha=0.5,
                      linestyle=":", zorder=5)
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": BASE - 3}
    gl.ylabel_style = {"size": BASE - 3}
    gl.xlocator = mticker.MultipleLocator(dx)
    gl.ylocator = mticker.MultipleLocator(dy)
    return gl


def main():
    use_style()
    h1, la1, lo1, lm1 = load("d01")
    h2, la2, lo2, lm2 = load("d02")
    norm = BoundaryNorm(LEVELS, ncolors=256, extend="max")

    proj = ccrs.PlateCarree()
    fig = plt.figure(figsize=(21.5, 10.4))
    axA = fig.add_axes([0.045, 0.20, 0.435, 0.74], projection=proj)
    axB = fig.add_axes([0.530, 0.20, 0.435, 0.74], projection=proj)

    # ------------------------- (a) D01 -------------------------
    pad = 0.45
    axA.set_extent([lo1.min() - pad, lo1.max() + pad,
                    la1.min() - pad, la1.max() + pad], crs=proj)
    draw_base(axA, h1, la1, lo1, lm1, norm)
    add_grid(axA, 2, 1)

    x1, y1 = outline(la1, lo1)
    axA.plot(x1, y1, color="#111111", lw=3.0, transform=proj, zorder=6)
    x2, y2 = outline(la2, lo2)
    axA.plot(x2, y2, color=RED, lw=3.4, transform=proj, zorder=7)

    axA.text(lo1.min() + 0.20, la1.max() - 0.22,
             "D01\n$\\Delta x$ = 3 km", fontsize=BASE, fontweight="bold",
             va="top", ha="left", transform=proj, zorder=8,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#111111",
                       lw=2.0, alpha=0.93))
    axA.text(lo2.max() - 0.08, la2.min() + 0.14,
             "D02\n$\\Delta x$ = 1 km", fontsize=BASE - 1, fontweight="bold",
             color=RED, va="bottom", ha="right", transform=proj, zorder=8,
             bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=RED,
                       lw=2.0, alpha=0.93))
    axA.text(34.4, 43.42, "B L A C K   S E A", fontsize=BASE - 1, style="italic",
             color="#1B4F72", ha="center", va="center", transform=proj, zorder=8,
             path_effects=[pe.withStroke(linewidth=3.0, foreground="white")])
    axA.text(33.0, 39.45, "T \u00dc R K \u0130 Y E", fontsize=BASE - 3,
             color="#5A5048", ha="center", va="center", transform=proj, zorder=8)
    axA.set_title("(a)  Nested domain configuration", fontsize=BASE + 2,
                  fontweight="bold", pad=12)

    # ------------------------- (b) D02 -------------------------
    axB.set_extent([lo2.min(), lo2.max(), la2.min(), la2.max()], crs=proj)
    cf = draw_base(axB, h2, la2, lo2, lm2, norm)
    hm2 = np.where(lm2 > 0.5, h2, np.nan)
    axB.contour(lo2, la2, hm2, levels=[1500, 2000], colors="#3A2A1A",
                linewidths=[1.2, 1.8], alpha=0.7,
                transform=ccrs.PlateCarree(), zorder=3)
    add_grid(axB, 1, 0.5)

    axB.plot([XSEC_LON, XSEC_LON], [XSEC_S, XSEC_N], color="#111111", lw=4.2,
             ls=(0, (7, 3)), transform=proj, zorder=8,
             label="Cross-section at 34.32" + DEG + "E (Figs. 2, 11, 14)")
    for yy in (XSEC_N, XSEC_S):
        axB.plot([XSEC_LON - 0.11, XSEC_LON + 0.11], [yy, yy], color="#111111",
                 lw=4.2, transform=proj, zorder=8)
    axB.text(XSEC_LON + 0.14, XSEC_N + 0.03, "34.32" + DEG + "E",
             fontsize=BASE - 3, fontweight="bold", va="bottom", ha="left",
             transform=proj, zorder=9,
             bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#111111",
                       lw=1.6, alpha=0.92))

    for i, (_, y, x, _) in enumerate(STATIONS):
        axB.plot(x, y, marker="o", ms=16, mfc=RED, mec="white", mew=2.4, ls="none",
                 transform=proj, zorder=10,
                 label="MGM rain gauge" if i == 0 else None)
    axB.plot(PMAX[1], PMAX[0], marker="*", ms=32, mfc="#F2C200", mec="#111111",
             mew=2.0, ls="none", transform=proj, zorder=11,
             label="Simulated precipitation maximum (41.82" + DEG + "N, 34.32" + DEG + "E)")

    # Etiketler: Bozkurt yukari-sol, Devrekani asagi-sol -> oklar kesismez
    axB.annotate("Bozkurt/Mamatlar", xy=(34.1275, 41.7947),
                 xytext=(33.22, 42.42), fontsize=BASE - 4, fontweight="bold",
                 ha="center", transform=proj, zorder=12,
                 bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=RED,
                           lw=1.8, alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", lw=2.0, color=RED,
                                 shrinkA=0, shrinkB=7))
    axB.annotate("Devrekani", xy=(34.0442, 41.7728),
                 xytext=(33.12, 41.14), fontsize=BASE - 4, fontweight="bold",
                 ha="center", transform=proj, zorder=12,
                 bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=RED,
                           lw=1.8, alpha=0.95),
                 arrowprops=dict(arrowstyle="-|>", lw=2.0, color=RED,
                                 shrinkA=0, shrinkB=7))
    axB.text(35.55, 42.72, "B L A C K   S E A", fontsize=BASE - 1, style="italic",
             color="#1B4F72", ha="center", va="center", transform=proj, zorder=8,
             path_effects=[pe.withStroke(linewidth=3.0, foreground="white")])
    axB.text(34.95, 41.63, "K \u00dc R E   M T S .", fontsize=BASE - 2,
             fontweight="bold", color="#2E2013", rotation=-13, ha="center",
             va="center", transform=proj, zorder=8,
             path_effects=[pe.withStroke(linewidth=3.5, foreground="white")])
    axB.set_title("(b)  Inner domain and analysis transect", fontsize=BASE + 2,
                  fontweight="bold", pad=12)

    leg = axB.legend(loc="lower left", fontsize=BASE - 5, framealpha=0.95,
                     borderpad=0.5, handletextpad=0.6)
    leg.set_zorder(13)

    # ------------------------- colorbar -------------------------
    cax = fig.add_axes([0.20, 0.085, 0.60, 0.036])
    cb = fig.colorbar(cf, cax=cax, orientation="horizontal", ticks=LEVELS)
    cb.set_label("Terrain elevation (m above mean sea level)", fontsize=BASE)
    cb.ax.tick_params(labelsize=BASE - 4)
    cb.outline.set_linewidth(1.4)

    save(fig, "figure_01_domain")
    plt.close(fig)


if __name__ == "__main__":
    main()
