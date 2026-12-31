# -*- coding: utf-8 -*-
"""
fig_terrain_onoff.py -- Mountain-ON / Mountain-OFF arazi karsilastirmasi,
her iki domain icin.

  (a) D01 Mountain-ON     (b) D01 Mountain-OFF
  (c) D02 Mountain-ON     (d) D02 Mountain-OFF

Manuscript §2.3 duzlestirme islemini sozle anlatiyor ama hicbir yerde
gostermiyor. Bu figur, deneyde arazinin NEREDE ve NE KADAR degistirildigini
belgeler -- ON-OFF fark alanlarinin (Fig. 12) dogru yorumlanmasi icin gerekli.

Bulgular:
  D01: %37.6 duzlestirilmis (gecis dahil 39.35-42.10N, 31.15-36.86E),
       kara ortalamasi 1054 -> 503 m, disarida kalan daglar duruyor (max 2601 m)
  D02: %59.6 duzlestirilmis (40.23-42.08N, 32.63-36.18E),
       kara ortalamasi 938 -> 13 m, karanin tamami duz
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from netCDF4 import Dataset

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import (use_style, save, BASE, TERRAIN_LEVELS, TERRAIN_CMAP,
                     TERRAIN_NORM, OCEAN_C, LANDBG_C)

from paths import CAL, DATA, OBS, IDEAL
FILE = "wrfout_{dom}_2021-08-11_00_00_00"
RUNS = {"ON": "era5_micro28new_sstoff", "OFF": "era5_micro28_sstoff_mountainoff"}
TITLES = {("d01", "ON"): "(a)  D01  ($\\Delta x$ = 3 km)  ·  Mountain-ON",
          ("d01", "OFF"): "(b)  D01  ·  Mountain-OFF",
          ("d02", "ON"): "(c)  D02  ($\\Delta x$ = 1 km)  ·  Mountain-ON",
          ("d02", "OFF"): "(d)  D02  ·  Mountain-OFF"}
DEG = "°"


def load(run, dom):
    nc = Dataset(os.path.join(DATA, f"wrf_static_{dom}.nc"))
    h = np.asarray(nc.variables["HGT" if run == RUNS["ON"] else "HGT_OFF"][0])
    la = np.asarray(nc.variables["XLAT"][0])
    lo = np.asarray(nc.variables["XLONG"][0])
    lm = np.asarray(nc.variables["LANDMASK"][0])
    nc.close()
    return h, la, lo, lm


def outline(la, lo):
    x = np.concatenate([lo[0, :], lo[:, -1], lo[-1, ::-1], lo[::-1, 0]])
    y = np.concatenate([la[0, :], la[:, -1], la[-1, ::-1], la[::-1, 0]])
    return x, y


def add_grid(ax, dx, dy):
    gl = ax.gridlines(draw_labels=True, lw=0.8, color="0.35", alpha=0.45,
                      linestyle=":", zorder=8)
    gl.top_labels = gl.right_labels = False
    gl.xlabel_style = {"size": BASE - 7}
    gl.ylabel_style = {"size": BASE - 7}
    gl.xlocator = mticker.MultipleLocator(dx)
    gl.ylocator = mticker.MultipleLocator(dy)


def main():
    use_style()
    D = {}
    for dom in ("d01", "d02"):
        for tag, run in RUNS.items():
            D[(dom, tag)] = load(run, dom)

    proj = ccrs.PlateCarree()
    fig = plt.figure(figsize=(19.5, 15.2))
    pos = {("d01", "ON"):  [0.055, 0.545, 0.415, 0.395],
           ("d01", "OFF"): [0.535, 0.545, 0.415, 0.395],
           ("d02", "ON"):  [0.055, 0.115, 0.415, 0.365],
           ("d02", "OFF"): [0.535, 0.115, 0.415, 0.365]}

    _, la2, lo2, _ = D[("d02", "ON")]
    x2, y2 = outline(la2, lo2)

    cf = None
    for key, box in pos.items():
        dom, tag = key
        h, la, lo, lm = D[key]
        ax = fig.add_axes(box, projection=proj)
        ax.set_extent([lo.min(), lo.max(), la.min(), la.max()], crs=proj)
        ax.set_facecolor(OCEAN_C)
        ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor=OCEAN_C, zorder=0)
        ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor=LANDBG_C, zorder=0)

        hm = np.where(lm > 0.5, h, np.nan)
        cf = ax.contourf(lo, la, hm, levels=TERRAIN_LEVELS, cmap=TERRAIN_CMAP,
                         norm=TERRAIN_NORM, extend="max", transform=proj, zorder=2)
        ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=1.5,
                       edgecolor="#111111", zorder=6)
        ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=1.0,
                       edgecolor="#555555", zorder=6)
        add_grid(ax, 2 if dom == "d01" else 1, 1 if dom == "d01" else 0.5)

        if dom == "d01":
            ax.plot(x2, y2, color="#C81E1E", lw=2.6, transform=proj, zorder=7)
            ax.text(lo2.max() - 0.1, la2.min() + 0.15, "D02", color="#C81E1E",
                    fontsize=BASE - 4, fontweight="bold", ha="right", va="bottom",
                    transform=proj, zorder=8,
                    bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#C81E1E",
                              lw=1.6, alpha=0.93))

        land = hm[np.isfinite(hm)]
        ax.text(0.982, 0.035,
                f"land max {np.nanmax(hm):.0f} m\nland mean {land.mean():.0f} m",
                transform=ax.transAxes, ha="right", va="bottom",
                fontsize=BASE - 7, fontweight="bold", zorder=10,
                bbox=dict(boxstyle="round,pad=0.28", fc="white",
                          ec="#111111" if tag == "ON" else "#7A1C17",
                          lw=1.6, alpha=0.95))
        ax.set_title(TITLES[key], fontsize=BASE - 1, fontweight="bold", pad=9)

    cax = fig.add_axes([0.255, 0.048, 0.49, 0.026])
    cb = fig.colorbar(cf, cax=cax, orientation="horizontal", ticks=TERRAIN_LEVELS)
    cb.set_label("Terrain elevation (m above mean sea level)", fontsize=BASE - 1)
    cb.ax.tick_params(labelsize=BASE - 7)
    cb.outline.set_linewidth(1.3)

    save(fig, "figure_S1_terrain_ON_OFF")
    plt.close(fig)

    for dom in ("d01", "d02"):
        hON, la, lo, lm = D[(dom, "ON")]
        hOF, _, _, _ = D[(dom, "OFF")]
        d = hON - hOF
        m = d > 50
        print(f"  {dom.upper()}: kara ort {hON[lm>.5].mean():.0f} -> "
              f"{hOF[lm>.5].mean():.0f} m | duzlestirilen %{100*m.mean():.1f} | "
              f"{la[m].min():.2f}-{la[m].max():.2f}N {lo[m].min():.2f}-{lo[m].max():.2f}E")


if __name__ == "__main__":
    main()
