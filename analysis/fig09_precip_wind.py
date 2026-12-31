# -*- coding: utf-8 -*-
"""
fig09_precip_wind.py -- Figure 9: olay toplam yagisi + 10 m ruzgar alani.

Kontrol kosumu (MP28). Yagis alani, Fig. 5 ile **ayni renk skalasini** kullanir
(cikofig.PRECIP_*), boylece gozlem (kriging), uydu (IMERG) ve model dogrudan
karsilastirilabilir.

Eski figur (notebook CELL 112) "gist_ncar" gokkusagi skalasini ve 10-500 mm
seviyelerini kullaniyordu; Fig. 5 ile karsilastirilamiyordu.

Zaman: 11 Agu 10:00 UTC -- MP28'in maksimum yagis noktasinda sutun yagmur
iceriginin pik yaptigi an (Fig. 8 ile ayni an).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import matplotlib.patheffects as pe
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from netCDF4 import Dataset
from glob import glob

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import (use_style, save, BASE, PRECIP_LEVELS, PRECIP_CMAP,
                     PRECIP_NORM, PRECIP_LABEL)

from paths import CAL, DATA, OBS, IDEAL
RUN = "era5_micro28new_sstoff"
WHEN = "2021-08-11 10:00:00"
BOX = dict(lat=(41.5, 42.0), lon=(33.5, 35.0))
DEG = "\u00b0"
MS_TO_KT = 1.943844


def main():
    use_style()

    # event total and 10-m wind at WHEN, shipped with the repo (22_make_public_fields.py)
    nc = Dataset(os.path.join(DATA, "wrf_d02_surface_fields.nc"))
    tot, LAT, LON, HGT, LM = (np.asarray(nc[v][:]) for v in ("PTOT_MP28", "XLAT", "XLONG", "HGT", "LANDMASK"))
    assert WHEN in nc["U10_MP28"].long_name
    U = np.asarray(nc["U10_MP28"][:]) * MS_TO_KT
    V = np.asarray(nc["V10_MP28"][:]) * MS_TO_KT
    nc.close()

    box = ((LAT >= BOX["lat"][0]) & (LAT <= BOX["lat"][1]) &
           (LON >= BOX["lon"][0]) & (LON <= BOX["lon"][1]))
    iy, ix = np.unravel_index(np.argmax(np.where(box, tot, -1)), tot.shape)
    print(f"  olay toplami maksimumu : {tot[iy,ix]:.1f} mm @ "
          f"{LAT[iy,ix]:.3f}N {LON[iy,ix]:.3f}E")
    spd = np.hypot(U, V) / MS_TO_KT
    print(f"  10 m ruzgar ({WHEN}) : maks {spd.max():.1f} m/s, "
          f"deniz ortalamasi {spd[LM < 0.5].mean():.1f} m/s, "
          f"kara ortalamasi {spd[LM > 0.5].mean():.1f} m/s")

    proj = ccrs.PlateCarree()
    fig = plt.figure(figsize=(18.0, 12.4))
    ax = fig.add_axes([0.06, 0.155, 0.82, 0.835], projection=proj)
    ax.set_extent([LON.min(), LON.max(), LAT.min(), LAT.max()], crs=proj)
    ax.set_facecolor("#EDEDED")
    ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#E6EFF5", zorder=0)
    ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor="#EDEAE4", zorder=0)

    # Rev1: arazinin gosterimi icin varyantlar (komut satiri: terrain | hillshade | contours | single)
    from cikofig import TERRAIN_CMAP, TERRAIN_NORM
    from matplotlib.lines import Line2D
    VAR = sys.argv[1] if len(sys.argv) > 1 else "terrain"
    hm = np.where(LM > 0.5, HGT, np.nan)
    ct = None; extra = []
    if VAR == "terrain":            # opak yagis + yumusatilmis 1000/1500 m arazi konturlari
        from scipy.ndimage import gaussian_filter
        hs_ = gaussian_filter(HGT, sigma=4)            # 1 km grid -> ~4 km yumusatma
        cf = ax.contourf(LON, LAT, tot, levels=PRECIP_LEVELS, cmap=PRECIP_CMAP,
                         norm=PRECIP_NORM, extend="max", transform=proj, zorder=2)
        halo = [pe.withStroke(linewidth=5.0, foreground="white")]
        cs = ax.contour(LON, LAT, hs_, levels=[1000, 1500], colors="#2B1A0C", linewidths=[2.0, 3.2],
                        transform=proj, zorder=3)
        cs.set_path_effects(halo)
        lb = ax.clabel(cs, fmt="%d m", fontsize=BASE - 2, inline=True, inline_spacing=2)
        for t in lb:
            t.set_path_effects([pe.withStroke(linewidth=3.0, foreground="white")])
        extra = [(Line2D([], [], color="#2B1A0C", lw=2.0), "1000 m terrain contour (smoothed)"),
                 (Line2D([], [], color="#2B1A0C", lw=3.6), "1500 m terrain contour (smoothed)")]
    elif VAR == "hillshade":        # gri golgeli rolyef + yari saydam yagis
        from matplotlib.colors import LightSource
        hs = LightSource(azdeg=315, altdeg=40).hillshade(HGT, vert_exag=6, dx=1000, dy=1000)
        ax.pcolormesh(LON, LAT, np.where(LM > 0.5, hs, np.nan), cmap="gray", vmin=0.0, vmax=1.15,
                      shading="auto", transform=proj, zorder=1)
        cf = ax.contourf(LON, LAT, np.where(tot >= 5, tot, np.nan), levels=PRECIP_LEVELS, cmap=PRECIP_CMAP,
                         norm=PRECIP_NORM, extend="max", alpha=0.45, transform=proj, zorder=2)
    else:                           # opak yagis + arazi konturlari
        cf = ax.contourf(LON, LAT, tot, levels=PRECIP_LEVELS, cmap=PRECIP_CMAP,
                         norm=PRECIP_NORM, extend="max", transform=proj, zorder=2)
        lv, lw_ = ([1000, 1500], [2.0, 3.0]) if VAR == "contours" else ([1000], [2.6])
        cs = ax.contour(LON, LAT, hm, levels=lv, colors="#2B1A0C", linewidths=lw_, transform=proj, zorder=3)
        ax.clabel(cs, fmt="%d m", fontsize=BASE - 2, inline=True, inline_spacing=2)
        extra = [(Line2D([], [], color="#2B1A0C", lw=2.4),
                  "1000 and 1500 m terrain contours" if VAR == "contours" else "1000 m terrain contour")]

    sk = 11
    ax.barbs(LON[::sk, ::sk], LAT[::sk, ::sk], U[::sk, ::sk], V[::sk, ::sk],
             transform=proj, length=7.2, linewidth=1.1, color="#1A1A1A",
             zorder=6, barb_increments=dict(half=5, full=10, flag=50))

    # Table 2 / skor kutusu -- metinde "high-impact coastal box" diye geciyor
    bx = [33.0, 35.5, 35.5, 33.0, 33.0]
    by = [41.5, 41.5, 42.25, 42.25, 41.5]
    ax.plot(bx, by, color="#111111", lw=2.6, ls=(0, (7, 4)), transform=proj,
            zorder=8, label="High-impact box (Table 2 scores)")

    ax.plot(LON[iy, ix], LAT[iy, ix], marker="*", ms=34, mfc="#F2C200",
            mec="#111111", mew=2.2, ls="none", transform=proj, zorder=9,
            label=f"Simulated maximum over land ({tot[iy,ix]:.0f} mm)")

    ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=1.8,
                   edgecolor="#111111", zorder=7)
    ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=1.1,
                   edgecolor="#555555", zorder=7)

    gl = ax.gridlines(draw_labels=True, lw=0.8, color="0.35", alpha=0.45,
                      linestyle=":", zorder=8)
    gl.top_labels = gl.right_labels = False
    gl.xlabel_style = {"size": BASE - 2}
    gl.ylabel_style = {"size": BASE - 2}
    gl.xlocator = mticker.MultipleLocator(1)
    gl.ylocator = mticker.MultipleLocator(0.5)

    ax.text(35.45, 42.66, "B L A C K   S E A", fontsize=BASE - 1, style="italic",
            color="#1B4F72", ha="center", va="center", transform=proj, zorder=8,
            path_effects=[pe.withStroke(linewidth=3.0, foreground="white")])
    ax.text(34.95, 41.60, "K Ü R E   M T S .", fontsize=BASE - 2, fontweight="bold",
            color="#2E2013", rotation=-13, ha="center", va="center",
            transform=proj, zorder=8,
            path_effects=[pe.withStroke(linewidth=4.0, foreground="white")])

    h, l = ax.get_legend_handles_labels()
    for hh, ll in extra:
        h.append(hh); l.append(ll)
    leg = ax.legend(h, l, loc="lower left", fontsize=BASE - 2, framealpha=0.96)
    leg.set_zorder(12)

    if ct is not None:
        tax = fig.add_axes([0.895, 0.20, 0.018, 0.74])
        tb = fig.colorbar(ct, cax=tax, orientation="vertical")
        tb.set_label("Model terrain (m)", fontsize=BASE); tb.ax.tick_params(labelsize=BASE - 2)
    cax = fig.add_axes([0.10, 0.07, 0.74, 0.030])
    cb = fig.colorbar(cf, cax=cax, orientation="horizontal", ticks=PRECIP_LEVELS)
    cb.set_label(PRECIP_LABEL, fontsize=BASE)
    cb.ax.tick_params(labelsize=BASE - 2)
    for t in cb.ax.get_xticklabels()[1::2]:
        t.set_visible(False)
    cb.outline.set_linewidth(1.4)

    save(fig, "figure_09_precip_wind" if VAR == "terrain" else f"figure_09_test_{VAR}")
    plt.close(fig)


if __name__ == "__main__":
    main()
