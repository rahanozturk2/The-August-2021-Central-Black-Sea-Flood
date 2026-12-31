# -*- coding: utf-8 -*-
"""
fig05_obs_precip.py -- Figure 5: gozlenen olay toplam yagisi.

(a) MGM istasyon kayitlarinin ordinary kriging interpolasyonu
(b) GPM IMERG Late Run (V07B) tahminleri

Ikisi de ayni pencerede (9 Agu 00:00 - 13 Agu 00:00 UTC = model periyodu),
ayni WRF D02 gridinde ve ayni renk skalasinda (cikofig.PRECIP_*).

DIKKAT -- IMERG birim duzeltmesi:
  IMERG_WRFgrid_hourly.nc iki yarim-saatlik ORANI (mm/hr) toplamis, ortalamasini
  almamis. Her deger gercek saatlik birikimin tam 2 katidir. Burada 0.5 ile
  carpilarak duzeltiliyor. Dogrulama: 09_imerg_fix.py
"""
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from netCDF4 import Dataset

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cikofig import (use_style, save, BASE, PRECIP_LEVELS, PRECIP_CMAP,
                     PRECIP_NORM, PRECIP_LABEL)

from paths import REPO, DATA, OBS
TOTALS = os.path.join(OBS, "mgm_event_totals.csv")
# corrected IMERG (already in mm per hour, left-edge labelled) and the D02 grid
IMERG = os.path.join(DATA, "IMERG_LateRun_V07B_hourly_D02grid.nc")
D02 = os.path.join(REPO, "model", "geo_em", "geo_em.d02.nc")

# Gozlem penceresi = model periyodu: 9 Agu 00:00 -> 13 Agu 00:00 UTC (96 saat).
# IMERG saatlik etiketleri SOL KENAR'dir ("09:00" = 09:00-10:00 araligi), bu yuzden
# toplamda son etiket 12 Agu 23:00'tir. Dogrulandi: .nc'deki 11 Agu 09:00 degeri,
# ham S090000 ve S093000 dosyalarinin toplamina birebir esit.
WIN = ("2021-08-09 00:00:00", "2021-08-13 00:00:00")   # istasyon toplami icin
IMERG_LAST_LABEL = "2021-08-12T23"                      # 96. saatlik etiket
IMERG_FIX = 1.0              # repo file is already corrected (see 09_imerg_fix.py)
MASK_KM = 45.0               # kriging'in gecerli sayildigi azami istasyon uzakligi
DEG = "\u00b0"


# --------------------------------------------------------------- yardimcilar
def km_xy(lat, lon, lat0, lon0):
    """kucuk alan icin duzlemsel yaklasim (km)."""
    x = (lon - lon0) * 111.320 * np.cos(np.deg2rad(lat0))
    y = (lat - lat0) * 110.574
    return x, y


def exp_variogram(h, nugget, sill, rng):
    return nugget + (sill - nugget) * (1.0 - np.exp(-3.0 * h / rng))


def fit_variogram(x, y, v, nbin=10, lag_max=120.0):
    """Ustel varyogram; nugget = 0 sabit.

    Nugget sifir alinir, boylece ordinary kriging TAM interpolatordur ve
    istasyon noktalarinda olculen degeri birebir verir (Table 1 ile tutarli).
    Yagis olcerleri dogru kabul edilir; kisa mesafedeki degiskenlik olcum
    gurultusu degil, gercek alt-grid orografik degiskenliktir.
    """
    n = len(v)
    i, j = np.triu_indices(n, k=1)
    h = np.hypot(x[i] - x[j], y[i] - y[j])
    g = 0.5 * (v[i] - v[j]) ** 2
    hmax = lag_max
    edges = np.linspace(0, hmax, nbin + 1)
    hc, gc = [], []
    for k in range(nbin):
        m = (h >= edges[k]) & (h < edges[k + 1])
        if m.sum() >= 12:
            hc.append(h[m].mean())
            gc.append(g[m].mean())
    hc, gc = np.asarray(hc), np.asarray(gc)
    from scipy.optimize import curve_fit

    def model(hh, sill, rng):
        return exp_variogram(hh, 0.0, sill, rng)

    popt, _ = curve_fit(model, hc, gc, p0=[gc.max(), hmax / 2.0],
                        bounds=([0, 1.0], [5 * gc.max(), 4 * hmax]), maxfev=40000)
    return (0.0, popt[0], popt[1]), hc, gc


def ordinary_kriging(sx, sy, sv, gx, gy, params):
    """OK: (n+1)x(n+1) sistem bir kez cozulur, tum grid vektorel."""
    n = len(sv)
    hss = np.hypot(sx[:, None] - sx[None, :], sy[:, None] - sy[None, :])
    K = np.zeros((n + 1, n + 1))
    K[:n, :n] = exp_variogram(hss, *params)
    np.fill_diagonal(K[:n, :n], 0.0)
    K[:n, n] = 1.0
    K[n, :n] = 1.0
    Kinv = np.linalg.pinv(K)

    g = gx.ravel()
    gyr = gy.ravel()
    out = np.empty(g.size)
    step = 20000
    for s in range(0, g.size, step):
        e = min(s + step, g.size)
        hgs = np.hypot(sx[:, None] - g[None, s:e], sy[:, None] - gyr[None, s:e])
        rhs = np.vstack([exp_variogram(hgs, *params), np.ones((1, e - s))])
        w = Kinv @ rhs
        out[s:e] = sv @ w[:n, :]
    return out.reshape(gx.shape)


def add_grid(ax, dx=1.0, dy=0.5):
    gl = ax.gridlines(draw_labels=True, lw=0.8, color="0.35", alpha=0.45,
                      linestyle=":", zorder=6)
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": BASE - 4}
    gl.ylabel_style = {"size": BASE - 4}
    gl.xlocator = mticker.MultipleLocator(dx)
    gl.ylocator = mticker.MultipleLocator(dy)
    return gl


# --------------------------------------------------------------------- main
def main():
    use_style()

    nc = Dataset(D02)
    LAT = np.asarray(nc.variables["XLAT_M"][0])
    LON = np.asarray(nc.variables["XLONG_M"][0])
    LM = np.asarray(nc.variables["LANDMASK"][0])
    nc.close()

    # ---- istasyon toplamlari (model penceresi) ----
    # station event totals over WIN, derived from the MGM hourly records
    # (see data/obs/README.md)
    st = pd.read_csv(TOTALS)
    st = st[st.valid_precip == 1].reset_index(drop=True)      # five stations without a valid rain record are excluded
    print(f"  istasyon sayisi = {len(st)}   max = {st.tot.max():.1f} mm "
          f"({st.loc[st.tot.idxmax(), 'Istasyon_Adi']})")

    lat0, lon0 = float(LAT.mean()), float(LON.mean())
    sx, sy = km_xy(st.lat.values, st.lon.values, lat0, lon0)
    sv = st.tot.values.astype(float)
    gx, gy = km_xy(LAT, LON, lat0, lon0)

    params, hc, gc = fit_variogram(sx, sy, sv)
    print(f"  varyogram (ustel): nugget={params[0]:.1f}  sill={params[1]:.1f}  "
          f"range={params[2]:.1f} km")

    krig = ordinary_kriging(sx, sy, sv, gx, gy, params)
    krig = np.clip(krig, 0.0, None)

    # gecerlilik maskesi: kara + istasyona yakinlik
    dmin = np.full(gx.shape, np.inf)
    for a, b in zip(sx, sy):
        dmin = np.minimum(dmin, np.hypot(gx - a, gy - b))
    valid = (LM > 0.5) & (dmin <= MASK_KM)
    krig_m = np.where(valid, krig, np.nan)
    print(f"  kriging maskesi: kara + <= {MASK_KM:.0f} km  "
          f"-> gecerli grid orani {100*valid.mean():.1f}%")
    print(f"  kriging max (maskeli) = {np.nanmax(krig_m):.1f} mm")

    # ---- IMERG ----
    x = xr.open_dataset(IMERG)["precip"]
    sel = x.sel(time=slice(WIN[0].replace(" ", "T"), IMERG_LAST_LABEL))
    im = sel.sum("time").values * IMERG_FIX
    print(f"  IMERG zaman adimi = {sel.sizes['time']} "
          f"({str(sel.time.values[0])[:16]} -> {str(sel.time.values[-1])[:16]}, sol kenar)")
    x.close()
    print(f"  IMERG max (duzeltilmis) = {np.nanmax(im):.1f} mm")

    # ------------------------------------------------------------------ cizim
    proj = ccrs.PlateCarree()
    fig = plt.figure(figsize=(21.0, 9.6))
    axA = fig.add_axes([0.045, 0.20, 0.435, 0.74], projection=proj)
    axB = fig.add_axes([0.530, 0.20, 0.435, 0.74], projection=proj)

    ext = [LON.min(), LON.max(), LAT.min(), LAT.max()]
    for ax in (axA, axB):
        ax.set_extent(ext, crs=proj)
    # (a): kriging'in gecerli olmadigi her yer notr gri -> yagis rengiyle karismaz
    axA.set_facecolor("#D2D2D2")
    # (b): IMERG tum alani kapsar
    axB.set_facecolor("#D2D2D2")
    axB.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#E6EFF5", zorder=0)
    axB.add_feature(cfeature.LAND.with_scale("10m"), facecolor="#EDEAE4", zorder=0)

    cf = axA.contourf(LON, LAT, krig_m, levels=PRECIP_LEVELS, cmap=PRECIP_CMAP,
                      norm=PRECIP_NORM, extend="max", transform=proj, zorder=2)
    axB.contourf(LON, LAT, im, levels=PRECIP_LEVELS, cmap=PRECIP_CMAP,
                 norm=PRECIP_NORM, extend="max", transform=proj, zorder=2)

    for ax in (axA, axB):
        ax.add_feature(cfeature.COASTLINE.with_scale("10m"), lw=1.6,
                       edgecolor="#111111", zorder=5)
        ax.add_feature(cfeature.BORDERS.with_scale("10m"), lw=1.1,
                       edgecolor="#555555", zorder=5)
        add_grid(ax)

    axA.scatter(st.lon, st.lat, s=52, c="none", edgecolors="#111111", linewidths=1.6,
                transform=proj, zorder=7, label="MGM rain gauge")
    leg = axA.legend(loc="lower left", fontsize=BASE - 4, framealpha=1.0)
    leg.set_zorder(20)
    leg.get_frame().set_edgecolor("#111111")

    axA.text(0.985, 0.028, "grey: no gauge coverage", transform=axA.transAxes,
             ha="right", va="bottom", fontsize=BASE - 6, style="italic", zorder=20,
             bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#555555",
                       lw=1.2, alpha=0.95))
    axA.set_title("(a)  Rain-gauge analysis (ordinary kriging)",
                  fontsize=BASE + 2, fontweight="bold", pad=12)
    axB.set_title("(b)  GPM IMERG Late Run (V07B)",
                  fontsize=BASE + 2, fontweight="bold", pad=12)

    cax = fig.add_axes([0.20, 0.085, 0.60, 0.036])
    cb = fig.colorbar(cf, cax=cax, orientation="horizontal", ticks=PRECIP_LEVELS)
    cb.set_label(PRECIP_LABEL, fontsize=BASE)
    cb.ax.tick_params(labelsize=BASE - 5)
    cb.outline.set_linewidth(1.4)

    save(fig, "figure_05_observed_precip")
    plt.close(fig)


if __name__ == "__main__":
    main()
