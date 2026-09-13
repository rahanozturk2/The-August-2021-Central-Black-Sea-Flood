"""
Delta-w map at 3000 m (Mountain-ON minus Mountain-OFF) for D02.

Re-creates the figure used in the manuscript / IGRS slide 9.  All
interpolation is done manually with numpy so no wrf-python install is
required — only netCDF4, numpy, matplotlib, cartopy.

Run from the project root:
    python scripts/plot_delta_w_map.py
"""

from datetime import datetime
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parent.parent
DIR_ON = ROOT / "era5_micro28new_sstoff"
DIR_OFF = ROOT / "era5_micro28_sstoff_mountainoff"
FILE_NAME = "wrfout_d02_2021-08-11_00_00_00"

TARGET_TIME = "2021-08-11_10:00:00"   # peak intensity
TARGET_Z = 3000.0                     # m  (geopotential height ASL)

# Box used for the local-max statistic (coastal high-impact zone)
LAT_MIN, LAT_MAX = 41.5, 42.0
LON_MIN, LON_MAX = 33.0, 35.5

OUT_PNG = ROOT / "igrs_" / "delta_w_3km_11Aug_10UTC.png"

G = 9.81


def decode_times(ds):
    raw = ds.variables["Times"][:]
    return ["".join([c.decode() if isinstance(c, bytes) else c for c in row])
            for row in raw]


def interp_w_to_level(W, PH, PHB, target_z):
    """
    Manual linear interpolation of W (mass-grid) to a constant geopotential
    height level (m, ASL).

    Inputs at a single time:
        W   shape (z_stag, y, x)        -- staggered vertical velocity
        PH  shape (z_stag, y, x)
        PHB shape (z_stag, y, x)
    Returns:
        w_at_z  shape (y, x)
    """
    z_stag = (PH + PHB) / G                              # (z_stag, y, x)
    # destagger to mass points
    w_mass = 0.5 * (W[:-1, :, :] + W[1:, :, :])          # (z, y, x)
    z_mass = 0.5 * (z_stag[:-1, :, :] + z_stag[1:, :, :])  # (z, y, x)

    nz, ny, nx = w_mass.shape
    out = np.full((ny, nx), np.nan, dtype=np.float32)

    # Vectorise the per-(y,x) interp: find the index k such that
    # z_mass[k] <= target_z < z_mass[k+1], then linear blend.
    # Implement via np.where on level pairs.
    for k in range(nz - 1):
        z0 = z_mass[k]
        z1 = z_mass[k + 1]
        inside = (z0 <= target_z) & (target_z < z1)
        if not inside.any():
            continue
        frac = (target_z - z0[inside]) / (z1[inside] - z0[inside])
        out_flat = out
        out_flat[inside] = w_mass[k][inside] + frac * (w_mass[k + 1][inside]
                                                       - w_mass[k][inside])
    return out


def load_w3km(path, target_time):
    ds = Dataset(path)
    try:
        times = decode_times(ds)
        if target_time not in times:
            raise RuntimeError(f"{target_time} not found in {path}\n"
                               f" available: {times}")
        t = times.index(target_time)

        W = ds.variables["W"][t]
        PH = ds.variables["PH"][t]
        PHB = ds.variables["PHB"][t]
        xlat = ds.variables["XLAT"][0]
        xlon = ds.variables["XLONG"][0]
    finally:
        ds.close()
    w3 = interp_w_to_level(W, PH, PHB, TARGET_Z)
    return xlat, xlon, w3


def main():
    print(f"Target: {TARGET_TIME}   level: {TARGET_Z:.0f} m")

    on_path = DIR_ON / FILE_NAME
    off_path = DIR_OFF / FILE_NAME

    lat, lon, w_on = load_w3km(on_path, TARGET_TIME)
    _, _, w_off = load_w3km(off_path, TARGET_TIME)

    dw = w_on - w_off

    # Statistics
    dom_max = float(np.nanmax(dw))
    dom_min = float(np.nanmin(dw))
    dom_p99 = float(np.nanpercentile(np.abs(dw), 99))
    dom_p95 = float(np.nanpercentile(np.abs(dw), 95))
    dom_std = float(np.nanstd(dw))

    mask = (lat >= LAT_MIN) & (lat <= LAT_MAX) & (lon >= LON_MIN) & (lon <= LON_MAX)
    box_max = float(np.nanmax(dw[mask]))
    box_min = float(np.nanmin(dw[mask]))
    box_p99 = float(np.nanpercentile(np.abs(dw[mask]), 99))
    box_p95 = float(np.nanpercentile(np.abs(dw[mask]), 95))

    print("\n=== Δw (Mountain-ON  -  Mountain-OFF)  at 3000 m  ===")
    print("Whole D02 domain:")
    print(f"  min  = {dom_min:+.2f}   max  = {dom_max:+.2f}   m/s")
    print(f"  |Δw| p95 = {dom_p95:.2f}   p99 = {dom_p99:.2f}   std = {dom_std:.2f}   m/s")
    print(f"Coastal box  ({LAT_MIN}-{LAT_MAX}N, {LON_MIN}-{LON_MAX}E):")
    print(f"  min  = {box_min:+.2f}   max  = {box_max:+.2f}   m/s")
    print(f"  |Δw| p95 = {box_p95:.2f}   p99 = {box_p99:.2f}   m/s")
    dw_box = dw[mask]
    pos_mask = dw_box > 0
    print(f"  mean(all  Δw)        = {float(np.nanmean(dw_box)):+.3f}   m/s")
    print(f"  mean(Δw > 0)         = {float(np.nanmean(dw_box[pos_mask])):+.3f}   m/s  "
          f"(n = {int(pos_mask.sum())} / {dw_box.size})")

    # Find pixel locations of domain extremes
    i_max = np.unravel_index(np.nanargmax(dw), dw.shape)
    i_min = np.unravel_index(np.nanargmin(dw), dw.shape)
    print(f"  domain max location: lat {lat[i_max]:.3f}  lon {lon[i_max]:.3f}")
    print(f"  domain min location: lat {lat[i_min]:.3f}  lon {lon[i_min]:.3f}")

    # --- PLOT ---
    proj = ccrs.PlateCarree()
    fig = plt.figure(figsize=(11, 9))
    ax = plt.axes(projection=proj)

    vlim = max(3.0, dom_p95)   # symmetric range driven by p95
    norm = mcolors.TwoSlopeNorm(vmin=-vlim, vcenter=0.0, vmax=vlim)
    cf = ax.pcolormesh(lon, lat, dw, cmap="RdBu_r", norm=norm,
                       transform=ccrs.PlateCarree(), shading="auto")

    ax.add_feature(cfeature.COASTLINE, linewidth=1.0)
    ax.add_feature(cfeature.BORDERS, linewidth=0.8)

    # Box overlay
    box = plt.Rectangle((LON_MIN, LAT_MIN), LON_MAX - LON_MIN, LAT_MAX - LAT_MIN,
                        fill=False, edgecolor="black", linewidth=1.5,
                        transform=ccrs.PlateCarree(), zorder=5)
    ax.add_patch(box)

    # Mark domain extremes
    ax.plot(lon[i_max], lat[i_max], marker="*", color="black",
            markersize=14, markeredgecolor="yellow", markeredgewidth=1.0,
            transform=ccrs.PlateCarree(), zorder=6)
    ax.plot(lon[i_min], lat[i_min], marker="*", color="white",
            markersize=14, markeredgecolor="black", markeredgewidth=1.0,
            transform=ccrs.PlateCarree(), zorder=6)

    gl = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True,
                      linewidth=0.5, color="gray", alpha=0.4, linestyle="--")
    gl.top_labels = False
    gl.right_labels = False

    cbar = plt.colorbar(cf, ax=ax, shrink=0.7, pad=0.04, extend="both")
    cbar.set_label("Δw  (m s$^{-1}$)", fontsize=12)

    ax.set_title(
        f"Δw at {TARGET_Z:.0f} m  (Mountain-ON − Mountain-OFF)\n"
        f"{TARGET_TIME.replace('_', '  ')} UTC\n"
        f"domain max = {dom_max:+.2f}   min = {dom_min:+.2f}   "
        f"|Δw|$_{{p95}}$ = {dom_p95:.2f}  m/s",
        fontsize=12,
    )

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    print(f"\nsaved -> {OUT_PNG}")


if __name__ == "__main__":
    main()
