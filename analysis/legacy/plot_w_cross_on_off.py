"""
Vertical cross-sections of w for Mountain-ON vs Mountain-OFF at peak
intensity (11 Aug 10 UTC).  Two panels side-by-side, slide-wide layout,
single shared colorbar so the two regimes are directly comparable.

Cross-section convention:
    Constant longitude (default 34.32°E, matching the manuscript Fig. 9)
    Latitude axis runs from sea (north, high lat) to inland (south, low
    lat) - flow direction is from right to left in standard "lat
    increasing" orientation, so we reverse the x-axis for a sea→mountain
    reading from left to right.

Run from the project root:
    python scripts/plot_w_cross_on_off.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parent.parent
DIR_ON = ROOT / "era5_micro28new_sstoff"
DIR_OFF = ROOT / "era5_micro28_sstoff_mountainoff"
FILE_NAME = "wrfout_d02_2021-08-11_00_00_00"

TARGET_TIME = "2021-08-11_10:00:00"
TARGET_LON = 34.32                       # meridian used in manuscript Fig. 9
LAT_MIN, LAT_MAX = 41.0, 42.5            # cross-section latitude span
HEIGHTS = np.arange(0.0, 12001.0, 250.0)  # interpolation grid (m ASL)

OUT_PNG = ROOT / "igrs_" / "w_cross_on_off_11Aug_10UTC.png"

G = 9.81


def decode_times(ds):
    raw = ds.variables["Times"][:]
    return ["".join([c.decode() if isinstance(c, bytes) else c for c in row])
            for row in raw]


def cross_section(path, target_time, target_lon, lat_min, lat_max, heights):
    ds = Dataset(path)
    try:
        times = decode_times(ds)
        t = times.index(target_time)

        W = ds.variables["W"][t]       # (z_stag, y, x)
        PH = ds.variables["PH"][t]
        PHB = ds.variables["PHB"][t]
        T = ds.variables["T"][t]       # perturbation potential temperature
        xlat = ds.variables["XLAT"][0]
        xlon = ds.variables["XLONG"][0]
        hgt = ds.variables["HGT"][0]
    finally:
        ds.close()

    w_mass = 0.5 * (W[:-1] + W[1:])
    z_stag = (PH + PHB) / G
    z_mass = 0.5 * (z_stag[:-1] + z_stag[1:])
    theta = T + 300.0                  # full potential temperature (K)

    ny, nx = xlat.shape
    # For each row j in the lat band, pick the i closest to target_lon
    rows = []
    for j in range(ny):
        # latitudes vary slightly across i; use centre column for filter
        if lat_min <= xlat[j, nx // 2] <= lat_max:
            i = int(np.argmin(np.abs(xlon[j, :] - target_lon)))
            rows.append((j, i))

    lats = np.array([xlat[j, i] for (j, i) in rows])
    ter = np.array([hgt[j, i] for (j, i) in rows])

    nh = len(heights)
    nc = len(rows)
    w_cross = np.full((nh, nc), np.nan, dtype=np.float32)
    theta_cross = np.full((nh, nc), np.nan, dtype=np.float32)

    for k, (j, i) in enumerate(rows):
        w_cross[:, k] = np.interp(heights, z_mass[:, j, i], w_mass[:, j, i],
                                  left=np.nan, right=np.nan)
        theta_cross[:, k] = np.interp(heights, z_mass[:, j, i], theta[:, j, i],
                                      left=np.nan, right=np.nan)

    # Sort north→south so the plotted x-axis (after reversal) reads as
    # sea→mountain left to right.
    order = np.argsort(-lats)         # decreasing lat
    return (lats[order], ter[order],
            w_cross[:, order], theta_cross[:, order])


def main():
    print(f"Cross-section at lon = {TARGET_LON}°E,  time = {TARGET_TIME}")

    lats_on, ter_on, w_on, th_on = cross_section(
        DIR_ON / FILE_NAME, TARGET_TIME, TARGET_LON, LAT_MIN, LAT_MAX, HEIGHTS,
    )
    lats_off, ter_off, w_off, th_off = cross_section(
        DIR_OFF / FILE_NAME, TARGET_TIME, TARGET_LON, LAT_MIN, LAT_MAX, HEIGHTS,
    )

    print(f"  ON   w cross  min/max  = {np.nanmin(w_on):+.2f} / {np.nanmax(w_on):+.2f}   m/s")
    print(f"  OFF  w cross  min/max  = {np.nanmin(w_off):+.2f} / {np.nanmax(w_off):+.2f}   m/s")
    print(f"  ON   max terrain = {ter_on.max():.0f} m   OFF   max terrain = {ter_off.max():.0f} m")

    vlim = max(8.0, np.nanpercentile(np.abs(w_on), 99))
    norm = mcolors.TwoSlopeNorm(vmin=-vlim, vcenter=0, vmax=vlim)

    fig, axes = plt.subplots(
        1, 2, figsize=(16, 6.5), sharey=True,
        gridspec_kw={"wspace": 0.05},
    )

    panels = [
        (axes[0], lats_on, ter_on, w_on, th_on, "Mountain-ON  (control)"),
        (axes[1], lats_off, ter_off, w_off, th_off, "Mountain-OFF"),
    ]

    for ax, lats, ter, w, th, ttl in panels:
        pm = ax.pcolormesh(lats, HEIGHTS / 1000.0, w,
                           cmap="RdBu_r", norm=norm, shading="auto")

        # Isentropes
        cs = ax.contour(lats, HEIGHTS / 1000.0, th,
                        levels=np.arange(280, 360, 4),
                        colors="black", linewidths=0.6, alpha=0.85)
        ax.clabel(cs, fontsize=7, inline=True, fmt="%d")

        # Terrain shading
        ax.fill_between(lats, 0, ter / 1000.0,
                        color="saddlebrown", alpha=0.85, zorder=4)

        # Flow direction marker (north→south)
        ax.annotate(
            "", xy=(0.05, 0.94), xytext=(0.30, 0.94),
            xycoords="axes fraction",
            arrowprops=dict(arrowstyle="->", color="black", lw=2),
        )
        ax.text(0.32, 0.94, "flow  (N→S)", transform=ax.transAxes,
                fontsize=10, va="center")

        ax.set_title(ttl, fontsize=13, fontweight="bold")
        ax.set_xlabel("Latitude (°N)  —  sea (left) → mountain (right)")
        ax.set_xlim(lats.max(), lats.min())      # reverse: north on left
        ax.set_ylim(0, 12)
        ax.grid(True, alpha=0.3)

    axes[0].set_ylabel("Height (km)")

    cbar = fig.colorbar(pm, ax=axes, orientation="vertical",
                        shrink=0.85, pad=0.02, extend="both")
    cbar.set_label("Vertical velocity  w  (m s$^{-1}$)", fontsize=12)

    fig.suptitle(
        f"Cross-barrier vertical velocity  |  lon = {TARGET_LON}°E  "
        f"|  {TARGET_TIME.replace('_', '  ')} UTC",
        fontsize=14, fontweight="bold", y=1.02,
    )

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    print(f"saved -> {OUT_PNG}")


if __name__ == "__main__":
    main()
