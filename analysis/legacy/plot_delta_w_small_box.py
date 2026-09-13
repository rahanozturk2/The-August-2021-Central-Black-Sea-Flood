"""
Δw time series in a SMALL (~21 km × 21 km) box centred on the
D02 max-precipitation grid cell.

Why a small box?
    The original 55 km × 205 km coastal box dilutes the spatial signal:
    the box-mean drops because most of the box is open sea/inland.  And
    box-max wanders between different convective cells from hour to hour,
    so it looks like convection is "always on".

    A small box (~21 km square) is the typical footprint of one
    convective cell.  Inside it:
        mean(Δw > 0)  is the steady orographic uplift signal
        mean(Δw all)  the net dipole (should be ~0)
        max(Δw)       captures convective bursts cleanly,
                      because the box is too small for spatial drift

Run from the project root:
    python scripts/plot_delta_w_small_box.py
"""

from datetime import datetime
from glob import glob
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parent.parent
DIR_ON = ROOT / "era5_micro28new_sstoff"
DIR_OFF = ROOT / "era5_micro28_sstoff_mountainoff"

# Outer coastal box - used only to locate the max-precip point safely
LAT_MIN, LAT_MAX = 41.5, 42.0
LON_MIN, LON_MAX = 33.0, 35.5

# Half-width of the small box in D02 grid cells (1 km each)
HALF_BOX = 10                  # ±10 grid cells  ≈  ±10 km  →  21×21 box
TARGET_Z = 3000.0
SNAPSHOT_TIME = "2021-08-11_10:00:00"

OUT_PNG = ROOT / "igrs_" / "delta_w_small_box_timeseries.png"

G = 9.81


def decode_times(ds):
    raw = ds.variables["Times"][:]
    return ["".join([c.decode() if isinstance(c, bytes) else c for c in row])
            for row in raw]


def interp_w_to_level(W, PH, PHB, target_z):
    z_stag = (PH + PHB) / G
    w_mass = 0.5 * (W[:-1] + W[1:])
    z_mass = 0.5 * (z_stag[:-1] + z_stag[1:])
    nz, ny, nx = w_mass.shape
    out = np.full((ny, nx), np.nan, dtype=np.float32)
    for k in range(nz - 1):
        z0 = z_mass[k]; z1 = z_mass[k + 1]
        inside = (z0 <= target_z) & (target_z < z1)
        if not inside.any():
            continue
        frac = (target_z - z0[inside]) / (z1[inside] - z0[inside])
        out[inside] = w_mass[k][inside] + frac * (w_mass[k + 1][inside]
                                                   - w_mass[k][inside])
    return out


def find_max_precip_cell_d02(run_dir):
    files = sorted(glob(str(run_dir / "wrfout_d02_*")))
    ds = Dataset(files[-1])
    try:
        rainc = ds.variables["RAINC"][-1]
        rainnc = ds.variables["RAINNC"][-1]
        xlat = ds.variables["XLAT"][0]
        xlon = ds.variables["XLONG"][0]
    finally:
        ds.close()
    total = rainc + rainnc
    mask = (xlat >= LAT_MIN) & (xlat <= LAT_MAX) & (xlon >= LON_MIN) & (xlon <= LON_MAX)
    masked = np.where(mask, total, -np.inf)
    j, i = np.unravel_index(np.argmax(masked), masked.shape)
    return float(xlat[j, i]), float(xlon[j, i]), int(j), int(i), float(total[j, i])


def small_box_slices(j, i, ny, nx, half):
    return slice(max(0, j - half), min(ny, j + half + 1)), \
           slice(max(0, i - half), min(nx, i + half + 1))


def collect_series(j, i):
    files_on = sorted(glob(str(DIR_ON / "wrfout_d02_*")))
    files_off = sorted(glob(str(DIR_OFF / "wrfout_d02_*")))
    common = sorted(set(Path(f).name for f in files_on) &
                    set(Path(f).name for f in files_off))
    print(f"matching files: {len(common)}")

    times_all, rows = [], []
    snap = None

    for name in common:
        ds_on = Dataset(DIR_ON / name)
        ds_off = Dataset(DIR_OFF / name)
        try:
            t_strs = decode_times(ds_on)
            ny, nx = ds_on.variables["XLAT"][0].shape
            js, isls = small_box_slices(j, i, ny, nx, HALF_BOX)
            for t, tstr in enumerate(t_strs):
                W_on = ds_on.variables["W"][t]
                PH_on = ds_on.variables["PH"][t]
                PHB_on = ds_on.variables["PHB"][t]
                W_off = ds_off.variables["W"][t]
                PH_off = ds_off.variables["PH"][t]
                PHB_off = ds_off.variables["PHB"][t]

                w_on_3 = interp_w_to_level(W_on, PH_on, PHB_on, TARGET_Z)
                w_off_3 = interp_w_to_level(W_off, PH_off, PHB_off, TARGET_Z)
                dw = w_on_3[js, isls] - w_off_3[js, isls]
                dw_flat = dw.ravel()
                dw_flat = dw_flat[~np.isnan(dw_flat)]
                if dw_flat.size == 0:
                    continue
                pos = dw_flat[dw_flat > 0]
                rows.append((
                    float(np.mean(dw_flat)),
                    float(np.mean(pos)) if pos.size else 0.0,
                    float(np.max(dw_flat)),
                    float(np.min(dw_flat)),
                ))
                times_all.append(datetime.strptime(tstr, "%Y-%m-%d_%H:%M:%S"))
                if tstr == SNAPSHOT_TIME:
                    snap = dict(
                        mean_all=rows[-1][0],
                        mean_pos=rows[-1][1],
                        max=rows[-1][2],
                        min=rows[-1][3],
                        n_pix=int(dw_flat.size),
                    )
        finally:
            ds_on.close(); ds_off.close()
        print(f"  done {name}   ({len(times_all)} steps)")

    return np.array(times_all), np.array(rows), snap


def main():
    print(f"--- D02 max-precip cell inside coastal box ---")
    lat0, lon0, j, i, acc = find_max_precip_cell_d02(DIR_ON)
    print(f"  centre   lat = {lat0:.3f}   lon = {lon0:.3f}   (j={j}, i={i})")
    print(f"  accum precip @ centre = {acc:.1f}  mm")
    print(f"  small box  ±{HALF_BOX} cells  ≈  {2 * HALF_BOX + 1} km square\n")

    times, stats, snap = collect_series(j, i)
    if snap is not None:
        print(f"\n=== snapshot @ {SNAPSHOT_TIME} ===")
        for k, v in snap.items():
            print(f"  {k:10s} = {v}")

    mean_all = stats[:, 0]
    mean_pos = stats[:, 1]
    mx = stats[:, 2]

    fig, ax = plt.subplots(figsize=(13, 5.5))
    ax.axhline(0, color="black", linewidth=0.8, alpha=0.5)

    ax.fill_between(times, 0, mean_pos, color="seagreen", alpha=0.25,
                    label="_nolegend_")
    ax.plot(times, mean_pos, color="seagreen", linewidth=2.2,
            label=r"mean$_{\rm box}$  $\Delta w$  ( > 0 only ) — orographic lift")
    ax.plot(times, mean_all, color="gray", linewidth=1.0, alpha=0.7,
            label=r"mean$_{\rm box}$  $\Delta w$  ( all pixels ) — net dipole")
    ax.plot(times, mx, color="crimson", linewidth=1.6,
            label=r"max  $\Delta w$  — convective cores")

    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel("Δw  at 3000 m  (m s$^{-1}$)")
    ax.set_title(
        f"Orographic vs convective Δw signal  |  "
        f"{2 * HALF_BOX + 1} km box around D02 max-precip cell\n"
        f"centre ({lat0:.2f}°N, {lon0:.2f}°E)  |  accum precip = {acc:.0f} mm",
        fontsize=12,
    )
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", framealpha=0.9, fontsize=10)

    ax.xaxis.set_major_locator(mdates.HourLocator(interval=12))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H UTC"))
    fig.autofmt_xdate(rotation=0, ha="center")

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    print(f"\nsaved -> {OUT_PNG}")


if __name__ == "__main__":
    main()
