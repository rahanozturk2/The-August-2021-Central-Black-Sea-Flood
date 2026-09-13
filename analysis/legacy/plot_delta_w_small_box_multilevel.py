"""
Box Δw analysis at TWO levels (1500 m and 3000 m, ASL) using BOTH
mean-based and median-based estimators of the orographic uplift band.

Generates four separate PNGs:
    igrs_/delta_w_small_box_1500m_mean.png
    igrs_/delta_w_small_box_1500m_median.png
    igrs_/delta_w_small_box_3000m_mean.png
    igrs_/delta_w_small_box_3000m_median.png

Each plot shows:
    GREEN   estimator (mean or median) of Δw > 0  — orographic uplift band
    GRAY    estimator (mean or median) of all Δw  — net dipole signal
    RED     max(Δw) inside the box                — convective cores

Run from the project root:
    python scripts/plot_delta_w_small_box_multilevel.py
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

LAT_MIN, LAT_MAX = 41.5, 42.0
LON_MIN, LON_MAX = 33.0, 35.5

HALF_BOX = 10                 # ±10 grid cells in D02  ≈  21 km square
LEVELS = [1500.0, 3000.0]     # m, ASL
SNAPSHOT_TIME = "2021-08-11_10:00:00"

OUT_DIR = ROOT / "igrs_"

G = 9.81


def decode_times(ds):
    raw = ds.variables["Times"][:]
    return ["".join([c.decode() if isinstance(c, bytes) else c for c in row])
            for row in raw]


def interp_w_to_levels(W, PH, PHB, levels):
    """Returns dict {level_m: w_at_level (ny, nx)} for the given list of levels."""
    z_stag = (PH + PHB) / G
    w_mass = 0.5 * (W[:-1] + W[1:])
    z_mass = 0.5 * (z_stag[:-1] + z_stag[1:])
    nz, ny, nx = w_mass.shape
    out = {lv: np.full((ny, nx), np.nan, dtype=np.float32) for lv in levels}
    for k in range(nz - 1):
        z0 = z_mass[k]; z1 = z_mass[k + 1]
        for lv in levels:
            inside = (z0 <= lv) & (lv < z1)
            if not inside.any():
                continue
            frac = (lv - z0[inside]) / (z1[inside] - z0[inside])
            out[lv][inside] = w_mass[k][inside] + frac * (w_mass[k + 1][inside]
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


def slices(j, i, ny, nx, half):
    return slice(max(0, j - half), min(ny, j + half + 1)), \
           slice(max(0, i - half), min(nx, i + half + 1))


def collect_series(j, i):
    """Returns times, stats dict keyed by level.
    stats[level]  shape (n_times, 5) -> mean_all, mean_pos, med_all, med_pos, mx"""
    files_on = sorted(glob(str(DIR_ON / "wrfout_d02_*")))
    files_off = sorted(glob(str(DIR_OFF / "wrfout_d02_*")))
    common = sorted(set(Path(f).name for f in files_on) &
                    set(Path(f).name for f in files_off))
    print(f"matching files: {len(common)}")

    times_all = []
    rows = {lv: [] for lv in LEVELS}
    snap = {lv: None for lv in LEVELS}

    for name in common:
        ds_on = Dataset(DIR_ON / name)
        ds_off = Dataset(DIR_OFF / name)
        try:
            t_strs = decode_times(ds_on)
            ny, nx = ds_on.variables["XLAT"][0].shape
            js, isls = slices(j, i, ny, nx, HALF_BOX)
            for t, tstr in enumerate(t_strs):
                W_on = ds_on.variables["W"][t]
                PH_on = ds_on.variables["PH"][t]
                PHB_on = ds_on.variables["PHB"][t]
                W_off = ds_off.variables["W"][t]
                PH_off = ds_off.variables["PH"][t]
                PHB_off = ds_off.variables["PHB"][t]

                w_on = interp_w_to_levels(W_on, PH_on, PHB_on, LEVELS)
                w_off = interp_w_to_levels(W_off, PH_off, PHB_off, LEVELS)

                for lv in LEVELS:
                    dw = (w_on[lv][js, isls] - w_off[lv][js, isls]).ravel()
                    dw = dw[~np.isnan(dw)]
                    if dw.size == 0:
                        rows[lv].append((np.nan,) * 5)
                        continue
                    pos = dw[dw > 0]
                    row = (
                        float(np.mean(dw)),
                        float(np.mean(pos)) if pos.size else 0.0,
                        float(np.median(dw)),
                        float(np.median(pos)) if pos.size else 0.0,
                        float(np.max(dw)),
                    )
                    rows[lv].append(row)
                    if tstr == SNAPSHOT_TIME:
                        snap[lv] = row

                times_all.append(datetime.strptime(tstr, "%Y-%m-%d_%H:%M:%S"))
        finally:
            ds_on.close(); ds_off.close()
        print(f"  done {name}   ({len(times_all)} steps)")

    return np.array(times_all), {lv: np.array(v) for lv, v in rows.items()}, snap


def plot_one(times, stats, level, mode, centre, accum, out_path):
    """mode in {'mean', 'median'}.  Plot 3 curves at the given level."""
    if mode == "mean":
        i_all, i_pos = 0, 1
        kind_label = "mean"
    else:
        i_all, i_pos = 2, 3
        kind_label = "median"

    all_series = stats[:, i_all]
    pos_series = stats[:, i_pos]
    max_series = stats[:, 4]

    fig, ax = plt.subplots(figsize=(13, 5.5))
    ax.axhline(0, color="black", linewidth=0.8, alpha=0.5)
    ax.fill_between(times, 0, pos_series, color="seagreen", alpha=0.25)
    ax.plot(times, pos_series, color="seagreen", linewidth=2.2,
            label=fr"{kind_label}$_{{\rm box}}$  $\Delta w$  ($\Delta w > 0$)  — orographic")
    ax.plot(times, all_series, color="gray", linewidth=1.0, alpha=0.75,
            label=fr"{kind_label}$_{{\rm box}}$  $\Delta w$  (all)  — net dipole")
    ax.plot(times, max_series, color="crimson", linewidth=1.6,
            label=r"max  $\Delta w$  — convective cores")

    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel(f"Δw at {level:.0f} m  (m s$^{{-1}}$)")
    ax.set_title(
        f"Δw signal  @  {level:.0f} m ASL   |   estimator: {kind_label}\n"
        f"21 km box around D02 max-precip cell  "
        f"({centre[0]:.2f}°N, {centre[1]:.2f}°E)   |   accum precip = {accum:.0f} mm",
        fontsize=12,
    )
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", framealpha=0.9, fontsize=10)

    ax.xaxis.set_major_locator(mdates.HourLocator(interval=12))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H UTC"))
    fig.autofmt_xdate(rotation=0, ha="center")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"saved -> {out_path}")


def main():
    print("--- D02 max-precip cell inside coastal box ---")
    lat0, lon0, j, i, acc = find_max_precip_cell_d02(DIR_ON)
    print(f"  centre   lat = {lat0:.3f}   lon = {lon0:.3f}   (j={j}, i={i})")
    print(f"  accum precip @ centre = {acc:.1f}  mm")
    print(f"  small box  ±{HALF_BOX} cells  ≈  {2 * HALF_BOX + 1} km square\n")

    times, stats, snap = collect_series(j, i)

    print(f"\n=== Snapshot @ {SNAPSHOT_TIME} ===")
    for lv in LEVELS:
        if snap[lv] is None:
            print(f"  {lv:.0f} m : (snapshot not found)")
            continue
        m_all, m_pos, md_all, md_pos, mx = snap[lv]
        print(f"  {lv:.0f} m :  mean_all={m_all:+.3f}  mean_pos={m_pos:+.3f}  "
              f"med_all={md_all:+.3f}  med_pos={md_pos:+.3f}  max={mx:+.3f}")

    for lv in LEVELS:
        plot_one(times, stats[lv], lv, "mean", (lat0, lon0), acc,
                 OUT_DIR / f"delta_w_small_box_{int(lv)}m_mean.png")
        plot_one(times, stats[lv], lv, "median", (lat0, lon0), acc,
                 OUT_DIR / f"delta_w_small_box_{int(lv)}m_median.png")


if __name__ == "__main__":
    main()
