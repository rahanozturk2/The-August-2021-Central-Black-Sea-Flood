"""
Box-confined Δw analysis at 3000 m (Mountain-ON − Mountain-OFF, D02).

Outputs two PNGs:
    igrs_/delta_w_box_timeseries.png  -- box-mean(+), box-mean(all),
                                          |Δw|p95 and max Δw vs time
    igrs_/delta_w_box_hist.png        -- distribution at 11 Aug 10 UTC

Box: lat [41.5, 42.0], lon [33.0, 35.5]

Run from the project root:
    python scripts/plot_delta_w_box_analysis.py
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
TARGET_Z = 3000.0
SNAPSHOT_TIME = "2021-08-11_10:00:00"

OUT_TS = ROOT / "igrs_" / "delta_w_box_timeseries.png"
OUT_HIST = ROOT / "igrs_" / "delta_w_box_hist.png"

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


def compute_box_series(dir_on, dir_off, target_z, lat_min, lat_max,
                        lon_min, lon_max, snapshot_time):
    files_on = sorted(glob(str(dir_on / "wrfout_d02_*")))
    files_off = sorted(glob(str(dir_off / "wrfout_d02_*")))
    common = sorted(set(Path(f).name for f in files_on) &
                    set(Path(f).name for f in files_off))
    print(f"matching files: {len(common)}")

    times_all, stats = [], []
    snapshot_dw = None
    snapshot_meta = None

    for name in common:
        path_on = dir_on / name
        path_off = dir_off / name
        ds_on = Dataset(path_on)
        ds_off = Dataset(path_off)
        try:
            t_strs = decode_times(ds_on)
            xlat = ds_on.variables["XLAT"][0]
            xlon = ds_on.variables["XLONG"][0]
            mask = (
                (xlat >= lat_min) & (xlat <= lat_max)
                & (xlon >= lon_min) & (xlon <= lon_max)
            )
            for t, tstr in enumerate(t_strs):
                W_on = ds_on.variables["W"][t]
                PH_on = ds_on.variables["PH"][t]
                PHB_on = ds_on.variables["PHB"][t]
                W_off = ds_off.variables["W"][t]
                PH_off = ds_off.variables["PH"][t]
                PHB_off = ds_off.variables["PHB"][t]

                w_on_3 = interp_w_to_level(W_on, PH_on, PHB_on, target_z)
                w_off_3 = interp_w_to_level(W_off, PH_off, PHB_off, target_z)
                dw = w_on_3 - w_off_3
                dw_box = dw[mask]

                if dw_box.size == 0 or np.all(np.isnan(dw_box)):
                    continue

                pos = dw_box[dw_box > 0]
                stats.append((
                    float(np.nanmean(dw_box)),
                    float(np.nanmean(pos)) if pos.size else 0.0,
                    float(np.nanpercentile(np.abs(dw_box), 95)),
                    float(np.nanmax(dw_box)),
                    float(np.nanmin(dw_box)),
                ))
                times_all.append(datetime.strptime(tstr, "%Y-%m-%d_%H:%M:%S"))

                if tstr == snapshot_time:
                    snapshot_dw = dw_box.copy()
                    snapshot_meta = dict(
                        n_pix=int(mask.sum()),
                        mean_all=float(np.nanmean(dw_box)),
                        mean_pos=float(np.nanmean(pos)) if pos.size else 0.0,
                        p95=float(np.nanpercentile(np.abs(dw_box), 95)),
                        max=float(np.nanmax(dw_box)),
                        min=float(np.nanmin(dw_box)),
                    )
        finally:
            ds_on.close(); ds_off.close()

        print(f"  done: {name}  ({len(times_all)} steps so far)")

    return np.array(times_all), np.array(stats), snapshot_dw, snapshot_meta


def plot_timeseries(times, stats, out_path):
    mean_all = stats[:, 0]
    mean_pos = stats[:, 1]
    p95 = stats[:, 2]
    mx = stats[:, 3]

    fig, ax = plt.subplots(figsize=(13, 5.5))
    ax.axhline(0, color="black", linewidth=0.8, alpha=0.5)
    ax.plot(times, mean_all, color="gray", linewidth=1.5,
            label=r"mean$_{\rm box}$  $\Delta w$  (all pixels)")
    ax.plot(times, mean_pos, color="crimson", linewidth=2.0,
            label=r"mean$_{\rm box}$  $\Delta w$  ($\Delta w > 0$ only)")
    ax.plot(times, p95, color="darkorange", linewidth=1.5, linestyle="--",
            label=r"$|\Delta w|_{p95}$")

    ax2 = ax.twinx()
    ax2.plot(times, mx, color="purple", linewidth=1.0, alpha=0.7,
             label=r"max  $\Delta w$  (convective core)")
    ax2.set_ylabel("max  Δw  (m/s)", color="purple")
    ax2.tick_params(axis="y", labelcolor="purple")

    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel("Δw  (m/s)")
    ax.set_title(
        "Box-mean orographic Δw  (D02, 3000 m)\n"
        "Box: 41.5°-42.0°N, 33.0°-35.5°E   |   ON − OFF",
        fontsize=12,
    )
    ax.grid(True, alpha=0.3)

    lines, labels = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines + lines2, labels + labels2, loc="upper left",
              framealpha=0.9, fontsize=9)

    ax.xaxis.set_major_locator(mdates.HourLocator(interval=12))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H UTC"))
    fig.autofmt_xdate(rotation=0, ha="center")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    print(f"saved -> {out_path}")


def plot_histogram(dw_box, meta, out_path):
    fig, ax = plt.subplots(figsize=(10, 5.5))
    bins = np.linspace(-15, 15, 121)
    ax.hist(dw_box, bins=bins, color="steelblue", edgecolor="black",
            alpha=0.85)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.axvline(meta["mean_all"], color="gray", linestyle=":", linewidth=2,
               label=f"mean(all)  = {meta['mean_all']:+.2f}")
    ax.axvline(meta["mean_pos"], color="crimson", linestyle=":", linewidth=2,
               label=f"mean(Δw>0) = {meta['mean_pos']:+.2f}")
    ax.axvline(meta["p95"], color="darkorange", linestyle="--", linewidth=2,
               label=f"|Δw| p95   = {meta['p95']:.2f}")
    ax.axvline(meta["max"], color="purple", linestyle="-", linewidth=2,
               label=f"max        = {meta['max']:+.2f}")

    ax.set_xlabel("Δw  at 3000 m  (m/s)")
    ax.set_ylabel("Pixel count")
    ax.set_title(
        f"Distribution of Δw inside coastal box  |  {SNAPSHOT_TIME.replace('_', '  ')}\n"
        f"n_pixels = {meta['n_pix']}",
        fontsize=12,
    )
    ax.set_yscale("log")
    ax.grid(True, alpha=0.3, axis="y")
    ax.legend(loc="upper right", framealpha=0.9)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    print(f"saved -> {out_path}")


def main():
    print(f"Box: lat [{LAT_MIN}, {LAT_MAX}]  lon [{LON_MIN}, {LON_MAX}]")
    print(f"Level: {TARGET_Z:.0f} m\n")
    times, stats, snap_dw, snap_meta = compute_box_series(
        DIR_ON, DIR_OFF, TARGET_Z,
        LAT_MIN, LAT_MAX, LON_MIN, LON_MAX, SNAPSHOT_TIME,
    )
    print(f"\nfinal: {len(times)} time steps")
    print("\n--- snapshot @ {} ---".format(SNAPSHOT_TIME))
    if snap_meta is None:
        print("snapshot time not present in files; skipping histogram")
    else:
        for k, v in snap_meta.items():
            print(f"  {k:10s} = {v}")
        plot_histogram(snap_dw, snap_meta, OUT_HIST)

    plot_timeseries(times, stats, OUT_TS)


if __name__ == "__main__":
    main()
