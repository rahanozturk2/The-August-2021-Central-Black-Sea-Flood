"""
Cell-to-cell convective comparison: best Mountain-ON vs best Mountain-OFF.

Picks the grid cell of maximum accumulated precipitation inside the
coastal box separately in each run, then extracts the column-max w
time series at each cell in its own run.  The two series sit on the
same chart so the resulting peak-w ratio and accumulated-precip ratio
read directly off the figure - this is the cleanest single chart for
slide 9 ("Synoptic system alone").

A small inset map shows the two cell locations relative to the box.

Run from the project root:
    python scripts/plot_best_convective_cell_compare.py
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
LON_MIN, LON_MAX = 33.0, 36.0

# Event-peak window for the headline ratio
PEAK_START = datetime(2021, 8, 11, 6, 0, 0)
PEAK_END = datetime(2021, 8, 11, 15, 0, 0)

OUT_PNG = ROOT / "igrs_" / "best_cell_compare_d02.png"


def decode_times(ds):
    raw = ds.variables["Times"][:]
    return [datetime.strptime(
        "".join([c.decode() if isinstance(c, bytes) else c for c in row]),
        "%Y-%m-%d_%H:%M:%S") for row in raw]


def find_max_precip_cell(run_dir, domain, lat_min, lat_max, lon_min, lon_max):
    files = sorted(glob(str(run_dir / f"wrfout_{domain}_*")))
    ds = Dataset(files[-1])
    try:
        rainc = ds.variables["RAINC"][-1]
        rainnc = ds.variables["RAINNC"][-1]
        xlat = ds.variables["XLAT"][0]
        xlon = ds.variables["XLONG"][0]
    finally:
        ds.close()
    total = rainc + rainnc
    mask = (xlat >= lat_min) & (xlat <= lat_max) & (xlon >= lon_min) & (xlon <= lon_max)
    masked = np.where(mask, total, -np.inf)
    j, i = np.unravel_index(np.argmax(masked), masked.shape)
    return float(xlat[j, i]), float(xlon[j, i]), int(j), int(i), float(total[j, i])


def column_max_w_series(run_dir, domain, j, i):
    files = sorted(glob(str(run_dir / f"wrfout_{domain}_*")))
    times_all, w_all = [], []
    for f in files:
        ds = Dataset(f)
        try:
            times = decode_times(ds)
            W = ds.variables["W"][:, :, j, i]
        finally:
            ds.close()
        w_mass = 0.5 * (W[:, :-1] + W[:, 1:])
        for k, t in enumerate(times):
            w_all.append(float(np.nanmax(w_mass[k])))
            times_all.append(t)
    pairs = sorted(zip(times_all, w_all), key=lambda p: p[0])
    out_t, out_v, seen = [], [], set()
    for t, v in pairs:
        if t in seen:
            continue
        seen.add(t)
        out_t.append(t); out_v.append(v)
    return np.array(out_t), np.array(out_v)


def main():
    print(f"Coastal box: lat [{LAT_MIN}, {LAT_MAX}]  lon [{LON_MIN}, {LON_MAX}]\n")

    print("--- Mountain-ON  best precip cell ---")
    lat_on, lon_on, j_on, i_on, acc_on = find_max_precip_cell(
        DIR_ON, "d02", LAT_MIN, LAT_MAX, LON_MIN, LON_MAX)
    print(f"  ({lat_on:.3f}°N, {lon_on:.3f}°E)   "
          f"grid (j,i)=({j_on},{i_on})   accum = {acc_on:.1f}  mm")

    print("\n--- Mountain-OFF best precip cell ---")
    lat_off, lon_off, j_off, i_off, acc_off = find_max_precip_cell(
        DIR_OFF, "d02", LAT_MIN, LAT_MAX, LON_MIN, LON_MAX)
    print(f"  ({lat_off:.3f}°N, {lon_off:.3f}°E)   "
          f"grid (j,i)=({j_off},{i_off})   accum = {acc_off:.1f}  mm")

    print("\nReading column-max w at each cell in its own run ...")
    t_on, w_on = column_max_w_series(DIR_ON, "d02", j_on, i_on)
    t_off, w_off = column_max_w_series(DIR_OFF, "d02", j_off, i_off)

    pk_on, pk_off = w_on.max(), w_off.max()
    pk_on_t = t_on[w_on.argmax()]; pk_off_t = t_off[w_off.argmax()]

    # Peak-window stats (the relevant ratio for the slide)
    win_mask_on = (t_on >= PEAK_START) & (t_on <= PEAK_END)
    win_mask_off = (t_off >= PEAK_START) & (t_off <= PEAK_END)
    pk_on_win = w_on[win_mask_on].max() if win_mask_on.any() else np.nan
    pk_off_win = w_off[win_mask_off].max() if win_mask_off.any() else np.nan
    pk_on_win_t = t_on[win_mask_on][w_on[win_mask_on].argmax()] if win_mask_on.any() else None
    pk_off_win_t = t_off[win_mask_off][w_off[win_mask_off].argmax()] if win_mask_off.any() else None

    print(f"\n=== SUMMARY ===")
    print(f"  ON  best cell : whole event peak w = {pk_on:.2f} m/s   "
          f"at {pk_on_t:%d %b %H UTC}   |   accum = {acc_on:.0f} mm")
    print(f"  OFF best cell : whole event peak w = {pk_off:.2f} m/s   "
          f"at {pk_off_t:%d %b %H UTC}   |   accum = {acc_off:.0f} mm")
    if pk_off > 0:
        print(f"  whole-event w ratio (ON/OFF)   = {pk_on / pk_off:.2f}x")

    print(f"\n  --- inside event peak window {PEAK_START:%d %b %H UTC} - "
          f"{PEAK_END:%d %b %H UTC} ---")
    print(f"  ON  : peak w = {pk_on_win:.2f} m/s   at {pk_on_win_t:%d %b %H UTC}")
    print(f"  OFF : peak w = {pk_off_win:.2f} m/s   at {pk_off_win_t:%d %b %H UTC}")
    if pk_off_win > 0:
        print(f"  PEAK-WINDOW w ratio (ON/OFF)   = {pk_on_win / pk_off_win:.2f}x")
    if acc_off > 0:
        print(f"  accum precip ratio (ON/OFF)    = {acc_on / acc_off:.2f}x")
    dist_km = haversine(lat_on, lon_on, lat_off, lon_off)
    print(f"  distance between cells         = {dist_km:.1f} km")

    # === plot ===
    fig, ax = plt.subplots(figsize=(13, 5.5))

    # Disaster-window shading
    ax.axvspan(PEAK_START, PEAK_END, color="khaki", alpha=0.35,
               label=f"Event peak window  ({PEAK_START:%d %b %H}-{PEAK_END:%H} UTC)")

    ax.plot(t_on, w_on, color="crimson", linewidth=2.0, marker="o",
            markersize=4,
            label=f"Mountain-ON  best cell  ({lat_on:.2f}°N, {lon_on:.2f}°E)"
                  f"   accum {acc_on:.0f} mm")
    ax.plot(t_off, w_off, color="steelblue", linewidth=2.0, marker="s",
            markersize=4,
            label=f"Mountain-OFF best cell  ({lat_off:.2f}°N, {lon_off:.2f}°E)"
                  f"   accum {acc_off:.0f} mm")

    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel("Column-max  w  (m s$^{-1}$)")

    win_ratio_txt = f"{pk_on_win / pk_off_win:.1f}×" \
        if (pk_off_win and pk_off_win > 0) else "N/A"
    p_ratio = f"{acc_on / acc_off:.1f}×" if acc_off > 0 else "N/A"
    ax.set_title(
        "Best convective response in each experiment  (D02)\n"
        f"Peak-window w:  ON = {pk_on_win:.1f} m/s   |   OFF = {pk_off_win:.1f} m/s"
        f"   →  ratio = {win_ratio_txt}    "
        f"||   accum precip ratio = {p_ratio}",
        fontsize=12,
    )
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", framealpha=0.9, fontsize=10)

    ax.xaxis.set_major_locator(mdates.HourLocator(interval=12))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H UTC"))
    fig.autofmt_xdate(rotation=0, ha="center")

    # --- inset map of the two cells ---
    inset = fig.add_axes([0.69, 0.55, 0.27, 0.32])
    inset.add_patch(plt.Rectangle((LON_MIN, LAT_MIN),
                                   LON_MAX - LON_MIN, LAT_MAX - LAT_MIN,
                                   fill=False, edgecolor="black", linewidth=1.0))
    inset.plot(lon_on, lat_on, "o", color="crimson", markersize=10,
               markeredgecolor="white")
    inset.plot(lon_off, lat_off, "s", color="steelblue", markersize=10,
               markeredgecolor="white")
    inset.annotate("ON", (lon_on, lat_on), xytext=(5, 5),
                   textcoords="offset points", fontsize=9, color="crimson",
                   fontweight="bold")
    inset.annotate("OFF", (lon_off, lat_off), xytext=(5, -10),
                   textcoords="offset points", fontsize=9, color="steelblue",
                   fontweight="bold")
    inset.set_xlim(LON_MIN - 0.2, LON_MAX + 0.2)
    inset.set_ylim(LAT_MIN - 0.2, LAT_MAX + 0.2)
    inset.set_aspect("equal")
    inset.set_title(f"cells  ({dist_km:.0f} km apart)", fontsize=9)
    inset.tick_params(labelsize=7)
    inset.set_xlabel("lon", fontsize=8)
    inset.set_ylabel("lat", fontsize=8)

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    print(f"\nsaved -> {OUT_PNG}")


def haversine(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1 = np.radians(lat1); p2 = np.radians(lat2)
    dp = np.radians(lat2 - lat1); dl = np.radians(lon2 - lon1)
    a = np.sin(dp / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return float(2 * R * np.arcsin(np.sqrt(a)))


if __name__ == "__main__":
    main()
