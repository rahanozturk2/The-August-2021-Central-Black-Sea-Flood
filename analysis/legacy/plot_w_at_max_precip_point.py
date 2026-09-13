"""
Single-point w time series at the grid cell of maximum accumulated
precipitation inside the coastal box.

Runs both domains (D01 and D02) in one go and writes a separate PNG for
each so they can sit side-by-side on a slide.

Run from the project root:
    python scripts/plot_w_at_max_precip_point.py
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

OUT_DIR = ROOT / "igrs_"


def decode_times(ds):
    raw = ds.variables["Times"][:]
    return [datetime.strptime(
        "".join([c.decode() if isinstance(c, bytes) else c for c in row]),
        "%Y-%m-%d_%H:%M:%S") for row in raw]


def find_max_precip_point(run_dir, domain):
    files = sorted(glob(str(run_dir / f"wrfout_{domain}_*")))
    last = files[-1]
    ds = Dataset(last)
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


def w_timeseries_at_point(run_dir, domain, j, i):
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


def run_for_domain(domain):
    print(f"\n=== {domain.upper()} ===")
    lat0, lon0, j, i, acc = find_max_precip_point(DIR_ON, domain=domain)
    print(f"  max-precip cell   lat = {lat0:.3f}   lon = {lon0:.3f}   "
          f"grid (j, i) = ({j}, {i})")
    print(f"  accumulated precip @ that cell  = {acc:.1f}  mm  (mountain-on)")

    t_on, w_on = w_timeseries_at_point(DIR_ON, domain, j, i)
    t_off, w_off = w_timeseries_at_point(DIR_OFF, domain, j, i)
    print(f"  ON   {len(t_on)} steps   max w = {w_on.max():.2f} m/s  "
          f"at {t_on[w_on.argmax()]:%d %b %H UTC}")
    print(f"  OFF  {len(t_off)} steps   max w = {w_off.max():.2f} m/s  "
          f"at {t_off[w_off.argmax()]:%d %b %H UTC}")
    if w_off.max() > 0:
        print(f"  ratio on/off = {w_on.max() / w_off.max():.2f}x")

    fig, ax = plt.subplots(figsize=(12, 5))
    ax.plot(t_on, w_on, color="crimson", linewidth=2.0, marker="o",
            markersize=4, label="Mountain-ON  (control)")
    ax.plot(t_off, w_off, color="steelblue", linewidth=2.0, marker="s",
            markersize=4, label="Mountain-OFF")

    res = "3 km" if domain == "d01" else "1 km"
    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel("Column-max  w  (m s$^{-1}$)")
    ax.set_title(
        f"{domain.upper()} ({res})  |  column-max w at max-precip cell\n"
        f"({lat0:.2f}°N, {lon0:.2f}°E)  |  accum precip ON = {acc:.0f} mm",
        fontsize=12,
    )
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", framealpha=0.9)

    ax.xaxis.set_major_locator(mdates.HourLocator(interval=12))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H UTC"))
    fig.autofmt_xdate(rotation=0, ha="center")

    out_path = OUT_DIR / f"w_timeseries_at_max_precip_{domain}.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  saved -> {out_path}")


def main():
    for dom in ("d01", "d02"):
        run_for_domain(dom)


if __name__ == "__main__":
    main()
