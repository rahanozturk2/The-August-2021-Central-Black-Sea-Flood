"""
Time series of box-maximum vertical velocity (w) for
Mountain-ON vs Mountain-OFF, plotted separately for D01 and D02.

Box (high-impact zone, coast + Kure foothills):
    lat in [41.5, 42.0]
    lon in [33.0, 35.5]

For every wrfout time step the script reads W (on the staggered grid),
destaggers to mass points, slices to the lat/lon box, takes the maximum
over (z, y_box, x_box), and stores the time series.  Two PNGs are written:
    igrs_/w_box_max_d01.png
    igrs_/w_box_max_d02.png

Run from the project root:
    python scripts/plot_w_timeseries_box.py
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
OUT_DIR = ROOT / "igrs_"

# Box of interest
LAT_MIN, LAT_MAX = 41.5, 42.0
LON_MIN, LON_MAX = 33.0, 35.5


def decode_times(ds):
    """Return a list of python datetimes from the wrfout Times variable."""
    raw = ds.variables["Times"][:]
    out = []
    for row in raw:
        s = b"".join(row).decode("ascii") if isinstance(row[0], bytes) else "".join(row)
        out.append(datetime.strptime(s, "%Y-%m-%d_%H:%M:%S"))
    return out


def box_max_w(ds, lat_min, lat_max, lon_min, lon_max):
    """Per-time max of destaggered w inside the lat/lon box."""
    xlat = ds.variables["XLAT"][0]
    xlon = ds.variables["XLONG"][0]
    mask = (xlat >= lat_min) & (xlat <= lat_max) & (xlon >= lon_min) & (xlon <= lon_max)
    if not mask.any():
        return None

    W = ds.variables["W"][:]                       # (t, z_stag, y, x)
    w_mass = 0.5 * (W[:, :-1, :, :] + W[:, 1:, :, :])  # destagger to (t, z, y, x)

    # Broadcast mask over (z, y, x) and reduce
    # Easier: apply mask along (y, x) and take max over (z, masked_yx)
    res = []
    for t in range(w_mass.shape[0]):
        slab = w_mass[t][:, mask]                  # (z, n_pts_in_box)
        res.append(float(np.nanmax(slab)))
    return np.array(res)


def collect_series(run_dir, domain_tag):
    """Walk all wrfout files in run_dir for the given domain, return (times, max_w)."""
    files = sorted(glob(str(Path(run_dir) / f"wrfout_{domain_tag}_*")))
    times_all, vals_all = [], []
    for f in files:
        ds = Dataset(f)
        try:
            times = decode_times(ds)
            vals = box_max_w(ds, LAT_MIN, LAT_MAX, LON_MIN, LON_MAX)
        finally:
            ds.close()
        if vals is None:
            print(f"  WARN: box empty in {f}")
            continue
        times_all.extend(times)
        vals_all.extend(vals.tolist())

    # Some events show up twice when files overlap at boundaries; dedupe by time.
    if not times_all:
        return np.array([]), np.array([])
    pairs = sorted(zip(times_all, vals_all), key=lambda p: p[0])
    out_t, out_v, seen = [], [], set()
    for t, v in pairs:
        if t in seen:
            continue
        seen.add(t)
        out_t.append(t)
        out_v.append(v)
    return np.array(out_t), np.array(out_v)


def plot_one(domain_tag, t_on, w_on, t_off, w_off, out_path, title):
    fig, ax = plt.subplots(figsize=(12, 5))
    ax.plot(t_on, w_on, color="crimson", linewidth=2.0,
            marker="o", markersize=4, label="Mountain-ON  (control)")
    ax.plot(t_off, w_off, color="steelblue", linewidth=2.0,
            marker="s", markersize=4, label="Mountain-OFF")

    ax.set_xlabel("Time (UTC)")
    ax.set_ylabel("Box-max  w  (m s$^{-1}$)")
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", framealpha=0.9)

    ax.xaxis.set_major_locator(mdates.HourLocator(interval=6))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b\n%H UTC"))
    fig.autofmt_xdate(rotation=0, ha="center")

    # Quick annotation of the two maxima
    if w_on.size:
        i = int(np.nanargmax(w_on))
        ax.annotate(f"max {w_on[i]:.1f} m/s\n{t_on[i]:%d %b %H:%M}",
                    xy=(t_on[i], w_on[i]),
                    xytext=(10, -10), textcoords="offset points",
                    fontsize=9, color="crimson")
    if w_off.size:
        j = int(np.nanargmax(w_off))
        ax.annotate(f"max {w_off[j]:.1f} m/s\n{t_off[j]:%d %b %H:%M}",
                    xy=(t_off[j], w_off[j]),
                    xytext=(10, 10), textcoords="offset points",
                    fontsize=9, color="steelblue")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    print(f"saved -> {out_path}")


def main():
    print(f"Box: lat [{LAT_MIN}, {LAT_MAX}]  lon [{LON_MIN}, {LON_MAX}]\n")

    for tag, out_name, title_extra in [
        ("d01", "w_box_max_d01.png", "D01 (3 km)"),
        ("d02", "w_box_max_d02.png", "D02 (1 km)"),
    ]:
        print(f"--- {tag.upper()} ---")
        print(" Mountain-ON ...")
        t_on, w_on = collect_series(DIR_ON, tag)
        print(f"   {len(t_on)} time steps, max = {w_on.max():.2f} m/s"
              if w_on.size else "   no data")
        print(" Mountain-OFF ...")
        t_off, w_off = collect_series(DIR_OFF, tag)
        print(f"   {len(t_off)} time steps, max = {w_off.max():.2f} m/s"
              if w_off.size else "   no data")

        title = (f"Box-max Vertical Velocity  |  {title_extra}\n"
                 f"Box: {LAT_MIN}°–{LAT_MAX}°N, "
                 f"{LON_MIN}°–{LON_MAX}°E")
        plot_one(tag, t_on, w_on, t_off, w_off, OUT_DIR / out_name, title)
        print()


if __name__ == "__main__":
    main()
