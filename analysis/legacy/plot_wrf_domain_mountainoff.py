"""
WRF domain (D01 + D02) figure — Mountain-OFF experiment.

Same layout as plot_wrf_domain.py, but the D02 topography is read from
the mountain-off wrfout (terrain flattened to a coastal-plain base).
D01 surroundings are read from the mountain-on wrfout so the figure
contrasts the unaltered region with the flattened nest.

Run from the project root:
    python scripts/plot_wrf_domain_mountainoff.py
"""

from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parent.parent
MON_D01 = ROOT / "era5_micro28new_sstoff" / "wrfout_d01_2021-08-11_00_00_00"
MOFF_D02 = (
    ROOT / "era5_micro28_sstoff_mountainoff" / "wrfout_d02_2021-08-11_00_00_00"
)
OUT_PNG = ROOT / "igrs_" / "wrf_domain_mountainoff.png"


def read_wrfout(path):
    d = Dataset(path)
    lat = d.variables["XLAT"][0]
    lon = d.variables["XLONG"][0]
    hgt = d.variables["HGT"][0]
    meta = dict(
        cen_lat=float(d.CEN_LAT),
        cen_lon=float(d.CEN_LON),
        truelat1=float(d.TRUELAT1),
        truelat2=float(d.TRUELAT2),
        stand_lon=float(d.STAND_LON),
    )
    d.close()
    return lat, lon, hgt, meta


def domain_outline(lat, lon):
    ring_lon = np.concatenate([lon[0, :], lon[:, -1], lon[-1, ::-1], lon[::-1, 0]])
    ring_lat = np.concatenate([lat[0, :], lat[:, -1], lat[-1, ::-1], lat[::-1, 0]])
    return ring_lon, ring_lat


def main():
    lat1, lon1, hgt1, m1 = read_wrfout(MON_D01)
    lat2, lon2, hgt2_off, _ = read_wrfout(MOFF_D02)

    print(f"D01 (mountain-on)   HGT max = {hgt1.max():.1f}  m")
    print(f"D02 (mountain-off)  HGT min/mean/max = "
          f"{hgt2_off.min():.1f} / {hgt2_off.mean():.1f} / {hgt2_off.max():.1f}  m")

    proj = ccrs.LambertConformal(
        central_longitude=m1["stand_lon"],
        central_latitude=m1["cen_lat"],
        standard_parallels=(m1["truelat1"], m1["truelat2"]),
    )

    fig = plt.figure(figsize=(11, 8))
    ax = plt.axes(projection=proj)

    levels = np.arange(0, 2401, 200)

    # D01 real terrain
    land1 = np.ma.masked_less_equal(hgt1, 0.5)
    cf = ax.contourf(
        lon1, lat1, land1,
        levels=levels, cmap="terrain",
        transform=ccrs.PlateCarree(), extend="max",
    )

    # D02 flattened terrain on top
    land2 = np.ma.masked_less_equal(hgt2_off, 0.5)
    ax.contourf(
        lon2, lat2, land2,
        levels=levels, cmap="terrain",
        transform=ccrs.PlateCarree(), extend="max",
    )

    ax.add_feature(cfeature.OCEAN, facecolor="#cfe2f3", zorder=0)
    ax.add_feature(cfeature.COASTLINE, linewidth=1.0, edgecolor="black")
    ax.add_feature(cfeature.BORDERS, linewidth=0.8, edgecolor="black")

    r1_lon, r1_lat = domain_outline(lat1, lon1)
    ax.plot(r1_lon, r1_lat, color="black", linewidth=1.5, linestyle="--",
            transform=ccrs.PlateCarree(), zorder=4)
    r2_lon, r2_lat = domain_outline(lat2, lon2)
    ax.plot(r2_lon, r2_lat, color="crimson", linewidth=2.5,
            transform=ccrs.PlateCarree(), zorder=5)

    ax.text(lon1[-3, 4], lat1[-3, 4], "D01  (3 km)",
            transform=ccrs.PlateCarree(),
            fontsize=14, fontweight="bold", color="black",
            bbox=dict(facecolor="white", edgecolor="black", pad=3),
            zorder=6)
    ax.text(lon2[-3, 4], lat2[-3, 4], "D02  (1 km)  Mountain-OFF",
            transform=ccrs.PlateCarree(),
            fontsize=14, fontweight="bold", color="crimson",
            bbox=dict(facecolor="white", edgecolor="crimson", pad=3),
            zorder=6)

    ax.set_extent(
        [lon1.min() - 0.5, lon1.max() + 0.5,
         lat1.min() - 0.5, lat1.max() + 0.5],
        crs=ccrs.PlateCarree(),
    )

    gl = ax.gridlines(crs=ccrs.PlateCarree(), draw_labels=True,
                      linewidth=0.6, color="gray", alpha=0.5, linestyle="--")
    gl.top_labels = False
    gl.right_labels = False
    gl.xlabel_style = {"size": 11}
    gl.ylabel_style = {"size": 11}

    cbar = plt.colorbar(cf, ax=ax, orientation="vertical", shrink=0.75, pad=0.04)
    cbar.set_label("Terrain Height (m)", fontsize=12)
    cbar.ax.tick_params(labelsize=10)

    ax.set_title(
        f"WRF Nested Domains  |  Mountain-OFF Experiment  "
        f"(D02 max HGT = {float(hgt2_off.max()):.0f} m)",
        fontsize=13,
    )

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
    print(f"saved -> {OUT_PNG}")


if __name__ == "__main__":
    main()
