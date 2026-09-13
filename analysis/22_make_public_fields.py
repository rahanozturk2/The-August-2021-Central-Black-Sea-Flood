# -*- coding: utf-8 -*-
"""
22_make_public_fields.py -- wrfout'tan kamuya acik depoya gidecek 2-B alanlari cikarir.

Uretilenler (data/processed/):
  wrf_static_d01.nc, wrf_static_d02.nc
      XLAT, XLONG, LANDMASK ve HGT (Mountain-ON) + HGT_OFF (Mountain-OFF).
      Fig. 1, 2, 12, 13, S1 yalnizca bu statik alanlara ihtiyac duyar.
  wrf_d02_surface_fields.nc
      Olay toplam yagisi (RAINC+RAINNC, 13 Agu 00 UTC) bes sema + Mountain-OFF icin;
      10 m ruzgar (U10, V10) 11 Agu 10:00 UTC. Fig. 9 bunu okur.
  wrf_d02_hourly_precip_MP28.nc
      MP28 Mountain-ON ve Mountain-OFF saatlik yagis (sol kenar etiketli, 96 saat).
      Fig. 13 centroid hesabinin (19_centroid.py) girdisi.

Tam wrfout arsivi GitHub'a sigmadigi icin (~85 GB) bu dosyalar makaledeki
haritalarin yeniden uretilebilmesini saglar.
"""
import os
import sys
from glob import glob

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import CAL, DATA as OUT

RUNS = {"MP6": "era5_micro6_sstoff", "MP8": "era5_micro8_sstoff",
        "MP9": "era5_micro9_sstoff", "MP10": "era5_micro10_sstoff",
        "MP28": "era5_micro28new_sstoff", "MP28_OFF": "era5_micro28_sstoff_mountainoff"}
WIND_TIME = "2021-08-11_10:00:00"
Z = dict(zlib=True, complevel=4)


def times_of(nc):
    return ["".join(r.astype(str)) for r in nc.variables["Times"][:]]


def static():
    for dom in ("d01", "d02"):
        on = Dataset(os.path.join(CAL, RUNS["MP28"], f"wrfout_{dom}_2021-08-11_00_00_00"))
        off = Dataset(os.path.join(CAL, RUNS["MP28_OFF"], f"wrfout_{dom}_2021-08-11_00_00_00"))
        p = os.path.join(OUT, f"wrf_static_{dom}.nc")
        if os.path.exists(p):
            os.remove(p)
        d = Dataset(p, "w", format="NETCDF4")
        ny, nx = on.variables["HGT"].shape[1:]
        d.createDimension("Time", 1)
        d.createDimension("south_north", ny)
        d.createDimension("west_east", nx)
        for name, src, ln in [("XLAT", on, "latitude, mass grid"),
                              ("XLONG", on, "longitude, mass grid"),
                              ("LANDMASK", on, "land mask (1 = land)"),
                              ("HGT", on, "terrain height, Mountain-ON (control)"),
                              ("HGT_OFF", off, "terrain height, Mountain-OFF experiment")]:
            v = d.createVariable(name, "f4", ("Time", "south_north", "west_east"), **Z)
            v[:] = np.asarray(src.variables[name.replace("_OFF", "")][0])[None]
            v.long_name = ln
            v.units = "m" if name.startswith("HGT") else ("degrees" if name.startswith("X") else "1")
        d.dx_m = float(on.DX)
        d.description = (f"Static fields of WRF domain {dom.upper()} extracted from the "
                         "wrfout files of the control (Mountain-ON) and Mountain-OFF runs; "
                         "same indexing convention as wrfout ([Time, south_north, west_east]).")
        d.close(); on.close(); off.close()
        print(f"  {p}  ({os.path.getsize(p)/1e6:.1f} MB)")


def surface():
    p = os.path.join(OUT, "wrf_d02_surface_fields.nc")
    if os.path.exists(p):
        os.remove(p)
    d = Dataset(p, "w", format="NETCDF4")
    first = True
    for tag, run in RUNS.items():
        files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
        last = Dataset(files[-1])
        if first:
            ny, nx = last.variables["HGT"].shape[1:]
            d.createDimension("south_north", ny)
            d.createDimension("west_east", nx)
            for name in ("XLAT", "XLONG", "HGT", "LANDMASK"):
                v = d.createVariable(name, "f4", ("south_north", "west_east"), **Z)
                v[:] = np.asarray(last.variables[name][0])
            first = False
        tot = np.asarray(last.variables["RAINC"][-1]) + np.asarray(last.variables["RAINNC"][-1])
        tl = times_of(last)[-1]
        last.close()
        v = d.createVariable(f"PTOT_{tag}", "f4", ("south_north", "west_east"), **Z)
        v[:] = tot
        v.units = "mm"
        v.long_name = f"event total precipitation (RAINC+RAINNC) at {tl}, run {run}"

        nc = Dataset(os.path.join(CAL, run, "wrfout_d02_2021-08-11_00_00_00"))
        k = times_of(nc).index(WIND_TIME)
        for w in ("U10", "V10"):
            v = d.createVariable(f"{w}_{tag}", "f4", ("south_north", "west_east"), **Z)
            v[:] = np.asarray(nc.variables[w][k])
            v.units = "m s-1"
            v.long_name = f"10-m wind component {w} at {WIND_TIME.replace('_', ' ')} UTC, run {run}"
        nc.close()
        print(f"  {tag:8s} total max {tot.max():.1f} mm")
    d.description = ("Selected 2-D fields of WRF domain D02 (1 km) for the five microphysics "
                     "runs (Mountain-ON) and the MP28 Mountain-OFF run. Extracted from wrfout "
                     "with analysis/22_make_public_fields.py.")
    d.close()
    print(f"  {p}  ({os.path.getsize(p)/1e6:.1f} MB)")


def hourly():
    p = os.path.join(OUT, "wrf_d02_hourly_precip_MP28.nc")
    if os.path.exists(p):
        os.remove(p)
    d = Dataset(p, "w", format="NETCDF4")
    first = True
    for tag in ("MP28", "MP28_OFF"):
        files = sorted(glob(os.path.join(CAL, RUNS[tag], "wrfout_d02*")))
        acc, times = [], []
        for f in files:
            nc = Dataset(f)
            acc.append(np.asarray(nc.variables["RAINC"][:]) + np.asarray(nc.variables["RAINNC"][:]))
            times += times_of(nc)
            nc.close()
        acc = np.concatenate(acc, 0)
        hr = np.diff(acc, axis=0)
        hr[hr < 0] = 0.0
        if first:
            nt, ny, nx = hr.shape
            d.createDimension("time", nt)
            d.createDimension("south_north", ny)
            d.createDimension("west_east", nx)
            t = d.createVariable("time", "i4", ("time",))
            t[:] = np.arange(nt)
            t.units = "hours since 2021-08-09 00:00:00"
            t.long_name = "start of the hourly accumulation window (left-edge labelling)"
            nc = Dataset(files[0])
            for name in ("XLAT", "XLONG", "HGT", "LANDMASK"):
                v = d.createVariable(name, "f4", ("south_north", "west_east"), **Z)
                v[:] = np.asarray(nc.variables[name][0])
            nc.close()
            first = False
        v = d.createVariable(f"PREC_{tag}", "f4", ("time", "south_north", "west_east"), **Z)
        v[:] = hr.astype("f4")
        v.units = "mm"
        v.long_name = (f"hourly precipitation, run {RUNS[tag]}; value at t is the accumulation "
                       "between t and t+1 h (RAINC+RAINNC forward difference)")
        print(f"  {tag:8s} {nt} h, {times[0]} -> {times[-1]}, max hourly {hr.max():.1f} mm")
    d.description = ("Hourly precipitation of the MP28 control (Mountain-ON) and Mountain-OFF "
                     "runs on WRF domain D02. Extracted with analysis/22_make_public_fields.py.")
    d.close()
    print(f"  {p}  ({os.path.getsize(p)/1e6:.1f} MB)")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    static()
    surface()
    hourly()
