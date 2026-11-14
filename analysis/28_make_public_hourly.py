# -*- coding: utf-8 -*-
"""
28_make_public_hourly.py -- Rev1: kamuya acik depo icin her kosunun saatlik yuzey alanlari.

Her kosu icin (MP6, MP8, MP9, MP10, MP28 Mountain-ON, MP28 Mountain-OFF), ic domain (d02):
  U10, V10 (m s-1), T2 (K), SLP (hPa) : saat basindaki anlik deger, 9 Agu 00 - 13 Agu 00 UTC (97 zaman)
  PRECIP_1H (mm)           : saatlik birikim, sol kenar etiketli (zaman t -> t..t+1), 96 saat
SLP: en alt model seviyesinden standart indirgeme (27_blocking_frames.py ile ayni);
     yuksek arazide guvenilmez.
Statik alanlar (XLAT, XLONG, HGT, LANDMASK) her dosyada var.
Sikistirma: zlib + shuffle, anlamli basamak sinirlamasi (0.01).
Cikti: <REPO>/data/processed/hourly/wrf_d02_hourly_<RUN>.nc
"""
import os, sys, io
from glob import glob
import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
from paths import ROOT, DATA, OBS
CAL = os.path.join(ROOT, "Calisma")
OUTD = os.path.join(DATA, "hourly")
RUNS = {"MP6": "era5_micro6_sstoff", "MP8": "era5_micro8_sstoff", "MP9": "era5_micro9_sstoff",
        "MP10": "era5_micro10_sstoff", "MP28": "era5_micro28new_sstoff",
        "MP28_mountain_off": "era5_micro28_sstoff_mountainoff"}


def main():
    os.makedirs(OUTD, exist_ok=True)
    for name, run in RUNS.items():
        files = sorted(glob(os.path.join(CAL, run, "wrfout_d02*")))
        T, U, V, T2, A, S = [], [], [], [], [], []
        for f in files:
            nc = Dataset(f)
            T += ["".join(r.astype(str)) for r in nc["Times"][:]]
            U.append(np.asarray(nc["U10"][:])); V.append(np.asarray(nc["V10"][:]))
            T2.append(np.asarray(nc["T2"][:]))
            A.append(np.asarray(nc["RAINNC"][:] + nc["RAINC"][:]))
            p1 = np.asarray(nc["P"][:, 0] + nc["PB"][:, 0]); th1 = np.asarray(nc["T"][:, 0]) + 300.0
            qv1 = np.asarray(nc["QVAPOR"][:, 0])
            zw = (np.asarray(nc["PH"][:, :2]) + np.asarray(nc["PHB"][:, :2])) / 9.81
            z1 = 0.5 * (zw[:, 0] + zw[:, 1]); tv1 = th1 * (p1 / 1e5) ** 0.2857 * (1 + 0.61 * qv1)
            S.append(p1 * (1 + 0.0065 * z1 / tv1) ** (9.81 / (287.04 * 0.0065)) / 100.0)
            if f == files[0]:
                st = {k: np.asarray(nc[k][0]) for k in ("XLAT", "XLONG", "HGT", "LANDMASK")}
                attrs = {k: getattr(nc, k) for k in ("MP_PHYSICS", "DX", "DY", "CEN_LAT", "CEN_LON",
                                                     "TRUELAT1", "TRUELAT2", "STAND_LON", "MAP_PROJ")}
            nc.close()
        U, V, T2, A, S = map(np.concatenate, (U, V, T2, A, S))
        P = np.clip(np.diff(A, axis=0), 0, None)
        out = os.path.join(OUTD, f"wrf_d02_hourly_{name}.nc")
        o = Dataset(out, "w", format="NETCDF4")
        o.title = f"WRF v4.4.1 inner domain (1 km), hourly surface fields, run {name}"
        o.source = f"wrfout_d02 of run directory {run}"
        o.time_convention = "U10, V10, T2, SLP: instantaneous at 'time'; PRECIP_1H: accumulation from 'time' to 'time'+1 h"
        for k, v in attrs.items():
            setattr(o, k, v)
        ny, nx = U.shape[1:]
        o.createDimension("time", len(T)); o.createDimension("time_p", len(T) - 1)
        o.createDimension("south_north", ny); o.createDimension("west_east", nx)
        tv = o.createVariable("time", str, ("time",)); tv[:] = np.array(T, dtype=object)
        tp = o.createVariable("time_precip", str, ("time_p",)); tp[:] = np.array(T[:-1], dtype=object)
        kw = dict(zlib=True, complevel=6, shuffle=True, least_significant_digit=2)
        for k, a, u in (("XLAT", st["XLAT"], "degree_north"), ("XLONG", st["XLONG"], "degree_east"),
                        ("HGT", st["HGT"], "m"), ("LANDMASK", st["LANDMASK"], "1")):
            x = o.createVariable(k, "f4", ("south_north", "west_east"), zlib=True, complevel=6)
            x[:] = a; x.units = u
        for k, a, u, dims in (("U10", U, "m s-1", "time"), ("V10", V, "m s-1", "time"),
                              ("T2", T2, "K", "time"), ("SLP", S, "hPa", "time"), ("PRECIP_1H", P, "mm", "time_p")):
            x = o.createVariable(k, "f4", (dims, "south_north", "west_east"), **kw)
            x[:] = a; x.units = u
        o.close()
        print(f"{name:20s} -> {os.path.getsize(out)/1e6:6.1f} MB")


if __name__ == "__main__":
    main()
