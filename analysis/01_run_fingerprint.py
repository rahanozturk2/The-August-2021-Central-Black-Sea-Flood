# -*- coding: utf-8 -*-
"""01_run_fingerprint.py -- her MP28 aday run'inin WRF konfigurasyon parmak izi."""
import os, hashlib
from netCDF4 import Dataset

from paths import CAL as BASE, DATA
RUNS = ["era5_micro6_sstoff", "era5_micro8_sstoff", "era5_micro9_sstoff",
        "era5_micro10_sstoff", "era5_micro28_sstoff", "era5_micro28new_sstoff",
        "era5_micro28new_sston", "era5_micro28_sstoff_mountainoff"]

ATTRS = ["MP_PHYSICS", "MP_HAIL_OPT", "HAIL_OPT", "SST_UPDATE", "BL_PBL_PHYSICS",
         "SF_SFCLAY_PHYSICS", "SF_SURFACE_PHYSICS", "RA_LW_PHYSICS", "RA_SW_PHYSICS",
         "CU_PHYSICS", "SIMULATION_START_DATE", "DX", "DY", "TITLE"]

def head_hash(path, nbytes=8 * 1024 * 1024):
    h = hashlib.md5()
    with open(path, "rb") as f:
        h.update(f.read(nbytes))
    return h.hexdigest()[:12]

for run in RUNS:
    d = os.path.join(BASE, run)
    f = os.path.join(d, "wrfout_d02_2021-08-11_00_00_00")
    if not os.path.exists(f):
        print(f"{run:34s} -> d02 yok"); continue
    nc = Dataset(f)
    vals = {a: nc.getncattr(a) for a in ATTRS if a in nc.ncattrs()}
    nc.close()
    print(f"\n### {run}")
    print(f"    head-md5(8MB) = {head_hash(f)}   size = {os.path.getsize(f)}")
    for k in ATTRS:
        if k in vals:
            print(f"    {k:24s} = {vals[k]}")
    nml = os.path.join(d, "namelist.input")
    print(f"    namelist.input: {'VAR' if os.path.exists(nml) else 'yok'}")
