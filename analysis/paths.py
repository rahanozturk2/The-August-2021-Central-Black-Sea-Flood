# -*- coding: utf-8 -*-
"""Central path configuration for the analysis scripts.

Everything that ships with the repository is addressed relative to this file:

  DATA  -> data/processed   fields extracted from the WRF output (JSON caches),
                            the corrected IMERG file, Taylor statistics
  OBS   -> data/obs         station products derived from the MGM records
  FIG   -> figures          where the fig*.py scripts write their PNGs
  IDEAL -> model/idealized_2d/revision1_dry/wrfout_d01_0001   idealized 2-D dry run
                            of revision 1

The raw WRF output (about 85 GB for the six runs) is NOT on GitHub; it is
archived separately (see model/README.md).  Scripts that read wrfout files
look for them under ROOT, which can be pointed at the downloaded archive with
the environment variable BLACKSEA_ROOT.  The expected layout is

  ROOT/Calisma/<run_name>/wrfout_d0[12]_2021-08-1?_00_00_00
  ROOT/Calisma/IMERG_WRFgrid_hourly.nc            (uncorrected, see 09_imerg_fix.py)
  ROOT/merged_obs_wrf_era5_micro*_sstoff.csv      (station-model merge, MGM data)
"""
import os

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "data", "processed")
OBS = os.path.join(REPO, "data", "obs")
FIG = os.path.join(REPO, "figures")
IDEAL = os.path.join(REPO, "model", "idealized_2d", "revision1_dry", "wrfout_d01_0001")

ROOT = os.environ.get("BLACKSEA_ROOT", r"C:\Rahan\ITU\DR_Mountain")
CAL = os.path.join(ROOT, "Calisma")
