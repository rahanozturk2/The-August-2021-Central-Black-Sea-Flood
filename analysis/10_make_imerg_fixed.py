# -*- coding: utf-8 -*-
"""
10_make_imerg_fixed.py -- duzeltilmis IMERG dosyasini uretir.

HATA: notebook'ta .nc'yi ureten hucrede
        da_hour = da_half.resample(time="1H").sum()
      IMERG degerleri mm/hr cinsinden ORAN oldugu icin .sum() yerine .mean()
      olmaliydi. Her deger gercek saatlik birikimin tam 2 katina cikmis.

Bu script orijinal dosyaya DOKUNMAZ; yaninda duzeltilmis bir kopya olusturur:
    IMERG_WRFgrid_hourly.nc          (orijinal, hatali -- korunuyor)
    IMERG_WRFgrid_hourly_FIXED.nc    (yeni, dogru mm birikim)
"""
import os
import sys
import io

import numpy as np
import xarray as xr

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
SRC = os.path.join(CAL, "IMERG_WRFgrid_hourly.nc")
DST = os.path.join(CAL, "IMERG_WRFgrid_hourly_FIXED.nc")

d = xr.open_dataset(SRC)
v = d["IMERG_precip_hourly"]
print(f"  kaynak : {SRC}")
print(f"           max={float(v.max()):.2f}  ortalama={float(v.mean()):.4f}")

fixed = v * 0.5
fixed.name = "IMERG_precip_hourly"
fixed.attrs.update({
    "units": "mm",
    "long_name": "Hourly precipitation accumulation, GPM IMERG Late Run V07B",
    "source_product": "3B-HHR-L.MS.MRG.3IMERG V07B",
    "grid": "regridded to WRF D02 (297x297, dx = 1 km), nearest neighbour",
    "correction": ("Source file IMERG_WRFgrid_hourly.nc summed the two half-hourly "
                   "rates (mm/hr) instead of averaging them, so every value was "
                   "exactly 2x the true hourly accumulation. Values here are the "
                   "source multiplied by 0.5. Verified against raw HDF5 at four "
                   "station points and days; ratio was 2.000 in every case."),
})
out = fixed.to_dataset()
out.attrs["history"] = "Corrected by 10_make_imerg_fixed.py (Calisma/Makale/ciko)"

if os.path.exists(DST):
    os.remove(DST)
out.to_netcdf(DST)
d.close()

chk = xr.open_dataset(DST)["IMERG_precip_hourly"]
print(f"  yazildi: {DST}")
print(f"           max={float(chk.max()):.2f}  ortalama={float(chk.mean()):.4f}")
tot = chk.sel(time=slice("2021-08-09T00", "2021-08-13T00")).sum("time")
print(f"  olay toplami (9-13 Agu) D02 maksimumu = {float(tot.max()):.1f} mm")
chk.close()
print("\n  NOT: orijinal dosya silinmedi. Yeni scriptler _FIXED dosyasini kullanmali.")
