# -*- coding: utf-8 -*-
"""
00_identify_mp28.py  --  Ciko / MP28 run identification
--------------------------------------------------------
Figure_7 (hyetograph) icindeki kirmizi MP28 egrisinin hangi WRF run'indan
geldigini sayisal olarak belirler.

Yontem (notebook CELL 158/159 ile birebir ayni):
  1) d02 son dosyada, analiz kutusu icinde (41.5-42.0 N, 33.5-35.0 E)
     RAINC+RAINNC toplami maksimum olan grid noktasi bulunur.
  2) O grid icin tum zaman adimlarinda kumulatif yagis okunur, saatlik farki alinir.
  3) Elde edilen seri, figure_7'den okunan referans tepe degerleriyle karsilastirilir.
"""
import os
import numpy as np
from netCDF4 import Dataset

from paths import CAL as BASE, DATA

CANDIDATES = {
    "era5_micro28_sstoff":            "MP28 'eski' run (sstoff)",
    "era5_micro28new_sstoff":         "MP28 'new' run (sstoff)",
    "era5_micro28new_sston":          "MP28 'new' run (SST ON)",
    "era5_micro28_sstoff_mountainoff":"MP28 Mountain-OFF (sstoff)",
}

LAT_MIN, LAT_MAX = 41.5, 42.0
LON_MIN, LON_MAX = 33.5, 35.0

# figure_7.png kirmizi egriden okunan referans degerler (mm/h)
REF_PEAKS = {"10 Aug ~18h": 55.5, "11 Aug ~06h": 62.5, "11 Aug ~08h": 66.2}


def read_times(nc):
    raw = nc.variables["Times"][:]
    out = []
    for row in raw:
        s = b"".join([bytes(c) for c in row]).decode("utf-8") if row.dtype.kind == "S" \
            else "".join([c for c in row])
        out.append(s.replace("_", " "))
    return out


def series_for(folder):
    fp = os.path.join(BASE, folder)
    files = sorted(f for f in os.listdir(fp) if f.startswith("wrfout_d02"))
    if not files:
        return None

    nc = Dataset(os.path.join(fp, files[-1]))
    rain = nc.variables["RAINC"][-1, :, :] + nc.variables["RAINNC"][-1, :, :]
    lats = nc.variables["XLAT"][0, :, :]
    lons = nc.variables["XLONG"][0, :, :]
    nc.close()

    mask = (lats >= LAT_MIN) & (lats <= LAT_MAX) & (lons >= LON_MIN) & (lons <= LON_MAX)
    masked = np.where(mask, rain, -1)
    iy, ix = np.unravel_index(np.argmax(masked), masked.shape)

    times, accum = [], []
    for fn in files:
        nc = Dataset(os.path.join(fp, fn))
        times.extend(read_times(nc))
        rc = np.atleast_1d(nc.variables["RAINC"][:, iy, ix])
        rn = np.atleast_1d(nc.variables["RAINNC"][:, iy, ix])
        accum.extend(np.asarray(rc) + np.asarray(rn))
        nc.close()

    acc = np.asarray(accum, dtype=float)
    hourly = np.diff(acc, prepend=acc[0])
    hourly = np.where(hourly < 0, 0.0, hourly)
    return dict(folder=folder, iy=int(iy), ix=int(ix),
                lat=float(lats[iy, ix]), lon=float(lons[iy, ix]),
                times=times, hourly=hourly, total=float(acc.max()))


def top_n(res, n=6):
    idx = np.argsort(res["hourly"])[::-1][:n]
    idx = sorted(idx, key=lambda i: res["times"][i])
    return [(res["times"][i], float(res["hourly"][i])) for i in idx]


if __name__ == "__main__":
    print("=" * 88)
    print("FIGURE_7 KIRMIZI EGRI (MP28) REFERANS TEPELERI:", REF_PEAKS)
    print("=" * 88)
    store = {}
    for folder, desc in CANDIDATES.items():
        try:
            r = series_for(folder)
        except Exception as e:
            print(f"\n### {folder}\n    HATA: {e}")
            continue
        if r is None:
            continue
        store[folder] = r
        print(f"\n### {folder}   [{desc}]")
        print(f"    max-grid: (iy={r['iy']}, ix={r['ix']})  lat={r['lat']:.3f}  lon={r['lon']:.3f}")
        print(f"    event total (RAINC+RAINNC) = {r['total']:.1f} mm")
        print(f"    hourly max = {r['hourly'].max():.1f} mm/h  @ {r['times'][int(np.argmax(r['hourly']))]}")
        print("    en yuksek 6 saat:")
        for t, v in top_n(r):
            print(f"        {t}   {v:6.1f} mm/h")

    # --- referans tepelerle skor ---
    print("\n" + "=" * 88)
    print("FIGURE_7 ILE UYUM SKORU (kucuk = iyi eslesme)")
    print("=" * 88)
    ref = np.array(sorted(REF_PEAKS.values(), reverse=True))
    for folder, r in store.items():
        got = np.array(sorted(r["hourly"], reverse=True)[:3])
        rmse = float(np.sqrt(np.mean((got - ref) ** 2)))
        print(f"  {folder:34s} ilk3={np.round(got,1)}  RMSE={rmse:6.2f}")
