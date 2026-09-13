# -*- coding: utf-8 -*-
"""
16_froude.py -- upstream Froude sayisinin enlem-zaman alaninda hesabi (Fig. 10 verisi).

Fr = U_cross / (N * h)

  U_cross : bariyere dik ruzgar bileseni. Sirt dogu-bati uzandigi icin bu V'dir;
            kuzeyli akis (V<0) bariyere DOGRU oldugu icin -V alinir.
  N       : Brunt-Vaisala frekansi, 0-h katmaninda potansiyel sicaklik profilinden
  h       : etkin dag yuksekligi

ESKI KODLA (notebook CELL 113) FARKLAR ve neden:
  1) Eski kod np.abs(v) kullaniyordu -> guneyli (bariyerden UZAKLASAN) akisi da
     bariyere dogru sayiyor. Burada isaretli bilesen kullanilir.
  2) Eski kod N2<=0 oldugunda Fr=2.5 sabiti atiyordu -> figurde yapay sicramalar.
     Burada NaN birakilir ve ayrica kac saatte olustugu raporlanir.
  3) Eski kod N'yi katmanin iki ucu arasindaki tek farktan hesapliyordu; burada
     ayrica en kucuk kareler egimi de hesaplanip ikisi karsilastirilir.
  4) h: eski kod 1500 m; makalenin Agnesi uydurmasi (§2.4) 1655 m veriyor.
     Ikisi de hesaplanir.
"""
import os
import sys
import io
import json
from glob import glob

import numpy as np
from netCDF4 import Dataset

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

from paths import CAL, DATA, OBS, IDEAL
RUN = "era5_micro28new_sstoff"
OUT = os.path.join(DATA, "froude.json")

LON0 = 34.32
LATS = np.arange(41.95, 42.95, 0.05)     # kiyidan acik denize dogru
HEIGHTS = {"h1500": 1500.0, "h1655": 1655.0}
PEAK = (173, 140)                        # analiz noktasi 41.823N 34.324E
G = 9.81


def times_of(nc):
    return ["".join(r.astype(str)).replace("_", " ") for r in nc.variables["Times"][:]]


def main():
    files = sorted(glob(os.path.join(CAL, RUN, "wrfout_d02*")))
    nc = Dataset(files[0])
    LAT = np.asarray(nc.variables["XLAT"][0])
    LON = np.asarray(nc.variables["XLONG"][0])
    LM = np.asarray(nc.variables["LANDMASK"][0])
    nc.close()

    j = int(np.argmin(np.abs(LON[LAT.shape[0] // 2, :] - LON0)))
    idx = []
    for la in LATS:
        i = int(np.argmin(np.abs(LAT[:, j] - la)))
        idx.append((i, float(LAT[i, j]), bool(LM[i, j] > 0.5)))
    print(f"  kesit boylami {LON[:, j].mean():.4f}E, {len(idx)} enlem")
    print(f"  enlem araligi {idx[0][1]:.3f} - {idx[-1][1]:.3f} N  "
          f"(kara olan: {sum(1 for _,_,l in idx if l)})")

    times, acc, prof = [], [], {}
    for f in files:
        nc = Dataset(f)
        ts = times_of(nc)
        times += ts
        acc.append(np.asarray(nc.variables["RAINC"][:, PEAK[0], PEAK[1]]) +
                   np.asarray(nc.variables["RAINNC"][:, PEAK[0], PEAK[1]]))
        ph = np.asarray(nc.variables["PH"][:, :, [i for i, _, _ in idx], j])
        phb = np.asarray(nc.variables["PHB"][:, :, [i for i, _, _ in idx], j])
        zw = (ph + phb) / G
        z = 0.5 * (zw[:, :-1] + zw[:, 1:])
        hgt = np.asarray(nc.variables["HGT"][0, [i for i, _, _ in idx], j])
        p = (np.asarray(nc.variables["P"][:, :, [i for i, _, _ in idx], j]) +
             np.asarray(nc.variables["PB"][:, :, [i for i, _, _ in idx], j]))
        th = np.asarray(nc.variables["T"][:, :, [i for i, _, _ in idx], j]) + 300.0
        v = np.asarray(nc.variables["V"][:, :, :, j])
        v = 0.5 * (v[:, :, [i for i, _, _ in idx]] + v[:, :, [i + 1 for i, _, _ in idx]])
        nc.close()
        prof.setdefault("z", []).append(z - hgt[None, None, :])   # yer ustu yukseklik
        prof.setdefault("th", []).append(th)
        prof.setdefault("v", []).append(v)

    Z = np.concatenate(prof["z"], 0)
    TH = np.concatenate(prof["th"], 0)
    V = np.concatenate(prof["v"], 0)
    a = np.concatenate(acc)
    hourly = np.diff(a)
    hourly = np.where(hourly >= 0, hourly, 0.0)      # sol kenar etiketli

    nt, nz, nl = Z.shape
    res = {k: np.full((nt, nl), np.nan) for k in HEIGHTS}
    Nfield = np.full((nt, nl), np.nan)
    Ufield = np.full((nt, nl), np.nan)
    n_unstable = 0
    for t in range(nt):
        for L in range(nl):
            z = Z[t, :, L]
            # Ortalama katmani = bariyer derinligi (h). Boylece U, N ve h
            # ayni katmani tarif eder; aksi halde 0-1500 m uzerinden ortalama
            # alip 1655 m'ye bolmek gibi bir tutarsizlik olur.
            m = (z >= 0) & (z <= HEIGHTS["h1655"])
            if m.sum() < 3:
                continue
            zl, thl = z[m], TH[t, m, L]
            slope = np.polyfit(zl, thl, 1)[0]         # en kucuk kareler dtheta/dz
            N2 = G / thl.mean() * slope
            if N2 <= 0:
                n_unstable += 1
                continue
            N = np.sqrt(N2)
            u = np.mean(-V[t, m, L])                  # kuzeyli akis pozitif
            Nfield[t, L] = N
            Ufield[t, L] = u
            for k, h in HEIGHTS.items():
                res[k][t, L] = u / (N * h)

    print(f"  N^2 <= 0 olan (zaman, enlem) hucre sayisi: {n_unstable} / {nt*nl}")
    print(f"  N araligi: {np.nanmin(Nfield):.4f} - {np.nanmax(Nfield):.4f} s^-1")
    print(f"  U_cross araligi: {np.nanmin(Ufield):.1f} - {np.nanmax(Ufield):.1f} m/s")

    for k in HEIGHTS:
        r = res[k]
        print(f"\n  --- h = {HEIGHTS[k]:.0f} m ---")
        print(f"      Fr araligi (tum enlemler): {np.nanmin(r):.2f} - {np.nanmax(r):.2f}")
        print(f"      Fr > 1 olan hucre: {int(np.nansum(r > 1))} / {int(np.sum(~np.isnan(r)))}")
        L42 = int(np.argmin(np.abs(np.array([la for _, la, _ in idx]) - 42.0)))
        s42 = r[:, L42]
        t9 = [i for i, t in enumerate(times[:-1]) if t[:10] in ("2021-08-09", "2021-08-10")]
        t11 = [i for i, t in enumerate(times[:-1])
               if t[:10] == "2021-08-11" and 6 <= int(t[11:13]) <= 14]
        print(f"      42.0N: 9-10 Agu ortalamasi {np.nanmean(s42[t9]):.2f}  "
              f"(makale: ~0.2)")
        print(f"      42.0N: 11 Agu 06-14 UTC araligi "
              f"{np.nanmin(s42[t11]):.2f}-{np.nanmax(s42[t11]):.2f}  (makale: 0.5-0.7)")

    json.dump(dict(times=times[:-1], lats=[la for _, la, _ in idx],
                   land=[l for _, _, l in idx], hourly=hourly.tolist(),
                   fr={k: np.where(np.isnan(v[:len(times) - 1]), None,
                                   v[:len(times) - 1]).tolist()
                       for k, v in res.items()},
                   N=np.where(np.isnan(Nfield[:len(times) - 1]), None,
                              Nfield[:len(times) - 1]).tolist(),
                   U=np.where(np.isnan(Ufield[:len(times) - 1]), None,
                              Ufield[:len(times) - 1]).tolist()),
              open(OUT, "w", encoding="utf-8"))
    print(f"\n  kaydedildi -> {OUT}")


if __name__ == "__main__":
    main()
