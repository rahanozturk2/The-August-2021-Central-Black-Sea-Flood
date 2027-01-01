# -*- coding: utf-8 -*-
"""
55_windward_ascent.py -- hourly maximum ascent over the windward slope and lee-side
subsidence of the control run along 34.32E (Section 4.4) -> windward_ascent.json

Same definition as for the idealized runs: 1-14 km upstream of the ridge crest
(41.7425N), below 15 km; intensification phase, 10 Aug 12 - 11 Aug 15 UTC.
Needs the raw WRF output (see paths.py).
"""
import json
import os
from glob import glob

import numpy as np
from netCDF4 import Dataset

from paths import CAL, DATA

CREST, LON, G = 41.7425, 34.32, 9.81


def main(run="era5_micro28new_sstoff"):
    rows = []
    for f in sorted(glob(os.path.join(CAL, run, "wrfout_d02*"))):
        n = Dataset(f)
        for k, c in enumerate(n["Times"][:]):
            t = "".join(c.astype(str))
            if not "2021-08-10_12" <= t[:13] <= "2021-08-11_15":
                continue
            la, lo = np.asarray(n["XLAT"][k]), np.asarray(n["XLONG"][k])
            i = int(np.abs(lo[la.shape[0] // 2] - LON).argmin())
            d = (la[:, i] - CREST) * 111.19
            a, b = np.where(np.abs(d) < 15)[0][[0, -1]]
            d = d[a:b + 1]
            w = np.asarray(n["W"][k, :, a:b + 1, i], float)
            zs = (np.asarray(n["PH"][k, :, a:b + 1, i], float) + np.asarray(n["PHB"][k, :, a:b + 1, i], float)) / G
            w, z = .5 * (w[1:] + w[:-1]), .5 * (zs[1:] + zs[:-1])
            w = np.where(z < 15000, w, 0)
            u, l = (d >= .5) & (d <= 14.5), (d < -.5)
            p = np.unravel_index(w[:, u].argmax(), w[:, u].shape)
            q = np.unravel_index(w[:, l].argmin(), w[:, l].shape)
            rows.append(dict(time=t, ascent=round(float(w[:, u][p]), 2), ascent_km_upstream=round(float(d[u][p[1]]), 1),
                             subsidence=round(float(w[:, l][q]), 2), subsidence_km_downstream=round(float(-d[l][q[1]]), 1),
                             subsidence_z_km=round(float(z[:, l][q]) / 1e3, 2)))
        n.close()
    s = dict(n=len(rows), ascent_median=float(np.median([r["ascent"] for r in rows])),
             ascent_max=max(r["ascent"] for r in rows), subsidence_median=float(np.median([r["subsidence"] for r in rows])))
    print(s, max(rows, key=lambda r: r["ascent"])["time"])
    json.dump(dict(summary=s, hours=rows), open(os.path.join(DATA, "windward_ascent.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
