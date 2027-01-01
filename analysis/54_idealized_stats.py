# -*- coding: utf-8 -*-
"""
54_idealized_stats.py -- windward ascent and lee-side subsidence of the idealized
2-D runs (Sections 4.4, 5 and 6): idealized_agnesi_moist_dry.nc -> idealized_stats.json

Windward slope: 1-14 km upstream of the crest. Statistics after the first hour
(139 output times, every 10 min), below 15 km.
"""
import json
import os

import numpy as np
from netCDF4 import Dataset

from paths import DATA


def main():
    n = Dataset(os.path.join(DATA, "idealized_agnesi_moist_dry.nc"))
    x, t = np.asarray(n["x"][:]), np.asarray(n["time"][:])
    wind, lee, up = (x >= -14) & (x <= -1), (x >= 1) & (x <= 14), x == -60
    late, early = t > .99, (t > .99) & (t < 3.01)
    out = {}
    for r in ("dry", "moist", "moist_heating_off"):
        g = n[r]
        z, w, u = (np.asarray(g[v][:], float) for v in ("z", "w", "u"))
        w = np.where(z < 15000, w, 0)
        a = w[:, :, wind].max((1, 2))
        s = w[:, :, lee].min((1, 2))
        low = [float(u[k][:, up][z[k][:, up] <= 1655].mean()) for k in range(t.size)]
        k = int(np.where(late)[0][a[late].argmax()])
        i = np.unravel_index(w[k][:, wind].argmax(), w[k][:, wind].shape)
        js = [np.unravel_index(w[q][:, lee].argmin(), w[q][:, lee].shape) for q in np.where(late)[0]]
        o = dict(ascent_median=np.median(a[late]), ascent_max=a[late].max(), ascent_min=a[late].min(),
                 ascent_max_time_h=t[k], ascent_max_x_km=x[wind][i[1]], ascent_max_z_km=z[k][:, wind][i] / 1e3,
                 ascent_median_h1_3=np.median(a[early]), subsidence_median=np.median(s[late]),
                 subsidence_x_median_km=np.median([x[lee][j[1]] for j in js]),
                 upstream_wind_start=low[0], upstream_wind_end=low[-1], upstream_wind_min=min(low))
        if r != "dry":
            q = np.asarray(g["qhyd"][:], float)
            m = late[:, None, None] & (np.abs(x) <= 30)[None, None, :] & (q > .1)
            o["cloud_top_max_km"] = z[m].max() / 1e3
        out[r] = {a_: round(float(b), 3) for a_, b in o.items()}
        print(r, out[r])
    n.close()
    json.dump(out, open(os.path.join(DATA, "idealized_stats.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
