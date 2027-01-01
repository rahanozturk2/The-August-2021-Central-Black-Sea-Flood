# -*- coding: utf-8 -*-
"""
53_idealized_extract.py -- idealized 2-D runs (dry, moist, moist with the latent
heating switched off): wrfout files -> data/processed/idealized_agnesi_moist_dry.nc

Usage: python 53_idealized_extract.py <folder with dry/, moist/, moist_heating_off/>
Every subfolder must contain the WRF output as wrfout.nc. The runs take 5-10 min
each with the inputs in model/idealized_2d/.
"""
import os
import sys

import numpy as np
from netCDF4 import Dataset

from paths import DATA

G = 9.81
HYD = ("QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")
RUNS = ("dry", "moist", "moist_heating_off")


def read(path):
    n = Dataset(path)
    g = lambda v: np.asarray(n[v][:, ..., 0, :], float)
    u = np.asarray(n["U"][:, :, 0, :], float)
    zs = (g("PH") + g("PHB")) / G
    w = g("W")
    o = dict(z=.5 * (zs[:, 1:] + zs[:, :-1]), w=.5 * (w[:, 1:] + w[:, :-1]),
             u=.5 * (u[..., 1:] + u[..., :-1]), theta=g("T") + 300., hgt=g("HGT")[0])
    if "QRAIN" in n.variables:
        o.update(qv=g("QVAPOR") * 1e3, qhyd=sum(g(v) for v in HYD) * 1e3, rain=g("RAINNC"))
    n.close()
    return o


def main(src):
    runs = {r: read(os.path.join(src, r, "wrfout.nc")) for r in RUNS}
    h = runs["dry"]["hgt"]
    nt, nz, nx = runs["dry"]["w"].shape
    n = Dataset(os.path.join(DATA, "idealized_agnesi_moist_dry.nc"), "w")
    n.title = ("Idealized two-dimensional WRF simulations (em_hill2d_x, WRF 4.6.1) over an Agnesi "
               "hill: dry, moist and moist with the latent heating switched off")
    n.comment = ("Every 10 min for 24 h. Mass-level fields; w is averaged from the two neighbouring full "
                 "levels and u from the two neighbouring x-staggered points. The flow enters from negative x.")
    for a, b in (("time", nt), ("level", nz), ("x", nx)):
        n.createDimension(a, b)

    def put(g, name, dim, data, unit, long_name, dig=None):
        kw = dict(least_significant_digit=dig) if dig else {}
        v = g.createVariable(name, "f4", dim, zlib=True, complevel=9, shuffle=True, **kw)
        v.units, v.long_name = unit, long_name
        v[:] = data

    put(n, "time", ("time",), np.arange(nt) * 10 / 60, "h", "time since the start of the simulation")
    put(n, "x", ("x",), np.arange(nx) - int(h.argmax()), "km", "distance from the crest (negative upstream)")
    put(n, "terrain", ("x",), h, "m", "terrain height")
    D = ("time", "level", "x")
    for r, o in runs.items():
        g = n.createGroup(r)
        put(g, "z", D, o["z"], "m", "height of the mass levels", 1)
        put(g, "w", D, o["w"], "m s-1", "vertical velocity", 3)
        put(g, "u", D, o["u"], "m s-1", "cross-barrier wind", 3)
        put(g, "theta", D, o["theta"], "K", "potential temperature", 3)
        if "rain" in o:
            put(g, "qv", D, o["qv"], "g kg-1", "water vapour mixing ratio", 3)
            put(g, "qhyd", D, o["qhyd"], "g kg-1", "cloud and precipitation particles", 4)
            put(g, "rain", ("time", "x"), o["rain"], "mm", "accumulated precipitation", 2)
    n.close()


if __name__ == "__main__":
    main(sys.argv[1])
