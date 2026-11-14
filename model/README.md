# Model set-up files

## `namelists/`

`namelist.input.MP28_control` is the namelist of the control run (aerosol-aware
Thompson microphysics, `mp_physics = 28`, `sst_update = 0`). The MP6, MP8 and
MP10 namelists differ from it only in `mp_physics` (MP8 also lacks the
`wif_input_opt` / `num_wif_levels` / `use_aero_icbc` entries that MP28 needs);
the MP9 run used `mp_physics = 9` with everything else identical. The
Mountain-OFF run used the control namelist with the modified static file
described below.

The namelist files of the MP9 and Mountain-OFF runs were not kept with their
output. `namelist.input.MP9` and `namelist.input.MP28_mountain_off` were
therefore reconstructed: the first is the MP8 namelist with `mp_physics = 9`,
the second is identical to the control namelist. The settings stored in the
global attributes of the wrfout files of the two runs (physics options,
diffusion, damping, time step, nesting) agree with these reconstructions.

Key settings: WRF v4.4.1; D01 3 km 199×181 (staggered), D02 1 km 298×298,
45 levels, p_top 50 hPa; time step 15 s; ERA5 boundaries every 6 h;
`physics_suite = 'CONUS'` with `cu_physics = 0` on both domains; YSU PBL,
MM5 surface layer, Noah LSM, RRTM longwave, Dudhia shortwave;
hourly output on D02 (`history_interval = 180, 60`).

## `geo_em/` and `geo_em_mountain_off/`

`geo_em/`: WPS static files of the two domains with the control terrain.
`geo_em_mountain_off/`: the same files with the flattened terrain used in the
Mountain-OFF experiment.

Correction in revision 1: in the first version of this repository,
`geo_em/` contained the Mountain-OFF files by mistake. They now contain the
control terrain, and the Mountain-OFF files are in `geo_em_mountain_off/`.

## Mountain-OFF terrain

The Mountain-OFF static file was produced from `geo_em.d0?.nc` with a Python
pre-processing step: inside the box 39.09–42.07°N, 31.14–37.07°E the terrain
was lowered to a base of 10–20 m, a Gaussian kernel (σ = 3 grid points, 25-point
buffer) was applied at the edge of the box, and all water points
(LANDMASK = 0) were set to zero elevation. The resulting terrain of both
domains is stored, next to the control terrain, in
`../data/processed/wrf_static_d01.nc` and `wrf_static_d02.nc` (variables `HGT`
and `HGT_OFF`) and shown in Fig. S1. The box flattens 37.6 % of D01 and 59.6 %
of D02; the mean land elevation of D02 drops from 938 m to 13 m.

## `idealized_2d/wrfout_d01_0001`

Complete output of the idealized two-dimensional dry simulation (WRF v4.6.1,
`em_hill2d_x` configuration): Agnesi hill with h = 1655 m and a = 5.37 km
fitted to the WRF terrain along 34.32°E (Fig. 2), initialized with the
upstream sounding of the control run at 42.2°N, 34.3°E on 11 August 2021
09:00 UTC. Fig. 14 and `analysis/20_agnesi.py` read this file.

## Raw wrfout files

The wrfout files of the six real-case runs (about 85 GB) are archived
separately; see the top-level README.
