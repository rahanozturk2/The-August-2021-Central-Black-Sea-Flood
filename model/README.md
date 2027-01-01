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

The Mountain-OFF static files were produced from `geo_em.d0?.nc` with
`make_mountain_off_terrain.py`:

1. D01: the land between 40.00–42.25°N and 32.00–36.00°E was set to about 10 m
   and blended linearly with the original terrain over 25 grid points (75 km)
   around this area. With the transition zone, the modified land covers
   39.35–42.10°N and 31.15–36.86°E.
2. D02: the modified terrain was interpolated from D01 (land points only).
3. All water points (LANDMASK = 0) were set to zero elevation. This includes
   inland lakes, also 55 D01 points outside the modified area.

The flat surface has a small random roughness (a few tenths of a metre) that
was not seeded, so the script reproduces the archived files to within 0.4 m but
not exactly. The files in `geo_em_mountain_off/` are the ones used in the run.
The mean land elevation drops from 938 m to 13 m in D02 and from 1054 m to
503 m in D01. The terrain of both domains is also stored in
`../data/processed/wrf_static_d01.nc` and `wrf_static_d02.nc` (variables `HGT`
and `HGT_OFF`) and shown in Fig. S1.

Correction in version 2.0: earlier versions of this file gave 39.09–42.07°N,
31.14–37.07°E, a height of 10–20 m and a Gaussian filter for the transition.
These limits came from the inland lakes of step 3.

## `idealized_2d/`

Idealized two-dimensional simulations (WRF v4.6.1, `em_hill2d_x`): Agnesi hill
with h = 1655 m and a = 5.37 km fitted to the WRF terrain along 34.32°E (Fig. 2).
The three runs use the same hill, grid, wind and temperature; they have no
surface fluxes, radiation, boundary-layer scheme or Coriolis force.

| folder | run | namelist settings |
|---|---|---|
| `dry/` | dry air | `mp_physics = 0`, no water vapour in the sounding |
| `moist/` | moist air, aerosol-aware Thompson scheme | `mp_physics = 28` |
| `moist_heating_off/` | as `moist/`, latent heating of the microphysics switched off | `mp_physics = 28`, `no_mp_heating = 1` |

Every folder contains `namelist.input` and `input_sounding`. The sounding is the
profile of the control run at 42.25°N, 34.32°E on 11 August 2021 at 10:00 UTC.
The first line gives the surface pressure (hPa), potential temperature (K) and
water vapour (g kg⁻¹); the columns are height (m), potential temperature (K),
water vapour (g kg⁻¹), u and v (m s⁻¹). The model x direction is north–south, so
u is the northerly wind component; it reverses above about 8.6 km.

`module_initialize_ideal.F` is the WRF file `dyn_em/module_initialize_ideal.F`
with the hill parameters `hm = 1655.` and `xa = 5.37` (case `hill2d_x`).

The output every 10 min is in `../data/processed/idealized_agnesi_moist_dry.nc`
(written by `analysis/53_idealized_extract.py`, read by `54_idealized_stats.py`
and `fig15_agnesi.py`).

`revision1_dry/` contains the sounding, the namelist and the complete output of
the dry run of the earlier manuscript versions (former Fig. 15, read by
`analysis/20_agnesi.py`). Its sounding uses the magnitude of the meridional wind
at all levels, so the reversal above about 8.6 km is not represented, and a
surface pressure of 1000 hPa.

Correction in version 2.0: earlier versions of this file gave 09:00 UTC and
42.2°N, 34.3°E for the sounding.

## Raw wrfout files

The wrfout files of the six real-case runs (about 85 GB) are archived
separately; see the top-level README.
