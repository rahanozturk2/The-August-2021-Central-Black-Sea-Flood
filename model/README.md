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

Idealized two-dimensional dry simulation (WRF v4.6.1, `em_hill2d_x`): Agnesi
hill with h = 1655 m and a = 5.37 km fitted to the WRF terrain along 34.32°E
(Fig. 2).

| file | content |
|---|---|
| `input_sounding` | profile of the control run at 42.25°N, 34.32°E on 11 August 2021 at 10:00 UTC: height (m), potential temperature (K), water vapour (0), u, v (m s⁻¹). The model x direction is north–south, so u is the magnitude of the meridional wind; the reversal of this wind above about 8.6 km in the control run is therefore not represented |
| `namelist.input` | namelist of the run |
| `module_initialize_ideal.F` | WRF file `dyn_em/module_initialize_ideal.F` with the hill parameters `hm = 1655.` and `xa = 5.37` (case `hill2d_x`) |
| `wrfout_d01_0001` | complete output, read by `analysis/20_agnesi.py` (Fig. 15) |

Correction in version 2.0: earlier versions of this file gave 09:00 UTC and
42.2°N, 34.3°E for the sounding.

## Raw wrfout files

The wrfout files of the six real-case runs (about 85 GB) are archived
separately; see the top-level README.
