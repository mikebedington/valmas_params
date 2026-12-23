# Wind deficits for FVCOM: code components, design choices and assumptions

What the code does, how it is put together, and the choices and assumptions
behind it. For how to run it see [how_to_run.md](how_to_run.md); for dated
decisions see [decision_log.md](decision_log.md).

## Purpose

Offshore wind farms slow the wind downstream of them (their wakes). FVCOM's
atmospheric forcing (`uwind_speed`/`vwind_speed` on the model elements) comes
from an atmospheric model or reanalysis that doesn't include the North Sea's
present or future wind farms. This code:

1. uses PyWake to compute, for every wind speed and direction bin, the wind
   speed at 10 m on each FVCOM element as a fraction of the undisturbed
   (freestream) wind, the **deficit**: 1 = no effect, 0.8 = 20% slower;
2. stores this lookup table, `deficit(nele, spd, dir)`, in a netCDF file
   (the **deficit file**) for each turbine scenario (present 2025 and future
   2050);
3. applies it to an existing FVCOM wind forcing file. For each time and
   element, the code looks up the deficit for that element's wind speed and
   direction, then scales u and v by it.

The deficit file is a lookup table, independent of any particular year of
forcing. It's made once per grid and turbine scenario, and can be applied to
any wind file on the same grid.

## Layout

```
wind_adjust_fvcom/
  config.yaml              small laptop test (subset of elements, coarse bins, 2025 fleet)
  config_present.yaml      production: new grid, turbines built by 2025
  config_future.yaml       production: new grid, all turbines (2050 build-out)
  run_make_deficits.py     step 1  PyWake -> one partial file per wind speed
  run_assemble_partials.py step 2  partials -> deficit(nele, spd, dir)
  run_mask_deficits.py     step 3  remove far-field and over-land wakes
  run_apply_deficits.py    step 4  scale a wind forcing file by the deficits
  utils.py                 shared functions (config, turbines, grid points, CRS, file I/O, applying)
  plot_deficits.py         QC plots of deficit files
  plot_turbine_curves.py   Ct/power curves of the turbine types in use
  container.def            Apptainer image (conda env + PyWake) for the HPC
  environment.yml          conda environment `pywake`
  slurm/                   Olivia job scripts and local.env.example (account; local.env is gitignored)
  data/
    turbine_locations.csv          turbines: position, year, capacity, rotor diameter
    new_restart_grid.nc            current FVCOM grid (148,877 elements, UTM 31N)
    original_restart_grid.nc       previous grid (50,719 elements, UTM 30N)
    old_turbine_locations/         earlier turbine list without rotor diameters
  definitions/             reference turbine curves (only for turbines.definition: capacity_classes)
  pywake/PyWake            vendored PyWake clone (installed editable into the env and the container)
  pywake.sif               built container image (gitignored)
  examples/                5-turbine end-to-end notebook (minimal_test.ipynb)
  partials/<scenario>/     per-speed partial files (generated, gitignored)
  outputs/new_grid/        deficit files on the new grid (generated)
  outputs/original_grid/   deficit files, plots and config of the October 2026 run on the original grid
  docs/                    this file, how_to_run.md, decision_log.md
```

## Components

### `utils.py`

- **Configuration**: `load_config()` plus defaults for the `points:`,
  `model:`, `mask:` and `turbines:` sections (`get_*_config()`).
- **Turbines**: `load_turbines()` reads `turbine_locations.csv`, keeps
  `Year <= turbines.year`, and cleans the data with a printed warning for each
  fix. Turbines at exactly the same position (87 positions) are reduced to
  the largest one. Rotor diameters implying a specific power above
  `max_specific_power` (e.g. 101 turbines listed as 14 MW / 111 m) are
  replaced with the commonest diameter for that capacity.
- **Grid points**: `load_model_points()` reads element centres (`lonc/latc`)
  and connectivity (`nv`). It makes `samples_per_element` points per element:
  1 = the centroid, 4 = centroids of the four midpoint sub-triangles. It then
  projects them into the CRS PyWake runs in.
- **Projections**: `model_grid_crs()` reads the grid's
  `CoordinateProjection`. `north_rotation()` gives the angle between two
  CRSs' grid norths at given points; it's stored as `dir_offset`.
- **Partial files**: `init_partial()`, `get_pending_dir_indices()` and
  `write_partial_direction()` let a speed's run be resumed direction by
  direction. Partials record every setting that changes the result, and
  mixing partials made with different settings is refused.
- **Applying**: `read_deficit_info()` and `reduce_winds()` do the lookup and
  scaling for a block of elements and times. `apply_grid_deficits()` is the
  same for whole in-memory arrays.

### `run_make_deficits.py` (step 1)

For each wind speed (one Slurm array task per speed on the HPC):

1. builds the turbine fleet. With `turbines.definition: generic`, there's one
   PyWake `GenericWindTurbine` per unique (capacity, rotor diameter) pair:
   25 types in 2025, about 33 in 2050. Power and Ct come from capacity,
   diameter, `max_cp` = 0.49 and `constant_ct` = 0.8, with cut-in 3 m/s and
   cut-out 25 m/s. Hub height is D/2 + 30 m;
2. builds the wind farm model: `PropagateDownwind` with
   `NiayifarGaussianDeficit` wakes, `STF2017TurbulenceModel` added turbulence
   and linear wake superposition. The site is PyWake's `Hornsrev1Site`: a
   uniform ambient turbulence intensity of 0.1 and no wind shear (only its
   TI is used, since every speed and direction is run explicitly). With
   `model.blockage` set it uses `All2AllIterative` plus a blockage model
   instead;
3. for each direction (parallel over `--workers` processes), simulates the
   farm and evaluates the flow map at the sample points at 10 m. It writes
   `WS_eff / ws`, averaged over each element's points, to the partial file;
4. writes `deficit = 1` straight away for speeds at which no turbine has
   thrust (below cut-in, above cut-out), without running PyWake.

Without `--speed-index` it runs every speed in turn and then does steps 2–3
itself.

### `run_assemble_partials.py` (step 2)

Checks the partials are consistent, then writes `deficit(nele, spd, dir)`
packed as int16 (`scale_factor` = 2^-15, `add_offset` = 1, so 1 is exact and
the rounding error is at most 1.5e-5), zlib-compressed. Alongside it go
`dir_offset(nele)`, `lonc/latc/xc/yc` and `spd_done(spd)`. It's resumable,
and skips partials with uncomputed directions (with a warning).

### `run_mask_deficits.py` (step 3)

Removes wakes that PyWake carries further than is plausible: it has no land,
and Gaussian wakes never decay to zero. For each element and direction bin it
searches upwind, in a cone of half-width 2 km + 0.15 × distance, for the
nearest turbine:

- the wake is kept in full up to 75 km from that turbine, then tapered
  linearly to zero at 100 km;
- it's removed if there's no turbine in range, or if the upwind line crosses
  more than 10 km of land in a row. Land is anything outside the FVCOM mesh,
  rasterised at 1 km.

The result is `deficit = 1 − mask_factor × (1 − raw deficit)`, written to a
new file; the raw file is kept. **The masked file is the one to apply.**

### `run_apply_deficits.py` (step 4)

Copies the wind file. Then, in blocks of elements × times, it:

1. computes each element's wind speed and the direction the wind blows
   *from*, then adds `dir_offset` to put that direction in the deficit's
   convention;
2. picks the nearest direction bin and interpolates the deficit linearly
   between the two neighbouring speed bins (speeds outside the bins use the
   end bins);
3. multiplies u and v by the deficit, so the direction is unchanged.

Only `uwind_speed`/`vwind_speed` (or `--u-var/--v-var`) are changed. Memory
is bounded by the block sizes (about 1 GB at the defaults), not by the grid or
the length of the wind file.

### `plot_deficits.py`

QC maps for 8 directions at selected speeds, a mesh close-up at the densest
turbine cluster, and summaries of the largest reduction and the area affected
for every bin. If cartopy is installed it also draws a presentation map.

## Design choices

- **Compute on the FVCOM elements directly**, not on a regular grid that is
  then interpolated. An earlier version used a 500 m UTM grid computed in
  tiles with a 2 km overlap. Wakes reach tens to hundreds of km, so the tile
  edges cut them off. Computing at the elements is exact and cheaper.
- **4 sample points per element, averaged.** Elements near the farms are
  several km across, so a single centroid can land in or miss a narrow wake.
  This costs about 4× the flow map time of 1 point.
- **PyWake runs in the model grid's own projection** (`points.crs: model`), so
  direction bins line up with the model's x/y axes. FVCOM applies u/v along
  those axes in a Cartesian run. `dir_offset(nele)` in the output records
  any rotation, and the apply step uses it, so any CRS still gives correct
  results. The new grid is UTM 31N and the original was UTM 30N; the code
  reads this from the grid file.
- **A lookup table over (speed, direction) bins**, not a run for every
  forcing time step. One table serves any forcing period. Bins of 0.25 m/s
  over 0–27.75 m/s (112 speeds) and 2° (180 directions), with linear speed
  interpolation and nearest direction.
- **One partial file per speed, written direction by direction.** This
  matches a Slurm array (one task per speed). A task that hits its wall time
  can be resubmitted and carries on, and partials made with different
  settings are refused rather than mixed.
- **Generic turbines per (capacity, diameter)** rather than three reference
  turbines chosen by capacity. These were checked against real turbines (V80,
  SWT-2.3, V112, NEG-Micon 2.75, DTU 10MW, IEA 15/22MW): within 0.01–0.04 RMS
  in Ct. The old `capacity_classes` option is kept for comparison.
- **No blockage by default.** Blockage adds at most about 0.4–0.65% just
  upwind of a large farm, and about 0.1% 10 km out. `All2AllIterative`'s
  memory grows with the square of the number of turbines: about 60–70 GB
  extrapolated for the 2050 fleet. The option remains (`model.blockage`).
- **Masking as a separate, cheap step** (a few minutes, no PyWake), so its
  limits can be revisited without recomputing the wakes.
- **int16 packing** keeps the files manageable. On the new grid the unpacked
  array would be 148,877 × 112 × 180 floats, about 12 GB.
- **Apptainer container on the HPC**, as there's no Python environment on
  the compute nodes. The Slurm scripts bind the working directory into the
  container, so the image only needs rebuilding when `environment.yml`
  changes.
- **Blocked application**, so a wind file of any length on the 148,877-element
  grid can be processed on a laptop. The whole deficit array is about 6 GB.

## Assumptions

- **Deficit at 10 m.** FVCOM's forcing wind is 10 m wind, so deficits are
  evaluated at `points.height` = 10 m, well below hub height. With no shear
  in the site, the freestream is the same at all heights and the deficit is
  the wake's reduction at 10 m. The 10 m deficit is sensitive to hub height:
  ±20 m changes the peak by about −30% / +40%.
- **Hub height = D/2 + 30 m** (the data has no hub heights). This matches
  the DTU 10MW, IEA 15MW and 22MW and the V80.
- **Floating and fixed turbines are treated the same.**
- **The deficit depends only on speed and direction.** Atmospheric stability,
  time-varying turbulence and turbine availability are ignored. Ambient TI is
  a constant 0.1, and every turbine runs on its power/thrust curve at the
  freestream speed.
- **The same deficit scales the whole wind vector.** Wakes slow the wind;
  they don't turn it.
- **Turbine scenarios**: "present" = `Year <= 2025` (5,273 rows, 5,184
  positions after de-duplication); "future" = every turbine, i.e. the 2050
  build-out (19,696 rows, 19,607 positions). Future years in the data are
  planned dates.
- **North Sea only.** The turbine data covers 51.1–61.4 N, 4.5 W–8.2 E. Irish
  Sea, Channel and Celtic Sea farms are not included.
- **Mask limits** (100 km with a 25 km taper; 10 km of land) are a judgement,
  not calibrated against observations.

## Known limitations

These come from QC of the October 2026 runs on the original grid. They
should be checked again on the new grid.

- **Transition bins at cut-in (3.0 m/s) and cut-out (25.0 m/s).** Only some
  turbines are generating, so wakes are partial and vary irregularly with
  direction. Speed interpolation gives winds within 0.25 m/s of these a ramp.
- **Future can have less wake than present near cut-in.** At 3–4 m/s new
  upwind farms can slow the inflow to existing turbines below cut-in. From
  6 m/s up the present/future differences are under 0.3%.
- **Near-field sampling noise.** The largest reduction anywhere jumps by up
  to 2–3.6 percentage points between neighbouring direction bins at
  3.25–4 m/s, because the steep near wake falls differently on the 4 sample
  points. The total wake area changes smoothly.
- **Masking works per (element, direction) as a whole.** Where a turbine is
  close upwind, more distant contributions to the same element are kept too.
  The land check follows the straight upwind line from the element.

## Output file format

- `deficit(nele, spd, dir)`: wind speed as a fraction of freestream; `dir`
  is where the wind blows *from*, clockwise from the grid north of the
  `deficit_crs` attribute.
- `dir_offset(nele)`: degrees from the model grid's north to the deficit
  CRS's north (0 when PyWake ran in the model's projection).
- `lonc`, `latc`, `xc`, `yc`: element positions from the grid file.
- `spd_done(spd)`: 1 where a speed has been written.
- `mask_factor(nele, dir)` (masked files only), and `mask_*` attributes.
- Attributes: turbine year and definition, CRS, height, samples per element,
  blockage.

## Inputs and provenance

| Input | Source | Notes |
|---|---|---|
| `data/turbine_locations.csv` | project turbine database (`Source` column per row), with per-turbine rotor diameters | 19,696 rows, years 2002–2050 |
| `data/new_restart_grid.nc` | FVCOM restart file for the new model grid (file dated 22 Dec 2026) | 75,176 nodes, 148,877 elements, 30 sigma layers, UTM 31N |
| `data/original_restart_grid.nc` | FVCOM restart file (`restart_grid.nc`) used for the October 2026 runs | 26,522 nodes, 50,719 elements, UTM 30N |
| `pywake/PyWake` | DTU PyWake, vendored clone | version 2.6.21.dev2+gfb77b24ec |
