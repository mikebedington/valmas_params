# Decision log

One entry per decision: what, why, alternatives, what it affects, what would
make us revisit it. Earlier decisions (Sept–Oct 2026) are summarised from
the original `continue.md`.

## 2026-10-07 Compute deficits directly on the FVCOM elements
- **What:** evaluate PyWake's flow map at 4 points per FVCOM element, in the
  grid's own projection, instead of on a tiled 500 m UTM grid that is then
  interpolated.
- **Why:** with a 2 km tile overlap, wakes (tens to hundreds of km long) were
  cut off at the tile edges, and interpolation added a step and its error.
- **Alternatives:** larger tile overlaps (cost grows quickly); 1 point per
  element (cheaper, but misses narrow wakes).
- **Affects:** cost scales with the number of elements; on the new grid it's
  2.9× the original.
- **Revisit if:** the grid gets much finer near the farms.

## 2026-10-07 No blockage
- **What:** `model.blockage: null`.
- **Why:** blockage adds at most about 0.4–0.65% upwind of a large farm, but
  needs about 60–70 GB for the 2050 fleet.
- **Revisit if:** upstream slow-down matters for the ocean response.

## 2026-10-08 Mask far-field and over-land wakes
- **What:** keep wakes within 75 km of an upwind turbine, taper to 0 at
  100 km, and drop them after 10 km of land.
- **Why:** PyWake has no land and its Gaussian wakes never decay. Raw 2050
  wakes crossed Great Britain (~1.2% in the Irish Sea) and reached ~2% at
  200–400 km.
- **Revisit if:** there's observational or LES evidence for wake recovery
  distances. Re-masking takes minutes and needs no PyWake run.

## 2026-12-22 wind_adjust_fvcom is the single home of the code
- **What:** the current pipeline, copied from `wind_adjust/olivia_run`, now
  lives here together with the data and outputs. `wind_adjust` and
  `Work_repo/.../wind_adjust` were renamed `*_toarchive`.
- **Why:** before this, `wind_adjust_fvcom` held only outputs plus older
  copies of `utils.py`/`run_apply_deficits.py`, without `dir_offset`
  handling. The current code was in `wind_adjust/olivia_run`.
- **Affects:** the `pywake` conda env's editable PyWake install was repointed
  to `wind_adjust_fvcom/pywake/PyWake`.

## 2026-12-22 New grid production configs
- **What:** `config_present.yaml` (Year ≤ 2025) and `config_future.yaml`
  (all turbines, the 2050 build-out) on `data/new_restart_grid.nc`. The
  settings are otherwise those of the October run: 0.25 m/s × 2° bins,
  0–27.75 m/s, 4 points per element, no blockage, same mask, `crs: model`.
- **Why:** same method as the deficits already handed over, so the only
  difference is the grid. The new grid is UTM 31N (the original was UTM
  30N); with `crs: model`, PyWake runs in UTM 31N and `dir_offset` is 0.
- **Revisit if:** the scenarios change (e.g. 2030/2040 intermediate years:
  set `turbines.year` and use new partial and output paths).

## 2026-12-22 Run the new-grid deficits on Olivia
- **What:** both scenarios on Olivia: Slurm array of 112 speed tasks, 36 CPUs
  each; 4 GB/CPU and 2 h for present, 12 GB/CPU and 8 h for future.
- **Why:** measured cost on the new grid is about 1,700 (present) +
  8,600 (future) CPU-h, i.e. weeks to a year on the 4-core, 14 GB laptop. The
  future fleet also needs about 10 GB per worker.
- **Alternatives:** compute only elements near turbines (saves under 4% for
  2050, since 96% of elements are within 100 km of a turbine); coarser bins
  (would change the method from the files already delivered).
- **Revisit if:** Olivia's memory billing makes 12 GB/CPU expensive. Check
  `sacct` MaxRSS on the first tasks and trim `mem_per_cpu`.

## 2026-12-22 Apply deficits in blocks
- **What:** `run_apply_deficits.py` takes command-line arguments and
  processes elements × time steps in blocks, writing into a copy of the wind
  file.
- **Why:** on the new grid the deficit array alone is about 6 GB and a year
  of hourly u/v about 10 GB, so reading everything at once (the old script)
  doesn't fit in 14 GB. The results match the old function to float32
  rounding, tested on the original grid.
