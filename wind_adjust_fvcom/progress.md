# Progress: wind deficits for FVCOM

## Current status and next steps (2026-12-23)

The production deficit files on the new grid (`data/new_restart_grid.nc`,
148,877 elements, UTM 31N) ran on Olivia on 2026-12-22, are back in
`outputs/new_grid/`, and pass QC (plots in `outputs/new_grid/plots/`).

Next:
1. Hand over the `outputs/new_grid/*_masked.nc` files, and test
   `run_apply_deficits.py` on a real forcing file (so far tested only on
   synthetic winds).
2. Merge branch `fvcom-element-deficits` into `master`.
3. Delete the `*_toarchive` folders once nothing more is needed from them.

## Completed

- **2026-12-23**: QC of the new-grid files.
  - Both scenarios: 112/112 speeds, no fill values, no wake below 3 or above
    25 m/s, masked = mask_factor x raw to packing precision.
  - Minimum deficit 0.750 (2025) and 0.676 (2050), against 0.787 and 0.707 on
    the original grid. Probably the finer mesh: the peak elements are ~1 km2
    against 8-18 km2. Area with >1% reduction agrees within 2% (8 and 15 m/s),
    and direction-mean reductions at co-located elements correlate >0.995.
  - `plot_deficits.py`: colour bars flag values above 25%, map axes labelled,
    mesh-zoom margin trimmed. The presentation map needs cartopy, which the
    `pywake` env lacks; the plots were made with the `adventfjord-pylag` env.
- **2026-12-22**
  - Found that the current code was in `wind_adjust/olivia_run`, not
    `wind_adjust_fvcom`, and copied it here (with PyWake, definitions,
    container, Slurm scripts and examples) so this folder is self-contained.
    Repointed the conda env's editable PyWake install here.
  - Renamed `Parameterisations/wind_adjust` (git) and
    `Work_repo/Parameterisations/wind_adjust` to `*_toarchive`.
  - Moved the original-grid outputs, plots and config into
    `outputs/original_grid/`, and the grids into `data/`.
  - Wrote `config_present.yaml` and `config_future.yaml` for the new grid,
    with per-scenario Slurm resources.
  - Benchmarked on the new grid and chose Olivia (see decision log).
  - Adapted the Slurm scripts for Olivia: account from env or
    `slurm/local.env`, `--mem-per-cpu`, resources from the config. Added
    `slurm/transfer_olivia.sh`.
  - Made `run_apply_deficits.py` command-line driven and blocked (bounded
    memory). Verified against the old implementation.
  - Docs: `docs/how_to_run.md`, `docs/code_design.md`, `docs/decision_log.md`.
- **2026-10-08**: production runs on the original grid (present 2025, future
  2050), masked and QC'd; handed over (`outputs/original_grid/`).
- **2026-10-07**: reworked the pipeline to compute directly on FVCOM elements;
  generic turbine types per (capacity, diameter); year filter.

## Ongoing

- None.

## Planned / possible

- Intermediate years (2030/2040): new configs with `turbines.year` and their
  own partial and output paths.
- Compact the masked files with `nccopy -d4` (the masking rewrites in place,
  so they're no smaller than the raw files).
- Revisit the mask limits if there's a better basis for them.

## Working notes

- Conda env: `~/.local/share/mamba/envs/pywake`. Outside an activated shell,
  set `PROJ_DATA=$HOME/.local/share/mamba/envs/pywake/share/proj`.
- `outputs/original_grid/new_deficit_files/*_masked.nc` are byte-identical
  to `outputs/original_grid/*_masked.nc` (about 0.8 GB duplicated), and
  `wind_deficit_corrected.tar.gz` is the hand-over archive of them. Either
  copy could be deleted.
- Laptop disk had 54 GB free on 2026-12-22.
