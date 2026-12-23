# Wind deficits for FVCOM atmospheric forcing

Computes how much offshore wind turbines slow the wind downstream of them
(PyWake wakes), as `deficit(nele, spd, dir)`, the wind speed as a fraction of
freestream, on each FVCOM element for every wind speed and direction bin. It
then applies these deficits to FVCOM wind forcing files.

- **How to run it** (laptop test, Olivia production run, applying to a wind
  file): [docs/how_to_run.md](docs/how_to_run.md)
- **How it works**, design choices and assumptions:
  [docs/code_design.md](docs/code_design.md)
- **Decisions** with dates and reasons: [docs/decision_log.md](docs/decision_log.md)
- **Status** and next steps: [progress.md](progress.md)

Quick reference:

```bash
# production, on Olivia (see docs/how_to_run.md section 3)
slurm/submit_make_deficits.sh config_present.yaml pywake.sif
slurm/submit_make_deficits.sh config_future.yaml pywake.sif
# apply to a wind file (laptop)
python run_apply_deficits.py --deficit outputs/new_grid/future_deficit_masked.nc \
    --wind wnd.nc --output wnd_future.nc
```

This folder is self-contained. The older copies of the code, in
`../wind_adjust_toarchive/` and `Work_repo/Parameterisations/wind_adjust_toarchive/`,
are no longer needed.
