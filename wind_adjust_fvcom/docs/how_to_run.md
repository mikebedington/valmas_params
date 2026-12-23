# How to make the deficit files and apply them to a wind file

All commands are run from `wind_adjust_fvcom/`. See
[code_design.md](code_design.md) for what each step does and why.

## 0. Where to run: Olivia, not the laptop

Cost on the new grid (148,877 elements × 4 sample points = 595,508 points),
production bins (0–27.75 m/s in 0.25 m/s steps × 2°; 89 of the 112 speeds lie
between cut-in and cut-out and need PyWake, × 180 directions = 16,020 runs
per scenario). These are measured on one core of this laptop (i7-1165G7) on
22 Dec 2026:

| | present (2025, 5,184 turbines) | future (2050, 19,607 turbines) |
|---|---|---|
| turbine simulation per (speed, dir) | 21 s | ~310 s (Oct 2026 benchmark) |
| flow map per (speed, dir) | 0.59 ms/point → ~350 s | ~2.7 ms/point → ~1,620 s |
| total per (speed, dir) | ~375 s | ~1,930 s |
| memory per worker | ~3 GB | ~9–10 GB |
| **total** | **~1,700 CPU-h** | **~8,600 CPU-h** |
| laptop (4 cores, 14 GB) | 2 workers fit: ~35 days non-stop | 1 worker barely fits in 14 GB: ~1 year |
| Olivia, 36 CPUs per speed task | ~0.5 h per task, ~1,700 core-h | ~2.7 h per task, ~8,700 core-h |

**Use Olivia for both scenarios.** The laptop is fine for the test config,
QC plots and applying the deficits to wind files.

The flow-map cost is linear in the number of points. The new grid has 2.9× as
many elements as the original (50,719), so it costs about 2.5× the original
grid's ~3,800 CPU-h for the future fleet. Restricting the run to elements
near turbines doesn't help: 143,525 of the 148,877 elements are within the
mask's 100 km of a 2050 turbine.

If Olivia bills memory beyond its default per CPU as extra CPU time, the
future run (12 GB per CPU) is charged more than its core-hours. Check the
billing rules before submitting, and adjust `mem_per_cpu` if the logs show
less is used (Slurm reports peak memory with `sacct -j <job> -o JobID,MaxRSS`).

## 1. One-time setup

### Laptop environment

```bash
conda env create -f environment.yml          # creates env "pywake", installs ./pywake/PyWake editable
conda activate pywake
# if the env already exists but points at an old PyWake clone:
pip install --no-deps --no-build-isolation -e pywake/PyWake
```

Outside an activated shell, also set
`PROJ_DATA=$HOME/.local/share/mamba/envs/pywake/share/proj`, or pyproj can't
find its database.

### Container for Olivia

`pywake.sif` (built 24 Sep 2026 from `container.def`) was used for the
October 2026 production runs. The Slurm scripts bind this directory into it
at `/work`, so the image doesn't need rebuilding for code, config or data
changes. Rebuild only if `environment.yml` or PyWake changes (on a machine
with apptainer, e.g. the laptop):

```bash
apptainer build pywake.sif container.def     # needs root or --fakeroot
```

## 2. Quick test on the laptop (optional, ~10–20 min)

`config.yaml` runs the 2025 fleet on a 1 × 0.6° subset of the new grid with
15 speeds × 4 directions:

```bash
systemd-run --user --scope -p MemoryMax=8G python run_make_deficits.py --config config.yaml
python plot_deficits.py --config config.yaml \
    --scenario test outputs/test/deficit_on_grid_masked.nc 2025 --out-dir outputs/test/plots
```

`examples/minimal_test.ipynb` is a faster, 5-turbine walkthrough of the
whole pipeline.

## 3. Production run on Olivia

The two configs differ only in turbine year, output and partial paths, and
Slurm resources:

| config | turbines | outputs | per task |
|---|---|---|---|
| `config_present.yaml` | `Year <= 2025` | `outputs/new_grid/present_deficit{,_masked}.nc` | 36 CPUs × 4 GB, 2 h |
| `config_future.yaml` | all (2050) | `outputs/new_grid/future_deficit{,_masked}.nc` | 36 CPUs × 12 GB, 8 h |

### 3.1 Copy the files to Olivia (laptop)

```bash
cp slurm/local.env.example slurm/local.env    # set OLIVIA and OLIVIA_DIR (gitignored)
slurm/transfer_olivia.sh to
```

This sends the scripts, the three configs, `slurm/`, `data/turbine_locations.csv`,
`data/new_restart_grid.nc` (130 MB) and `pywake.sif` (0.9 GB, skipped if
already there and unchanged).

### 3.2 Set up and check (Olivia login node)

```bash
cd $OLIVIA_DIR
cp slurm/local.env.example slurm/local.env    # set SLURM_ACCOUNT (and SLURM_PARTITION if needed)
source slurm/local.env
mkdir -p logs
# the container runs and finds PyWake, the grid and the turbines:
apptainer exec --bind "$(pwd):/work" --pwd /work pywake.sif python -c \
  "import py_wake, utils; print(py_wake.__version__, utils.model_grid_crs('data/new_restart_grid.nc'))"
```

This should print `2.6.21.dev2+gfb77b24ec +proj=utm +ellps=WGS84 +zone=31`.
Check which partition jobs of up to 36 CPUs and 432 GB should go to (the
small queue). Set `SLURM_PARTITION` in `slurm/local.env` if it isn't the
default.

Optional short test job (the test config, about 20 min):

```bash
sbatch --account="$SLURM_ACCOUNT" ${SLURM_PARTITION:+--partition=$SLURM_PARTITION} \
    --cpus-per-task=4 --mem-per-cpu=4G --time=01:00:00 --output=logs/test_%j.out \
    --wrap 'apptainer exec --bind "$(pwd):/work" --pwd /work pywake.sif python run_make_deficits.py --config config.yaml --workers 4'
```

### 3.3 Submit (Olivia login node)

Present first (cheaper, and it checks everything end to end), then future.
They can also run at the same time, since they use separate partial and
output paths:

```bash
slurm/submit_make_deficits.sh config_present.yaml pywake.sif
slurm/submit_make_deficits.sh config_future.yaml pywake.sif
```

Each call submits a 112-task array, one task per wind speed, plus an
assemble + mask job that runs once every task has succeeded.

### 3.4 Monitor and recover

```bash
squeue --me
tail logs/deficits_<jobid>_<index>.out
sacct -j <array jobid> -o JobID,State,Elapsed,MaxRSS | grep -v COMPLETED
```

- **A task timed out or ran out of memory:** its partial keeps the
  directions already done. Resubmit just those indices (raise
  `--mem-per-cpu` or `--time` if needed), then the assemble job:

  ```bash
  J=$(sbatch --parsable --account="$SLURM_ACCOUNT" --array=41,57 --cpus-per-task=36 \
        --mem-per-cpu=12G --time=08:00:00 slurm/array_make_deficits.sh config_future.yaml pywake.sif)
  sbatch --account="$SLURM_ACCOUNT" --dependency=afterok:$J slurm/assemble_partials.sh config_future.yaml pywake.sif
  ```

  Assembly is resumable, and the assemble job masks only if the masked file
  doesn't exist yet.

- **Assemble log checks:** each speed is reported with its range, and
  partials with missing directions are skipped with a warning. The masked
  file should report around 0.70–1.0 (2050) or 0.79–1.0 (2025) if the new
  grid behaves like the original.

### 3.5 Copy the results back (laptop)

```bash
slurm/transfer_olivia.sh from     # outputs/new_grid/*.nc and Slurm logs (logs_olivia/)
```

Expected sizes, scaled from the original grid: about 0.8 GB per present
file and 1.6 GB per future file. Partials (about 12 GB per scenario) stay on
Olivia; delete them there once the outputs are checked.

## 4. QC the deficit files (laptop)

```bash
python plot_deficits.py --config config_future.yaml \
    --scenario present_2025 outputs/new_grid/present_deficit_masked.nc 2025 \
    --scenario future_2050 outputs/new_grid/future_deficit_masked.nc 2050 \
    --out-dir outputs/new_grid/plots
```

Check that:
- `spd_done` is 1 for all 112 speeds;
- there are no fill values;
- values lie in 0–1, with no wake below 3 m/s or above 25 m/s;
- wakes sit downwind of the farms for each direction;
- nothing crosses Great Britain or reaches far from the farms (the mask
  worked);
- the result is comparable to the original-grid plots in
  `outputs/original_grid/plots/`.

## 5. Apply the deficits to an FVCOM wind file

```bash
python run_apply_deficits.py \
    --deficit outputs/new_grid/future_deficit_masked.nc \
    --wind /path/to/wnd_2019.nc \
    --output /path/to/wnd_2019_future.nc
```

- **Use the `*_masked.nc` file**, and one made on the **same grid** as the
  wind file. The script stops if the element counts differ. Files for the
  original grid are in `outputs/original_grid/`; the masked ones there are
  the files handed over in October 2026.
- The wind file needs `uwind_speed(time, nele)` and `vwind_speed(time, nele)`
  along the model's x/y axes (the usual FVCOM forcing). Use `--u-var/--v-var`
  for other names. Other wind variables (`U10/V10` on nodes, wind stress) are
  **not** changed; the script lists any it finds. If the model run uses them,
  they need the same treatment.
- The output is a copy of the input with the two variables reduced and a
  line added to `history`. Direction is unchanged, and speed is scaled by
  the deficit for the nearest 2° bin, interpolated between 0.25 m/s bins.
  The rotation from geographic north to the deficit's grid north is taken
  from the file's `dir_offset`.
- Memory stays around 3 GB whatever the file length (blocks of 20,000
  elements × 744 time steps; reduce with `--ele-block/--time-block`). A
  year of hourly winds on the new grid takes about 10 minutes, scaled from
  a test on the original grid.
- To check a result, compare `hypot(u, v)` between input and output for a
  few times: the ratio should be 1 away from farms and match the deficit maps
  downwind.

For the person adjusting their own wind files, send them:
- the masked deficit file(s);
- `run_apply_deficits.py` and `utils.py`;
- this section.

The scripts need only `numpy`, `netCDF4`, `pandas`, `pyyaml` and `pyproj`;
PyWake is not needed to apply the deficits.
