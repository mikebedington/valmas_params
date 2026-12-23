#!/bin/bash
# ──────────────────────────────────────────────────────────────
# rsync the files the deficit run needs to Olivia, or fetch the results back.
# Run on the laptop, from wind_adjust_fvcom/. Nothing here is run
# automatically; you run it yourself.
#
#   OLIVIA=<user>@<olivia login host>  OLIVIA_DIR=<project/work dir on Olivia> \
#       slurm/transfer_olivia.sh to       # code, configs, grid, turbines (+ container)
#   ... slurm/transfer_olivia.sh from     # outputs/new_grid/*.nc and logs back
#
# OLIVIA and OLIVIA_DIR can also go in slurm/local.env (gitignored).
# ──────────────────────────────────────────────────────────────
set -euo pipefail
cd "$(dirname "$0")/.."
[[ -f slurm/local.env ]] && source slurm/local.env
: "${OLIVIA:?Set OLIVIA=<user>@<olivia login host>}"
: "${OLIVIA_DIR:?Set OLIVIA_DIR=<directory on Olivia>}"

case "${1:-}" in
  to)
    # -R keeps the relative paths (data/, slurm/) under OLIVIA_DIR.
    rsync -avR --progress \
        run_make_deficits.py run_assemble_partials.py run_mask_deficits.py \
        run_apply_deficits.py utils.py plot_deficits.py \
        config.yaml config_present.yaml config_future.yaml \
        slurm/array_make_deficits.sh slurm/assemble_partials.sh slurm/submit_make_deficits.sh \
        slurm/local.env.example \
        definitions/dtu10.csv definitions/turbine_defs.py \
        data/turbine_locations.csv data/new_restart_grid.nc \
        "$OLIVIA:$OLIVIA_DIR/"
    # The container (~0.9 GB) only needs sending once; rsync skips it if unchanged.
    rsync -av --progress pywake.sif "$OLIVIA:$OLIVIA_DIR/"
    ;;
  from)
    mkdir -p outputs/new_grid logs_olivia
    rsync -av --progress "$OLIVIA:$OLIVIA_DIR/outputs/new_grid/" outputs/new_grid/
    rsync -av "$OLIVIA:$OLIVIA_DIR/logs/" logs_olivia/
    ;;
  *)
    echo "Usage: slurm/transfer_olivia.sh to|from"; exit 1 ;;
esac
