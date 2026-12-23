#!/bin/bash
# ──────────────────────────────────────────────────────────────
# Slurm array job - one task per wind speed division. Each task computes the
# deficit for a single wind speed across all direction divisions (parallelised
# internally over --cpus-per-task worker processes) and writes a partial file
# under paths.partial_dir.
#
# Do NOT submit this script directly. Use submit_make_deficits.sh instead,
# which sizes --array to match the number of speed divisions in config.yaml
# and chains the assemble job after it.
#
# Resources: submit_make_deficits.sh passes --cpus-per-task, --mem-per-cpu
# and --time from the config's slurm: section (and --account); the values
# below are only fallbacks. Measured on one laptop core, new grid (148,877
# elements, 4 points each), no blockage, per (speed, direction):
#   - 2050 fleet (19,607 turbines): ~310 s turbine simulation + ~1,620 s flow
#     map = ~1,930 s, ~9-10 GB per worker;
#   - 2025 fleet (5,184 turbines): ~21 s + ~350 s = ~375 s, ~3 GB per worker.
#   Speeds with no turbine thrust (below cut-in/above cut-out) take seconds.
#   --cpus-per-task is passed through as --workers and parallelises the
#   direction loop; 36 divides the 180 directions into 5 even rounds.
# Partials are resumable: if a task hits its time limit, resubmit the same
# index and it carries on from the directions already written.
# ──────────────────────────────────────────────────────────────
#SBATCH --job-name=make_deficits
#SBATCH --output=logs/deficits_%A_%a.out
#SBATCH --error=logs/deficits_%A_%a.err
#SBATCH --time=08:00:00
#SBATCH --mem-per-cpu=12G
#SBATCH --cpus-per-task=36

CONFIG=${1:?Usage: sbatch array_make_deficits.sh <config.yaml> <container.sif>}
SIF=${2:?Usage: sbatch array_make_deficits.sh <config.yaml> <container.sif>}

[[ -f "$CONFIG" ]] || { echo "Config not found: $CONFIG"; exit 1; }
[[ -f "$SIF"    ]] || { echo "SIF not found: $SIF";       exit 1; }

mkdir -p logs

# Apptainer is normally on the PATH on Olivia; if not, load its module here.
command -v apptainer >/dev/null || { echo "apptainer not found - load its module in this script"; exit 1; }

echo "Task $SLURM_ARRAY_TASK_ID / config: $CONFIG / sif: $SIF"

# Bind the project directory (config.yaml, data/, definitions/, scripts) to
# /work so the container always runs the current code/data on scratch,
# rather than whatever was baked into the image at build time.
apptainer exec --bind "$(pwd):/work" --pwd /work "$SIF" \
    python run_make_deficits.py \
        --config "$CONFIG" \
        --speed-index "$SLURM_ARRAY_TASK_ID" \
        --workers "$SLURM_CPUS_PER_TASK"
