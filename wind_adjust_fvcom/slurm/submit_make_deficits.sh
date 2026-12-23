#!/bin/bash
# ──────────────────────────────────────────────────────────────
# Submit the full make_deficits pipeline: a Slurm array job (one task per
# wind speed division) followed by an assemble + mask job that combines the
# partial per-speed files into the final deficit netCDF files.
#
# This script just submits the two jobs - it is not itself an sbatch script.
# Run it on the login node from the project directory (the one containing
# the config, data/, run_make_deficits.py, utils.py).
#
# Usage:
#   slurm/submit_make_deficits.sh <config.yaml> <container.sif>
#
# The Slurm account is never written into this repository. Set it in the
# environment, or in slurm/local.env (gitignored, see local.env.example):
#   SLURM_ACCOUNT=nnXXXXk                 (required)
#   SLURM_PARTITION=<partition>           (optional; confirm the name on Olivia)
# Per-task resources come from the config's slurm: section
# (cpus_per_task, mem_per_cpu, time).
# ──────────────────────────────────────────────────────────────
set -euo pipefail

CONFIG=${1:?Usage: submit_make_deficits.sh <config.yaml> <container.sif>}
SIF=${2:?Usage: submit_make_deficits.sh <config.yaml> <container.sif>}

[[ -f "$CONFIG" ]] || { echo "Config not found: $CONFIG"; exit 1; }
[[ -f "$SIF"    ]] || { echo "SIF not found: $SIF";       exit 1; }

HERE=$(cd "$(dirname "$0")" && pwd)
[[ -f "$HERE/local.env" ]] && source "$HERE/local.env"
: "${SLURM_ACCOUNT:?Set SLURM_ACCOUNT (environment or slurm/local.env)}"
PART_ARGS=()
[[ -n "${SLURM_PARTITION:-}" ]] && PART_ARGS=(--partition="$SLURM_PARTITION")

mkdir -p logs

# Number of wind-speed divisions (= array tasks) and the per-task resources,
# read inside the container so they match the numpy/pyyaml of the real job.
read -r N_SPEEDS CPUS MEM_PER_CPU WALLTIME < <(apptainer exec --bind "$(pwd):/work" --pwd /work "$SIF" python3 -c "
import numpy as np, yaml
cfg = yaml.safe_load(open('$CONFIG'))
s = cfg.get('slurm', {})
print(len(np.arange(0, cfg['wind']['max_speed'], cfg['wind']['speed_step'])),
      s.get('cpus_per_task', 8), s.get('mem_per_cpu', '11G'), s.get('time', '12:00:00'))
")

echo "Config $CONFIG: $N_SPEEDS speed(s); per task $CPUS CPUs x $MEM_PER_CPU, $WALLTIME"
ARRAY_JOB=$(sbatch --parsable --account="$SLURM_ACCOUNT" "${PART_ARGS[@]}" \
    --array=0-$((N_SPEEDS - 1)) --cpus-per-task="$CPUS" --mem-per-cpu="$MEM_PER_CPU" --time="$WALLTIME" \
    slurm/array_make_deficits.sh "$CONFIG" "$SIF")

echo "Array job $ARRAY_JOB submitted - submitting dependent assemble job"
ASSEMBLE_JOB=$(sbatch --parsable --account="$SLURM_ACCOUNT" "${PART_ARGS[@]}" \
    --dependency=afterok:"$ARRAY_JOB" \
    slurm/assemble_partials.sh "$CONFIG" "$SIF")

echo "Assemble job $ASSEMBLE_JOB will run once the array job completes successfully"
