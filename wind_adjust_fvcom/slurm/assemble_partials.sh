#!/bin/bash
# ──────────────────────────────────────────────────────────────
# Slurm job - assembles the partial per-speed files written by the
# make_deficits array job (deficit(point, dir) on the FVCOM grid's elements)
# into a single compact netCDF (paths.grid_output_file), then writes the
# masked version (paths.masked_output_file, see run_mask_deficits.py).
#
# submit_make_deficits.sh submits this chained after the array job.
#
# Resources: single-threaded - each partial is ~107 MB on the new grid
# (148,877 elements x 180 directions, float32); the mask holds one speed at
# a time. Submitted with --account by submit_make_deficits.sh; by hand use
#   sbatch --account="$SLURM_ACCOUNT" slurm/assemble_partials.sh <config> <sif> The job is resumable: if it's rerun, it skips the
# speeds already written, and partials with uncomputed directions are skipped
# (rerun their speed index, then this) rather than written.
# ──────────────────────────────────────────────────────────────
#SBATCH --job-name=assemble_partials
#SBATCH --output=logs/assemble_%j.out
#SBATCH --error=logs/assemble_%j.err
#SBATCH --time=03:00:00
#SBATCH --mem-per-cpu=8G
#SBATCH --cpus-per-task=1

CONFIG=${1:?Usage: sbatch assemble_partials.sh <config.yaml> <container.sif> [extra args]}
SIF=${2:?Usage: sbatch assemble_partials.sh <config.yaml> <container.sif> [extra args]}
shift 2

[[ -f "$CONFIG" ]] || { echo "Config not found: $CONFIG"; exit 1; }
[[ -f "$SIF"    ]] || { echo "SIF not found: $SIF";       exit 1; }

mkdir -p logs

# module load apptainer

echo "Assembling partials / config: $CONFIG / sif: $SIF / extra args: $*"

apptainer exec --bind "$(pwd):/work" --pwd /work "$SIF" \
    python run_assemble_partials.py --config "$CONFIG" "$@"

# Then remove the far-field/over-land wakes (config.yaml mask:) into
# paths.masked_output_file, unless that's already been made.
MASKED=$(apptainer exec --bind "$(pwd):/work" --pwd /work "$SIF" python3 -c "
import yaml; print(yaml.safe_load(open('$CONFIG'))['paths'].get('masked_output_file', ''))")
if [[ -n "$MASKED" && -f "$MASKED" ]]; then
    echo "$MASKED already exists - not re-masking (remove it to remake it)"
else
    apptainer exec --bind "$(pwd):/work" --pwd /work "$SIF" \
        python run_mask_deficits.py --config "$CONFIG"
fi
