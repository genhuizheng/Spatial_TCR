#!/bin/bash
#SBATCH -J visium_std
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/visium_std_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/visium_std_%j.err

# GSE179572 Visium + spatial TRB -> standard schema + A shells (scripts/visium_to_standard.py; all six patients in one
# run, because the marker-score scaling uses the dataset-wide q99), then the validator.
#   sbatch scripts/visium_standard.slurm            (STD_ARGS passes extra converter options)
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
OUT=${OUT:-outputs/standard/GSE179572/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}}
mkdir -p "$OUT"; git rev-parse HEAD > "$OUT/git_commit.txt"
echo "$(date) $(hostname) -> $OUT"
"$P" -u -W ignore scripts/visium_to_standard.py --out "$OUT" ${STD_ARGS} || exit 1
"$P" -u -W ignore scripts/validate_standard.py "$OUT" | tail -40
echo "$(date) done -> $OUT"
