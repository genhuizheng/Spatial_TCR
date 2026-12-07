#!/bin/bash
#SBATCH -J slidetcr_std
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/slidetcr_std_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/slidetcr_std_%j.err

# SCP1348 Slide-TCR-seq melanoma pucks -> standard schema + A shells (scripts/slidetcr_to_standard.py, sheet
# metadata/scp1348_samples.tsv), then the validator (re-reads the npz, the full DGE text, the h5ad X and clone_bcumi).
#   sbatch scripts/slidetcr_standard.slurm             (STD_ARGS passes extra converter options)
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
OUT=${OUT:-outputs/standard/SCP1348/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}}
mkdir -p "$OUT"; git rev-parse HEAD > "$OUT/git_commit.txt"
echo "$(date) $(hostname) -> $OUT"
"$P" -u -W ignore scripts/slidetcr_to_standard.py --out "$OUT" ${STD_ARGS} || exit 1
"$P" -u -W ignore scripts/validate_standard.py "$OUT" > "$OUT/validation.txt" 2>&1; tail -40 "$OUT/validation.txt"
echo "$(date) done -> $OUT"
