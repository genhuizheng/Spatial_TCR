#!/bin/bash
#SBATCH -J e2_annot
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:30:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/e2_annot_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/e2_annot_%j.err
# E2 annotation audit v2 (scripts/e2_annotation_audit.py) -> outputs/audit/<time>_<job>_e2_annot/
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
export OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
OUT=outputs/audit/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}_e2_annot
mkdir -p "$OUT"; git rev-parse HEAD > "$OUT/git_commit.txt"
echo "$(date) $(hostname) -> $OUT"
"$P" -u -W ignore scripts/e2_annotation_audit.py --standard ${STD:-outputs/standard/GSE300147/20261206_202240_1198733} \
    --niches ${NICHES:-outputs/xenium_niches/20261206_204507_1198766/niches} --out "$OUT" || exit 1
echo "$(date) done -> $OUT"
