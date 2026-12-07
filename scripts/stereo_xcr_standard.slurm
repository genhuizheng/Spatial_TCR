#!/bin/bash
#SBATCH -J stereo_std
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/stereo_std_%A_%a.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/stereo_std_%A_%a.err

# GSE328481 Stereo-XCR-seq -> standard schema + A shells (scripts/stereo_xcr_to_standard.py), one chip per array task,
# then (task 1 only waits for nothing; run the validator afterwards, see below).
#   test:  SAMPLES=LUAD_P5_D06050A2 sbatch scripts/stereo_xcr_standard.slurm
#   all:   OUT=outputs/standard/GSE328481/<run> sbatch --array=1-11 scripts/stereo_xcr_standard.slurm
#   check: $PY scripts/validate_standard.py outputs/standard/GSE328481/<run>
# OUT must be the same folder for every array task (set it explicitly for arrays).
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
OUT=${OUT:-outputs/standard/GSE328481/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}}
mkdir -p "$OUT"; git rev-parse HEAD > "$OUT/git_commit.txt"
if [ -z "$SAMPLES" ] && [ -n "$SLURM_ARRAY_TASK_ID" ]; then
    SAMPLES=$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR == i + 1 {print $1}' metadata/gse328481_samples.tsv)
fi
echo "$(date) $(hostname) samples=${SAMPLES:-all} -> $OUT"
"$P" -u -W ignore scripts/stereo_xcr_to_standard.py --out "$OUT" ${SAMPLES:+--samples $SAMPLES} ${STD_ARGS} || exit 1
echo "$(date) done -> $OUT"
