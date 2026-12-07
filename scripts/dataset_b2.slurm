#!/bin/bash
#SBATCH -J dataset_b2
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/dataset_b2_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/dataset_b2_%j.err

# Boundaries (xenium_boundaries.py: tmo outline of TUMOUR labels, tni from niche compartments, nni) + B2 and the TCR
# environment table (spatial_b2.py) for a non-Xenium standardized dataset. Output: outputs/b2/<DATASET>/<time>_<job>/
#   DATASET=GSE328481 STD=... NICHES=outputs/niches/GSE328481/<run>/niches NAMES=metadata/<names>.tsv TUMOUR=cancer_cell \
#     sbatch scripts/dataset_b2.slurm
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
[ -n "$STD" ] && [ -n "$NICHES" ] && [ -n "$NAMES" ] && [ -n "$DATASET" ] || { echo "set DATASET STD NICHES NAMES"; exit 1; }
RUN=outputs/b2/$DATASET/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}
mkdir -p "$RUN"; git rev-parse HEAD > "$RUN/git_commit.txt"
NT=${SLURM_CPUS_ON_NODE:-8}; [ "$NT" -gt 64 ] && NT=64
export OMP_NUM_THREADS=$NT OPENBLAS_NUM_THREADS=$NT MKL_NUM_THREADS=$NT
echo "$(date) $(hostname) std $STD niches $NICHES names $NAMES -> $RUN"
# specimen identity / pooling gate (scripts/check_specimens.py; added after the SCP1348 label error). SAMPLES = comma list
# of sections to use (passed on to the analysis); ALLOW_POOL = written reason for pooling more than one cancer type.
"$P" -u -W ignore scripts/check_specimens.py --standard "$STD" --dataset "$DATASET" ${SAMPLES:+--samples "$SAMPLES"} \
    ${ALLOW_POOL:+--allow-pool "$ALLOW_POOL"} --out "$RUN/specimen_check" || { echo "specimen check FAILED, see $RUN/specimen_check"; exit 1; }
"$P" -u -W ignore scripts/xenium_boundaries.py --standard "$STD" --niches "$NICHES" --groups "$NAMES" \
    --tumour-labels "${TUMOUR:-cancer_cell}" --out "$RUN/boundaries" ${SAMPLES:+--samples "$SAMPLES"} ${BND_ARGS:-} || exit 1
"$P" -u -W ignore scripts/spatial_b2.py --standard "$STD" --niches "$NICHES" --names "$NAMES" --boundaries "$RUN/boundaries" \
    --out "$RUN/b2" --perms ${PERMS:-1000} --boot ${BOOT:-1000} ${B2_ARGS:-} || exit 1
echo "$(date) done -> $RUN"
