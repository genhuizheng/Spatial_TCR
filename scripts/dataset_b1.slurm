#!/bin/bash
#SBATCH -J dataset_b1
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/dataset_b1_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/dataset_b1_%j.err

# B1 niche atlas (xenium_niches.py, dataset-agnostic: reads expression.h5ad obs cell_type / x_um / y_um) for any
# standardized dataset. Output: outputs/niches/<DATASET>/<time>_<job>/niches
#   DATASET=GSE328481 STD=outputs/standard/GSE328481/<run> MAP=metadata/celltype_coarse_map_GSE328481.tsv \
#     K_RANGE=4,6,8,10,12 NICHE_ARGS="--radius 24 --composition fraction --fit balanced --lopo --lopo-reps 3" sbatch scripts/dataset_b1.slurm
#   then with the chosen K:  K=<k> ... sbatch scripts/dataset_b1.slurm
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
[ -n "$STD" ] && [ -n "$DATASET" ] || { echo "set DATASET and STD"; exit 1; }
RUN=outputs/niches/$DATASET/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}
mkdir -p "$RUN"; git rev-parse HEAD > "$RUN/git_commit.txt"
NT=${SLURM_CPUS_ON_NODE:-8}; [ "$NT" -gt 64 ] && NT=64
export OMP_NUM_THREADS=$NT OPENBLAS_NUM_THREADS=$NT MKL_NUM_THREADS=$NT LOKY_MAX_CPU_COUNT=$NT
echo "$(date) $(hostname) $DATASET std $STD map ${MAP:-none} -> $RUN"
# specimen identity / pooling gate (scripts/check_specimens.py; added after the SCP1348 label error). SAMPLES = comma list
# of sections to use (passed on to the analysis); ALLOW_POOL = written reason for pooling more than one cancer type.
"$P" -u -W ignore scripts/check_specimens.py --standard "$STD" --dataset "$DATASET" ${SAMPLES:+--samples "$SAMPLES"} \
    ${ALLOW_POOL:+--allow-pool "$ALLOW_POOL"} --out "$RUN/specimen_check" || { echo "specimen check FAILED, see $RUN/specimen_check"; exit 1; }
"$P" -u -W ignore scripts/xenium_niches.py --standard "$STD" --out "$RUN/niches" --k-range "${K_RANGE:-${K:-4,6,8,10,12}}" \
    ${K:+--K $K} ${MAP:+--label-map $MAP} ${SAMPLES:+--samples "$SAMPLES"} ${NICHE_ARGS:-} || exit 1
echo "$(date) done -> $RUN"
