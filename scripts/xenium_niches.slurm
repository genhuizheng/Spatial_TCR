#!/bin/bash
#SBATCH -J xenium_niches
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/xenium_niches_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/xenium_niches_%j.err

# B1 niche atlas (xenium_niches.py) on the standardized Xenium sections, then, when K is given,
# boundaries (xenium_boundaries.py). Methods and sources: metadata/NICHE_BOUNDARY_METHODS.md.
#   K scan only:   sbatch scripts/xenium_niches.slurm
#   chosen K:      K=8 sbatch scripts/xenium_niches.slurm
# Extra options for xenium_niches.py go in NICHE_ARGS (e.g. NICHE_ARGS="--neighbors knn --k 10 --composition fraction").
# Output: outputs/xenium_niches/<time>_<job>/{niches,boundaries}

ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
STD=${STD:-outputs/standard/GSE300147/20261203_123629_1191412}
RUN=outputs/xenium_niches/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}
mkdir -p "$RUN"; git rev-parse HEAD > "$RUN/git_commit.txt" 2>/dev/null
export OMP_NUM_THREADS=${SLURM_CPUS_ON_NODE:-8} LOKY_MAX_CPU_COUNT=${SLURM_CPUS_ON_NODE:-8}
echo "$(date) $(hostname) standard $STD -> $RUN"
"$P" -W ignore scripts/xenium_niches.py --standard "$STD" --out "$RUN/niches" --k-range "${K_RANGE:-4,6,8,10,12,14,16}" \
    ${K:+--K $K} ${NICHE_ARGS:-} || exit 1
if [ -n "${K:-}" ]; then
    "$P" -W ignore scripts/xenium_boundaries.py --standard "$STD" --niches "$RUN/niches" --out "$RUN/boundaries" || exit 1
fi
echo "$(date) done -> $RUN"
