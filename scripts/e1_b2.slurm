#!/bin/bash
#SBATCH -J e1_b2
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/e1_b2_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/e1_b2_%j.err

# Boundaries (tmo / tni / nni, filtered graph, tissue-edge QC) + B2 (universe, tiers, within-patient
# permutation null, patient-balanced summary) into a new folder outputs/xenium_b2/<time>_<job>/.
#   STD     standard folder (default: graph shells repaired, job 1198733)
#   NICHES  niche run (default: legacy K=10, job 1198545)   NAMES  niche names with compartment
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
STD=${STD:-outputs/standard/GSE300147/20261206_202240_1198733}
NICHES=${NICHES:-outputs/xenium_niches/20261206_190724_1198545/niches}
NAMES=${NAMES:-metadata/xenium_niches_K10_names.tsv}
RUN=outputs/xenium_b2/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}
mkdir -p "$RUN"; git rev-parse HEAD > "$RUN/git_commit.txt"
NT=${SLURM_CPUS_ON_NODE:-8}; [ "$NT" -gt 64 ] && NT=64
export OMP_NUM_THREADS=$NT OPENBLAS_NUM_THREADS=$NT MKL_NUM_THREADS=$NT
echo "$(date) $(hostname) std $STD niches $NICHES names $NAMES -> $RUN"
"$P" tests/smoke_boundaries_b2.py > "$RUN/smoke_test.log" 2>&1 || { echo "smoke test failed"; tail "$RUN/smoke_test.log"; exit 1; }
"$P" -u -W ignore scripts/xenium_boundaries.py --standard "$STD" --niches "$NICHES" --groups "$NAMES" --out "$RUN/boundaries" || exit 1
"$P" -u -W ignore scripts/xenium_b2.py --standard "$STD" --niches "$NICHES" --names "$NAMES" --boundaries "$RUN/boundaries" \
    --out "$RUN/b2" --perms ${PERMS:-1000} || exit 1
# depth-matched null (TCR detection may track transcript depth)
"$P" -u -W ignore scripts/xenium_b2.py --standard "$STD" --niches "$NICHES" --names "$NAMES" --boundaries "$RUN/boundaries"     --out "$RUN/b2_depth5" --perms ${PERMS:-1000} --depth-strata 5 || exit 1
echo "$(date) done -> $RUN"
