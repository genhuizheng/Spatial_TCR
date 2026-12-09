#!/bin/bash
#SBATCH -J g238_rgs5
#SBATCH -p gh
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/g238_rgs5_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/g238_rgs5_%j.err
# GSE238071 B1 + B2 re-run on the RGS5-corrected standard run (METHODS §14.10). Same commands and arguments as the
# canonical runs 1200480 (K scan), 1200501 (K = 4) and 1200507 (B2), METHODS §10.4; only the standard run differs.
#   1. specimen gate; B1 K scan 4,6,8,10,12 (LOPO, 3 reps)
#   2. K rule fixed before the first scan (job 1200480): largest K with seed ARI >= 0.9 and LOPO mean >= 0.9, else the K
#      with the highest LOPO mean
#   3. B1 at that K; names carried from metadata/gse238071_niches_K4_names.tsv by unit overlap (niche_names_carry.py)
#   4. boundaries + B2 (perms / boot 1000)
#   STD=outputs/standard/GSE238071/<run> sbatch scripts/gse238071_rgs5_rerun.slurm
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
STD=${STD:-$(ls -d outputs/standard/GSE238071/*_rgs5fix 2>/dev/null | tail -1)}
[ -n "$STD" ] && [ -f "$STD/UKF334_T/expression.h5ad" ] || { echo "no complete standard run: $STD"; exit 1; }
OLD_NICHES=outputs/niches/GSE238071/20261207_114614_1200501/niches
OLD_NAMES=metadata/gse238071_niches_K4_names.tsv
NT=${SLURM_CPUS_ON_NODE:-8}; [ "$NT" -gt 64 ] && NT=64
export OMP_NUM_THREADS=$NT OPENBLAS_NUM_THREADS=$NT MKL_NUM_THREADS=$NT LOKY_MAX_CPU_COUNT=$NT
NARGS="--radius 110 --robust-radii 110,210,310 --composition fraction --fit balanced --per-patient 900 --soft-prefix comp_ --lopo --lopo-reps 3"
TS=$(date +%Y%m%d_%H%M%S)
SCAN=outputs/niches/GSE238071/${TS}_${SLURM_JOB_ID:-local}_rgs5fix_scan
echo "$(date) $(hostname) commit $(git rev-parse HEAD) std $STD"
mkdir -p "$SCAN"; git rev-parse HEAD > "$SCAN/git_commit.txt"
"$P" -u -W ignore scripts/check_specimens.py --standard "$STD" --dataset GSE238071 --out "$SCAN/specimen_check" || { echo "specimen check FAILED"; exit 1; }
"$P" -u -W ignore scripts/xenium_niches.py --standard "$STD" --out "$SCAN/niches" --k-range 4,6,8,10,12 $NARGS || exit 1
K=$("$P" - "$SCAN/niches/k_scan.tsv" <<'EOF'
import sys, pandas as pd
k = pd.read_csv(sys.argv[1], sep="\t")
ok = k[(k["ari_between_seeds"] >= 0.9) & (k["lopo_ari_mean"] >= 0.9)]
print(int(ok["K"].max()) if len(ok) else int(k.loc[k["lopo_ari_mean"].idxmax(), "K"]))
EOF
)
echo "K rule -> K=$K"
FIN=outputs/niches/GSE238071/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}_rgs5fix_K$K
mkdir -p "$FIN"; git rev-parse HEAD > "$FIN/git_commit.txt"
"$P" -u -W ignore scripts/check_specimens.py --standard "$STD" --dataset GSE238071 --out "$FIN/specimen_check" || exit 1
"$P" -u -W ignore scripts/xenium_niches.py --standard "$STD" --out "$FIN/niches" --k-range $K --K $K $NARGS || exit 1
NAMES=$FIN/niches/gse238071_niches_K${K}_names_rgs5fix.tsv
"$P" -u -W ignore scripts/niche_names_carry.py --old-niches "$OLD_NICHES" --old-names "$OLD_NAMES" --new-niches "$FIN/niches" \
    --standard "$STD" --out "$NAMES" \
    --header "B1 niche names for GSE238071 after the RGS5 fix: $FIN/niches (job ${SLURM_JOB_ID:-local}); standard $STD; K rule -> K=$K" || exit 1
RUN=outputs/b2/GSE238071/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}_rgs5fix
mkdir -p "$RUN"; git rev-parse HEAD > "$RUN/git_commit.txt"
"$P" -u -W ignore scripts/check_specimens.py --standard "$STD" --dataset GSE238071 --out "$RUN/specimen_check" || exit 1
"$P" -u -W ignore scripts/xenium_boundaries.py --standard "$STD" --niches "$FIN/niches" --groups "$NAMES" --tumour-labels Glial_tumour \
    --out "$RUN/boundaries" --tissue-alpha 150 --edge-um 110 --alpha 300 --alpha-sensitivity 200,450 --margin-layers 2 \
    --min-region-cells 20 --tni-cutoffs 1,5,10,20,50 || exit 1
"$P" -u -W ignore scripts/spatial_b2.py --standard "$STD" --niches "$FIN/niches" --names "$NAMES" --boundaries "$RUN/boundaries" \
    --out "$RUN/b2" --perms 1000 --boot 1000 --ref-col ref_T --author-interface-um 110 || exit 1
echo "$(date) done: scan $SCAN final $FIN b2 $RUN"
