#!/bin/bash
#SBATCH -J e2_tcr
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/e2_tcr_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/e2_tcr_%j.err
# E2 TRB detection bias + B2 by statistical unit + TCR environment table (scripts/e2_tcr_analyses.py)
# -> outputs/e2_tcr/<time>_<job>/
#   ANNOT_JOB   job id of the e2_annotation run whose cell_annotation_confidence.parquet is used (required)
#   B2RUN       E1 B2 run (default: unified K=8, job 1198769); ALT  boundaries with niche 2 epithelial (1198773)
#   CF          cell_features.parquet of a niche run with the same labels (default: ref K8, job 1198804)
#   SECTIONS    optional comma list for a quick test; PERMS / BOOT
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
STD=${STD:-outputs/standard/GSE300147/20261206_202240_1198733}
B2RUN=${B2RUN:-outputs/xenium_b2/20261206_204839_1198769}
ALT=${ALT:-outputs/xenium_b2/20261206_205417_1198773/boundaries}
CF=${CF:-$(ls -d outputs/xenium_niches/*_1198804/niches 2>/dev/null | head -1)/cell_features.parquet}
LEG=${LEG:-outputs/xenium_niches/20261206_190724_1198545/niches/niches.tsv.gz}
[ -n "$ANNOT_JOB" ] || { echo "set ANNOT_JOB"; exit 1; }
ANNOT=$(ls -d outputs/audit/*_${ANNOT_JOB}_e2_annot 2>/dev/null | head -1)/cell_annotation_confidence.parquet
[ -f "$ANNOT" ] || { echo "missing $ANNOT"; exit 1; }
RUN=outputs/e2_tcr/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}${SECTIONS:+_test}
mkdir -p "$RUN"; git rev-parse HEAD > "$RUN/git_commit.txt"
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32 MKL_NUM_THREADS=32
echo "$(date) $(hostname) b2 $B2RUN annot $ANNOT cf $CF -> $RUN"
"$P" -u -W ignore scripts/e2_tcr_analyses.py --standard "$STD" --b2run "$B2RUN" --alt-boundaries "$ALT" --annot "$ANNOT" \
    --cell-features "$CF" --legacy-niches "$LEG" --out "$RUN" --perms ${PERMS:-1000} --boot ${BOOT:-2000} \
    ${SECTIONS:+--sections $SECTIONS} || exit 1
echo "$(date) done -> $RUN"
