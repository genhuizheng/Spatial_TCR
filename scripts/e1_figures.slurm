#!/bin/bash
#SBATCH -J e1_figures
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/e1_figures_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/e1_figures_%j.err
# E1 review figures (scripts/e1_figures.py) -> outputs/figures/<time>_<job>/
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
B2RUN=${B2RUN:-outputs/xenium_b2/20261206_203424_1198750}   # legacy K=10 B2 (TRB cells, Fig3 focal)
B2NEW=${B2NEW:?set B2NEW to the B2 run built on the unified K=8 niches}
OUT=outputs/figures/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}
mkdir -p "$OUT"; git rev-parse HEAD > "$OUT/git_commit.txt"
"$P" -u -W ignore scripts/e1_figures.py --std ${STD:-outputs/standard/GSE300147/20261206_202240_1198733} \
    --old-shells outputs/xenium_shells/20261203_121712_1191358 --new-shells outputs/xenium_shells/20261206_202004_1198733 \
    --niches ${NICHES:-outputs/xenium_niches/20261206_190724_1198545/niches} --boundaries $B2RUN/boundaries --b2 $B2RUN/b2 \
    --niches-new ${NICHES_NEW:-outputs/xenium_niches/20261206_204507_1198766/niches} --names-new ${NAMES_NEW:-metadata/xenium_niches_coarseK8_names.tsv} --boundaries-new $B2NEW/boundaries \
    --audit ${AUDIT:-outputs/audit/20261206_203409_e1_tcr_annot} --out "$OUT" ${FIG_ARGS:-}
echo "done -> $OUT"
