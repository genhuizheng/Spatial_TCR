#!/bin/bash
#SBATCH -J atlas_v2_qc
#SBATCH -p gh
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/atlas_v2_qc_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/atlas_v2_qc_%j.err
# Atlas v2 targeted QC (read-only on canonical inputs; new folder outputs/atlas_v2_qc/<time>_<job>/).
#   sptcr     sptcr_reconcile.py: GSE238071 spots without composition; processed vs raw TRB UMIs (port of preprocessLD)
#   STAGES=sptcr SECTIONS=UKF259_T sbatch scripts/atlas_v2_qc.slurm      one section
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
STAGES=${STAGES:-sptcr}
TS=$(date +%Y%m%d_%H%M%S)
OUT=${OUT:-outputs/atlas_v2_qc/${TS}_${SLURM_JOB_ID:-local}}
mkdir -p "$OUT"
echo "$(date) $(hostname) stages $STAGES commit $(git rev-parse HEAD) out $OUT"
git rev-parse HEAD > "$OUT/git_commit.txt"
case ",$STAGES," in *,sptcr,*)
  NUMBA_NUM_THREADS=${NUMBA_NUM_THREADS:-64} "$P" -u -W ignore scripts/sptcr_reconcile.py --out "$OUT/sptcr" ${SECTIONS:+--sections "$SECTIONS"} || exit 1;;
esac
echo "$(date) done"
