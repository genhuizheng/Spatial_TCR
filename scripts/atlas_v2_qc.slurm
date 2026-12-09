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
#   patch     atlas_v2p1_patch.py: v2.1 release folder outputs/atlas_v2/<time>_<job>_v2p1 from the base release and
#             SPTCR_QC (a folder written by the sptcr stage), then atlas_v2_validate.py and atlas_v2p1_validate.py on it
#   STAGES=sptcr SECTIONS=UKF259_T sbatch scripts/atlas_v2_qc.slurm      one section
#   yval      atlas_v2p1_validate.py only, on REL
#   STAGES=patch SPTCR_QC=outputs/atlas_v2_qc/<run>/sptcr sbatch scripts/atlas_v2_qc.slurm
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
  NUMBA_NUM_THREADS=${NUMBA_NUM_THREADS:-64} "$P" -u -W ignore scripts/sptcr_reconcile.py --out "$OUT/sptcr" ${SECTIONS:+--sections "$SECTIONS"} ${STD_RUN:+--standard "$STD_RUN"} ${ATLAS:+--atlas "$ATLAS"} || exit 1;;
esac
case ",$STAGES," in *,patch,*)
  QC=${SPTCR_QC:-$OUT/sptcr}
  REL=${REL:-outputs/atlas_v2/${TS}_${SLURM_JOB_ID:-local}_v2p1}
  echo "patch: sptcr_qc $QC release $REL"
  "$P" -u -W ignore scripts/atlas_v2p1_patch.py --sptcr-qc "$QC" --out "$REL" ${BASE:+--base "$BASE"} || exit 1
  "$P" -u -W ignore scripts/atlas_v2_validate.py --atlas "$REL" --out "$REL/validation"; echo "atlas_v2_validate exit $?"
  "$P" -u -W ignore scripts/atlas_v2p1_validate.py --atlas "$REL" --out "$REL/validation_v2p1"; echo "atlas_v2p1_validate exit $?";;
esac
case ",$STAGES," in *,yval,*)
  "$P" -u -W ignore scripts/atlas_v2p1_validate.py --atlas "$REL" --out "$REL/validation_v2p1"; echo "atlas_v2p1_validate exit $?";;
esac
echo "$(date) done"
