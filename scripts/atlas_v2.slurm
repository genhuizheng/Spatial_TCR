#!/bin/bash
#SBATCH -J atlas_v2
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/atlas_v2_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/atlas_v2_%j.err
# Spatial TCR Environment Atlas v2. Atlas v1 (outputs/atlas/20261208_161453_1204264) is read, never changed.
#   extend    xenium_v2_extend.py -> outputs/standard/GSE300147/<time>_<job>_v2focal/ (new Xenium focal cells, env rows)
#   build     atlas_v2_build.py   -> outputs/atlas_v2/<time>_<job>/
#   validate  atlas_v2_validate.py -> <atlas>/validation/
#   v1check   atlas_validate.py on atlas v1 (refactored validator, v1 unchanged) -> <atlas>/v1_revalidation/
#   sbatch scripts/atlas_v2.slurm                                     all stages
#   STAGES=extend SECTIONS=p13_run2,p20_run1 sbatch scripts/atlas_v2.slurm   smoke test
#   STAGES=build,validate EXT=<extension run> sbatch scripts/atlas_v2.slurm
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
STAGES=${STAGES:-extend,build,validate,v1check}
TS=$(date +%Y%m%d_%H%M%S)
echo "$(date) $(hostname) stages $STAGES commit $(git rev-parse HEAD)"
case ",$STAGES," in *,extend,*)
  EXT=outputs/standard/GSE300147/${TS}_${SLURM_JOB_ID:-local}_v2focal
  [ -n "$SECTIONS" ] && EXT=${EXT}_smoke
  "$P" -u -W ignore scripts/xenium_v2_extend.py --out "$EXT" ${SECTIONS:+--sections "$SECTIONS"} || exit 1;;
esac
[ -n "$ATLAS_JOB" ] && ATLAS=$(ls -d outputs/atlas_v2/*_"$ATLAS_JOB" | tail -1)
OUT=${ATLAS:-outputs/atlas_v2/${TS}_${SLURM_JOB_ID:-local}${SMOKE:+_smoke}}
case ",$STAGES," in *,build,*)
  mkdir -p "$OUT"; git rev-parse HEAD > "$OUT/git_commit.txt"
  "$P" -u -W ignore scripts/atlas_v2_build.py --root . --xenium-ext "$EXT" --out "$OUT" ${SMOKE:+--smoke} || exit 1;;
esac
case ",$STAGES," in *,validate,*) "$P" -u -W ignore scripts/atlas_v2_validate.py --atlas "$OUT" --out "$OUT/validation"; echo "validate exit $?";; esac
# v1 re-check with the refactored validator (atlas v1 read only; report written inside the v2 folder)
case ",$STAGES," in *,v1check,*) "$P" -u -W ignore scripts/atlas_validate.py --atlas outputs/atlas/20261208_161453_1204264 --out "$OUT/v1_revalidation"; echo "v1check exit $?";; esac
echo "$(date) done ext=$EXT atlas=$OUT"
