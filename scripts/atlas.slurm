#!/bin/bash
#SBATCH -J atlas
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/atlas_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/atlas_%j.err
# Spatial TCR Environment Atlas v1: build (atlas_build.py) -> validate (atlas_validate.py) -> examples -> figures.
# Reads only canonical runs from metadata/run_registry.tsv; writes outputs/atlas/<time>_<job>/ (never overwrites).
#   sbatch scripts/atlas.slurm                       all stages
#   STAGES=build sbatch scripts/atlas.slurm          one stage; ATLAS=<existing atlas run> for later stages
#   STAGES=validate,examples,figures ATLAS_JOB=<build job> sbatch --dependency=afterok:<build job> scripts/atlas.slurm
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
STAGES=${STAGES:-build,validate,examples,figures}
[ -n "$ATLAS_JOB" ] && ATLAS=$(ls -d outputs/atlas/*_"$ATLAS_JOB" | tail -1)
OUT=${ATLAS:-outputs/atlas/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}}
mkdir -p "$OUT"; git rev-parse HEAD > "$OUT/git_commit_${SLURM_JOB_ID:-local}.txt"
echo "$(date) $(hostname) stages $STAGES -> $OUT"
case ",$STAGES," in *,build,*) "$P" -u -W ignore scripts/atlas_build.py --root . --out "$OUT" || exit 1;; esac
case ",$STAGES," in *,validate,*) "$P" -u -W ignore scripts/atlas_validate.py --atlas "$OUT" --out "$OUT/validation"; echo "validate exit $?";; esac
case ",$STAGES," in *,examples,*) "$P" -u -W ignore scripts/atlas_examples.py --atlas "$OUT" --out "$OUT/examples" > "$OUT/examples.log" 2>&1; echo "examples exit $?"; tail -5 "$OUT/examples.log";; esac
case ",$STAGES," in *,figures,*) "$P" -u -W ignore scripts/atlas_figures.py --atlas "$OUT" --out "$OUT/${FIGDIR:-figures}"; echo "figures exit $?";; esac
echo "$(date) done -> $OUT"
