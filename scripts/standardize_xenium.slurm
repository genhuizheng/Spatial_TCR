#!/bin/bash
#SBATCH -J std_xenium
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/standardize_xenium_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/standardize_xenium_%j.err

# Repackage the Xenium outputs into the standard schema (METHODS.md section 2 (local, not in git)) and check that
# nothing changed (scripts/validate_standard.py). Inputs default to the validated runs of 2026-12-03:
#   CLUSTERS  joint clusters (xenium_cluster_all.py, resolution 0.5)     LABELS  hand labels
#   CALLS     xenium_probe_validation.py --calls-out                    SHELLS  xenium_shells.slurm run
# Output: outputs/standard/GSE300147/<time>_<job>/ (new folder each run).

ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
CLUSTERS=${CLUSTERS:-outputs/xenium_validation/20261201_202434_1187208/clusters/r0.5/clusters.tsv}
LABELS=${LABELS:-metadata/xenium_joint_labels_r0.5.tsv}
CALLS=${CALLS:-outputs/xenium_validation/20261203_121610_login_calls/calls}
SHELLS=${SHELLS:-outputs/xenium_shells/20261203_121712_1191358}
SHEET=${SHEET:-metadata/xenium_all_samples.tsv}
OUT=outputs/standard/GSE300147/$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}
echo "$(date) $(hostname) -> $OUT"
"$P" -W ignore scripts/xenium_to_standard.py --sheet "$SHEET" --clusters "$CLUSTERS" --labels "$LABELS" \
    --calls "$CALLS" --shells "$SHELLS" --out "$OUT" || exit 1
"$P" -W ignore scripts/validate_standard.py "$OUT" --sheet "$SHEET" --calls "$CALLS" --shells "$SHELLS"
echo "validator exit $?"
du -sh "$OUT"
echo "$(date) done -> $OUT"
