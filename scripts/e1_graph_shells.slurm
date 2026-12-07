#!/bin/bash
#SBATCH -J e1_graph_shells
#SBATCH -p gg
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:30:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/e1_graph_shells_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/e1_graph_shells_%j.err

# E1 graph-shell repair. New folders only; the legacy shells run 1191358 and standard run 1191412 stay.
#   1. xenium_shells.slurm with the long-edge filter (EDGE_FILTER, default cellcharter+gap), both schemes
#      (physical shells must come out identical: checked in step 3), same calls as the legacy run
#   2. standardize_xenium.slurm on the new shells (new standard folder, validator)
#   3. compare_graph_shells.py old vs new -> <new shells run>/compare
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
OLD=${OLD:-outputs/xenium_shells/20261203_121712_1191358}
CALLS=${CALLS:-outputs/xenium_validation/20261203_121610_login_calls/calls}
export SHEET=metadata/xenium_all_samples.tsv CALLS_FROM=$CALLS EDGE_FILTER=${EDGE_FILTER:-cellcharter+gap}
"$P" tests/test_graph_filter.py || { echo "synthetic tests failed"; exit 1; }
LOG1=$(mktemp)
bash scripts/xenium_shells.slurm 2>&1 | tee "$LOG1"
NEW=$(grep -o 'done -> outputs/xenium_shells/[^ ]*' "$LOG1" | tail -1 | sed 's/done -> //')
[ -d "$NEW" ] || { echo "no new shells run"; exit 1; }
cp tests/out/graph_filter_tests.tsv "$NEW/"
LOG2=$(mktemp)
SHELLS=$NEW CALLS=$CALLS bash scripts/standardize_xenium.slurm 2>&1 | tee "$LOG2"
STD=$(grep -o 'done -> outputs/standard/[^ ]*' "$LOG2" | tail -1 | sed 's/done -> //')
"$P" -W ignore scripts/compare_graph_shells.py --old "$OLD" --new "$NEW" --out "$NEW/compare"
echo "E1 graph shells: shells $NEW  standard $STD"
