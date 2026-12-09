#!/bin/bash
#SBATCH -J atlas_rgs5
#SBATCH -p gh
#SBATCH -A MCB26031
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -o /scratch/10119/ghzheng/spatial_TCR/logs/atlas_rgs5_%j.out
#SBATCH -e /scratch/10119/ghzheng/spatial_TCR/logs/atlas_rgs5_%j.err
# Atlas rebuild after the GSE238071 RGS5 re-run (METHODS §14.10). Reads the registry as it stands (the corrected GSE238071
# runs must be the canonical rows). Never overwrites; every step writes a new folder:
#   1. atlas_build.py         -> outputs/atlas/<ts>_<job>_rgs5            (v1 format) + atlas_validate.py
#   2. atlas_v2_build.py      -> outputs/atlas_v2/<ts>_<job>_rgs5         (--v1 = step 1, same Xenium extension) + atlas_v2_validate.py
#   3. sptcr_reconcile.py     -> outputs/atlas_v2_qc/<ts>_<job>_rgs5/sptcr (--standard = corrected run, --atlas = step 2)
#   4. atlas_v2p1_patch.py    -> outputs/atlas_v2/<ts>_<job>_v2p2         (--base = step 2, --version v2.2) + both validators
#   STD_RUN=outputs/standard/GSE238071/<run> [KRULE="GSE238071=<text>"] sbatch scripts/atlas_rgs5_chain.slurm
ROOT=${ROOT:-/scratch/10119/ghzheng/spatial_TCR}
cd "$ROOT" || exit 1
P=${PY:-/scratch/10119/ghzheng/conda_envs/confidenceot_20261123/bin/python}
[ -n "$STD_RUN" ] || { echo "set STD_RUN"; exit 1; }
EXT=${EXT:-outputs/standard/GSE300147/20261208_192456_1204830_v2focal}
TS=$(date +%Y%m%d_%H%M%S); J=${SLURM_JOB_ID:-local}
V1=outputs/atlas/${TS}_${J}_rgs5; V2=outputs/atlas_v2/${TS}_${J}_rgs5; QC=outputs/atlas_v2_qc/${TS}_${J}_rgs5; REL=outputs/atlas_v2/${TS}_${J}_v2p2
echo "$(date) $(hostname) commit $(git rev-parse HEAD) std $STD_RUN ext $EXT"
mkdir -p "$V1" "$V2" "$QC"; for d in "$V1" "$V2" "$QC"; do git rev-parse HEAD > "$d/git_commit.txt"; done
"$P" -u -W ignore scripts/atlas_build.py --root . --out "$V1" || exit 1
"$P" -u -W ignore scripts/atlas_validate.py --atlas "$V1" --out "$V1/validation"; echo "atlas_validate exit $?"
"$P" -u -W ignore scripts/atlas_v2_build.py --root . --v1 "$V1" --xenium-ext "$EXT" --out "$V2" || exit 1
"$P" -u -W ignore scripts/atlas_v2_validate.py --atlas "$V2" --out "$V2/validation"; echo "atlas_v2_validate (v2) exit $?"
NUMBA_NUM_THREADS=64 "$P" -u -W ignore scripts/sptcr_reconcile.py --standard "$STD_RUN" --atlas "$V2" --out "$QC/sptcr" || exit 1
"$P" -u -W ignore scripts/atlas_v2p1_patch.py --base "$V2" --sptcr-qc "$QC/sptcr" --out "$REL" --version v2.2 ${KRULE:+--k-rule "$KRULE"} || exit 1
"$P" -u -W ignore scripts/atlas_v2_validate.py --atlas "$REL" --out "$REL/validation"; echo "atlas_v2_validate (v2.2) exit $?"
"$P" -u -W ignore scripts/atlas_v2p1_validate.py --atlas "$REL" --out "$REL/validation_v2p1"; echo "atlas_v2p1_validate exit $?"
echo "$(date) done v1 $V1 v2 $V2 qc $QC release $REL"
