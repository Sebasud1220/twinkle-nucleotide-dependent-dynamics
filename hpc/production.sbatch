#!/bin/bash
#SBATCH --job-name=twk-prod
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --array=1-15%5
#SBATCH --output=simulations/logs/%x_%a_%A.out
#SBATCH --requeue
# 100 ns per replica, continued from checkpoints. Submit only through hpc/submit_production.sh.
set -euo pipefail; source hpc/site.sh; cell "$SLURM_ARRAY_TASK_ID"; cd "$TWINKLE_ROOT"
[ -f config/PRODUCTION_APPROVED ] || { echo "production not approved"; exit 1; }
set +e; "$TWINKLE_PY" scripts/12_run.py "$COND" "$REP" production --platform "$PLATFORM" --hours 22; rc=$?; set -e
if [ $rc -eq 85 ]; then scontrol requeue "$SLURM_JOB_ID"; exit 0; fi
[ $rc -eq 0 ] && "$TWINKLE_PY" scripts/13_qc.py "$COND" "$REP" production && "$TWINKLE_PY" scripts/30_analyze.py replica "$COND" "$REP"
exit $rc
