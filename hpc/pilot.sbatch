#!/bin/bash
#SBATCH --job-name=twk-pilot
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --array=1-15
#SBATCH --output=simulations/logs/%x_%a_%A.out
#SBATCH --requeue
# Minimise -> restrained equilibration -> 5 ns pilot -> QC. Finished stages are skipped, so resubmitting is always safe.
set -euo pipefail; source hpc/site.sh; cell "$SLURM_ARRAY_TASK_ID"; cd "$TWINKLE_ROOT"
run() { "$TWINKLE_PY" scripts/12_run.py "$COND" "$REP" "$1" --platform "$PLATFORM" --hours 22; }
( flock 9; run minimize ) 9>"simulations/$COND/.min.lock"
run equilibrate
run pilot || { [ $? -eq 85 ] && scontrol requeue "$SLURM_JOB_ID" && exit 0; exit 1; }
"$TWINKLE_PY" scripts/13_qc.py "$COND" "$REP" pilot
