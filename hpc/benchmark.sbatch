#!/bin/bash
#SBATCH --job-name=twk-bench
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=simulations/logs/%x_%j.out
# Measures real ns/day on this GPU with the real ATP system, then projects the cost of all 15 x 100 ns.
set -euo pipefail; source hpc/site.sh; cd "$TWINKLE_ROOT"; nvidia-smi --query-gpu=name,driver_version --format=csv
"$TWINKLE_PY" scripts/14_benchmark.py ATP --platform "$PLATFORM"
