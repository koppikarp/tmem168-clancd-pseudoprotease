#!/bin/bash
#SBATCH --job-name=tmem168_ana
#SBATCH --partition=norm
#SBATCH --ntasks=16
#SBATCH --ntasks-per-core=1
#SBATCH --mem=32g
#SBATCH --time=06:00:00
#SBATCH --output=logs/ana_%j.out
#SBATCH --error=logs/ana_%j.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
mkdir -p logs
bash 04_analyze_trajectories.sh
