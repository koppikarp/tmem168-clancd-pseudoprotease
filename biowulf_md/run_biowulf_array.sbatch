#!/bin/bash
#SBATCH --job-name=tmem168_md
#SBATCH --partition=gpu
#SBATCH --gres=gpu:a100:1,lscratch:50
#SBATCH --cpus-per-task=8
#SBATCH --mem=32g
#SBATCH --time=24:00:00
#SBATCH --array=0-11
#SBATCH --output=logs/md_%A_%a.out
#SBATCH --error=logs/md_%A_%a.err

# NOTE: If A100 nodes are busy (`freen`), you can change `--gres=gpu:a100:1,lscratch:50`
# to `--gres=gpu:l40s:1,lscratch:50` or `--gres=gpu:v100x:1,lscratch:50`.
# Array tasks 0-11 map across 4 variants x 3 independent replicates (3.0 us total).

set -euo pipefail

module load amber/26 2>/dev/null || module load amber
export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-0}

BASE_DIR="${SLURM_SUBMIT_DIR}"
mkdir -p "${BASE_DIR}/logs"

VARIANTS=(WT WT WT R539Q R539Q R539Q P582L P582L P582L T497M T497M T497M)
REPS=(1 2 3 1 2 3 1 2 3 1 2 3)

VAR="${VARIANTS[$SLURM_ARRAY_TASK_ID]}"
REP="${REPS[$SLURM_ARRAY_TASK_ID]}"

SYS_DIR="${BASE_DIR}/systems/${VAR}"
INP_DIR="${BASE_DIR}/inputs"
OUT_DIR="${BASE_DIR}/runs/${VAR}/rep${REP}"
mkdir -p "$OUT_DIR"

if [[ -n "${SLURM_JOB_ID:-}" && -d "/lscratch/${SLURM_JOB_ID}" && -w "/lscratch/${SLURM_JOB_ID}" ]]; then
  WORK_DIR="/lscratch/${SLURM_JOB_ID}"
else
  echo "WARNING: /lscratch/${SLURM_JOB_ID:-unset} unavailable on $(hostname); falling back to ${OUT_DIR}/work"
  WORK_DIR="${OUT_DIR}/work"
  mkdir -p "$WORK_DIR"
fi
cd "$WORK_DIR"

echo "=== Task ${SLURM_ARRAY_TASK_ID}: ${VAR} rep${REP} on $(hostname) (GPU=${CUDA_VISIBLE_DEVICES}) ==="
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

cp "${SYS_DIR}/solv.prmtop" "${SYS_DIR}/solv.inpcrd" .
cp "${INP_DIR}/00_min.in" "${INP_DIR}/00b_min_unrest.in" "${INP_DIR}/01_heat.in" \
   "${INP_DIR}/02a_equil_density.in" "${INP_DIR}/02_equil.in" "${INP_DIR}/03_prod.in" .

# Stage 0a: Restrained minimization (CPU double precision avoids SPFP clash overflow)
pmemd -O -i 00_min.in -o min1.out -p solv.prmtop -c solv.inpcrd -r min1.rst7 -ref solv.inpcrd

# Stage 0b: Unrestrained side-chain/solvent relaxation
pmemd -O -i 00b_min_unrest.in -o min2.out -p solv.prmtop -c min1.rst7 -r min2.rst7

# Stage 1: Heating (200 ps NVT, 0 K -> 310 K)
pmemd.cuda -O -i 01_heat.in -o heat.out -p solv.prmtop -c min2.rst7 -r heat.rst7 -x heat.nc -ref min2.rst7

# Stage 2a: Density equilibration (500 ps NPT, 310 K, 1 bar)
pmemd.cuda -O -i 02a_equil_density.in -o equil_dens.out -p solv.prmtop -c heat.rst7 -r equil_dens.rst7 -x equil_dens.nc -ref heat.rst7

# Stage 2b: Unrestrained equilibration (2.0 ns NPT, 310 K, 1 bar)
pmemd.cuda -O -i 02_equil.in -o equil.out -p solv.prmtop -c equil_dens.rst7 -r equil.rst7 -x equil.nc

# Post-equilibration sanity check (imaged against min2.rst7)
cpptraj -p solv.prmtop <<'EOF' > equil_sanity.log
trajin equil.rst7
reference min2.rst7
autoimage
rms core :1-219@CA,C,N reference out equil_sanity_core.dat
rms clasp :220-239@CA,C,N reference nofit out equil_sanity_clasp.dat
distance d539_688 :120@CA :230@CA out equil_sanity_d539_688.dat
run
quit
EOF
echo "=== Post-equilibration sanity check (${VAR} rep${REP}) ==="
cat equil_sanity_core.dat equil_sanity_clasp.dat equil_sanity_d539_688.dat

# Stage 3: Unrestrained production (250 ns NPT, 310 K, 1 bar -> 5000 frames @ 50 ps/frame)
pmemd.cuda -O -i 03_prod.in -o prod.out -p solv.prmtop -c equil.rst7 -r prod.rst7 -x prod.nc

# Copy production trajectory, checkpoints, and logs back to /data
cp min1.out min2.out heat.out equil_dens.out equil.out equil_sanity.log prod.out prod.rst7 prod.nc "$OUT_DIR/"
if [[ "$WORK_DIR" == "${OUT_DIR}/work" ]]; then
  cd "$OUT_DIR"
  rm -rf "${OUT_DIR}/work"
fi
echo "=== Completed ${VAR} rep${REP} -> ${OUT_DIR} ==="
