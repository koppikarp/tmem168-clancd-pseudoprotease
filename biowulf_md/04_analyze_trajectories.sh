#!/usr/bin/env bash
# Analyze all 12 Biowulf 250 ns production trajectories (cpptraj + MMPBSA.py + compact JSON/tarball).
set -euo pipefail

module load amber/26 2>/dev/null || module load amber

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$BASE_DIR"

NCPU="${SLURM_NTASKS:-16}"

for VAR in WT R539Q P582L T497M; do
  SYS_DIR="${BASE_DIR}/systems/${VAR}"

  # Variant-specific donor/acceptor atom masks (AMBER 1-based: 539 -> :120, 497 -> :78, 688 -> :230)
  if [[ "$VAR" == "R539Q" ]]; then
    DONOR_539="NE2"
  else
    DONOR_539="NE NH1 NH2"
  fi
  if [[ "$VAR" == "T497M" ]]; then
    ACC_497="SD"
  else
    ACC_497="OG1"
  fi

  for REP in 1 2 3; do
    RUN_DIR="${BASE_DIR}/runs/${VAR}/rep${REP}"
    ANA_DIR="${BASE_DIR}/results/${VAR}/rep${REP}"
    mkdir -p "$ANA_DIR"

    if [[ ! -f "${RUN_DIR}/prod.nc" ]]; then
      echo "WARNING: Missing ${RUN_DIR}/prod.nc -- skipping ${VAR} rep${REP}"
      continue
    fi

    echo "=== Analyzing ${VAR} rep${REP} ==="

    # Pass 1: Autoimage and strip solvent/ions from both trajectory and initial reference
    cat > "${ANA_DIR}/cpptraj_strip.in" <<EOF
parm ${SYS_DIR}/solv.prmtop
trajin ${RUN_DIR}/prod.nc
autoimage anchor :1-219
strip :WAT,Na+,Cl-
trajout ${ANA_DIR}/prod_dry.nc netcdf
run
clear trajin

trajin ${SYS_DIR}/solv.inpcrd
strip :WAT,Na+,Cl-
trajout ${ANA_DIR}/ref_dry.rst7 restart
run
quit
EOF
    cpptraj -i "${ANA_DIR}/cpptraj_strip.in" > "${ANA_DIR}/cpptraj_strip.log"

    # Pass 2: Compute all geometric, SASA, and inter-chain H-bond metrics on exact dry topology
    CPPTRAJ_IN="${ANA_DIR}/cpptraj.in"
    cat > "$CPPTRAJ_IN" <<EOF
parm ${SYS_DIR}/complex.prmtop
trajin ${ANA_DIR}/prod_dry.nc
reference ${ANA_DIR}/ref_dry.rst7 [ref0]

# 1. Core RMSD (:16-211@CA) and C-clasp RMSD (:224-237@CA after core fit)
rms core_rmsd :16-211@CA ref [ref0] out ${ANA_DIR}/rmsd_core.dat
rms clasp_rmsd :224-237@CA ref [ref0] nofit out ${ANA_DIR}/rmsd_clasp.dat

# 2. Per-residue CA RMSF over equilibrated 50-250 ns window (frames 1001-5000)
atomicfluct rmsf_ca :1-239@CA byres start 1001 stop 5000 out ${ANA_DIR}/rmsf_ca.dat

# 3. Exact 539--Thr688.O and 539--497 donor-acceptor distances across all 5000 frames
EOF

    for AN in $DONOR_539; do
      echo "distance d_539_${AN}_688 :120@${AN} :230@O out ${ANA_DIR}/dist_539_${AN}_688.dat" >> "$CPPTRAJ_IN"
      echo "distance d_539_${AN}_497 :120@${AN} :78@${ACC_497} out ${ANA_DIR}/dist_539_${AN}_497.dat" >> "$CPPTRAJ_IN"
    done

    cat >> "$CPPTRAJ_IN" <<EOF

# 4. Full-complex and Arg539-beta3-C-clasp pocket LCPO SASA (neighbor list over full complex)
surf sasa_all :1-239 out ${ANA_DIR}/sasa_total.dat
surf sasa_pocket :76-80,114,118-122,143-146,203,206,228-236 out ${ANA_DIR}/sasa_pocket.dat

# 5. Inter-chain H-bonds between Clan CD (:1-219) and C-clasp (:220-239)
hbond hb_clasp :1-239 dist 3.5 angle 135 nointramol avgout ${ANA_DIR}/hbond_clasp_avg.dat series uuseries ${ANA_DIR}/hbond_clasp_series.dat
run
quit
EOF

    cpptraj -i "$CPPTRAJ_IN" > "${ANA_DIR}/cpptraj.log"
    rm -f "${ANA_DIR}/ref_dry.rst7"

    # Run MM/GBSA (igb=8 GBn2) over equilibrated 50-250 ns window (500 snapshots)
    cd "$ANA_DIR"
    if command -v MMPBSA.py.MPI >/dev/null 2>&1 && command -v mpirun >/dev/null 2>&1; then
      mpirun -np "$NCPU" MMPBSA.py.MPI -O \
        -i "${BASE_DIR}/inputs/mmpbsa.in" \
        -cp "${SYS_DIR}/complex.prmtop" \
        -rp "${SYS_DIR}/receptor.prmtop" \
        -lp "${SYS_DIR}/ligand.prmtop" \
        -y "${ANA_DIR}/prod_dry.nc" \
        -o "${ANA_DIR}/mmpbsa_FINAL_RESULTS.dat" \
        -eo "${ANA_DIR}/mmpbsa_per_frame.csv" > "${ANA_DIR}/mmpbsa.log" 2>&1
    else
      MMPBSA.py -O \
        -i "${BASE_DIR}/inputs/mmpbsa.in" \
        -cp "${SYS_DIR}/complex.prmtop" \
        -rp "${SYS_DIR}/receptor.prmtop" \
        -lp "${SYS_DIR}/ligand.prmtop" \
        -y "${ANA_DIR}/prod_dry.nc" \
        -o "${ANA_DIR}/mmpbsa_FINAL_RESULTS.dat" \
        -eo "${ANA_DIR}/mmpbsa_per_frame.csv" > "${ANA_DIR}/mmpbsa.log" 2>&1
    fi
    cd "$BASE_DIR"
  done
done

# Aggregate all replicate metrics into compact summary JSON
python3 "${BASE_DIR}/aggregate_amber_results.py" --root "${BASE_DIR}"

# Package compact results (no multi-GB .nc trajectories) to return for manuscript update
tar -czf "${BASE_DIR}/tmem168_biowulf_md_results.tar.gz" \
  --exclude="*.nc" --exclude="*.rst7" --exclude="_MMPBSA_*" \
  --exclude="reference.frc" --exclude="hbond_clasp_series.dat" \
  -C "${BASE_DIR}" results/

echo "=== Analysis complete ==="
echo "Provide back EITHER:"
echo "  1) ${BASE_DIR}/tmem168_biowulf_md_results.tar.gz"
echo "  2) ${BASE_DIR}/results/tmem168_biowulf_md_summary.json"
