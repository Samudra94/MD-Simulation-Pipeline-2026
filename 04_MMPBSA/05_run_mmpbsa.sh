#!/usr/bin/env bash
# ==============================================================================
# Script: 05_run_mmpbsa.sh (v2.0.0)
# Purpose: Computes equilibrated second-half (e.g., 50-100 ns) MM-PBSA &
#          MM-GBSA effective binding enthalpies (DeltaH_eff; -T*DeltaS omitted).
# ==============================================================================
set -euo pipefail

TPR="${1:-../02_Simulation/md.tpr}"
XTC="${2:-../03_Analysis/md_center.xtc}"
TOP="${3:-../02_Simulation/topol.top}"
NDX="${4:-../01_Preparation/index.ndx}"
RECEPTOR_GROUP="${5:-1}"
LIGAND_GROUP="${6:-13}"
FF_LEAP="${FF_LEAP:-oldff/leaprc.ff03,leaprc.gaff}"
START_FRAME="${START_FRAME:-501}"
END_FRAME="${END_FRAME:-1001}"
INTERVAL="${INTERVAL:-5}"
SYS_NAME="${SYS_NAME:-Protein-Ligand_Complex}"

cat << EOF > mmpbsa.in
&general
  sys_name="${SYS_NAME}",
  startframe=${START_FRAME},
  endframe=${END_FRAME},
  interval=${INTERVAL},
  forcefields="${FF_LEAP}"
/
&gb
  igb=5, saltcon=0.150,
/
&pb
  istrng=0.150, fillratio=4.0
/
EOF

echo "Generated mmpbsa.in (frames ${START_FRAME}-${END_FRAME}, stride ${INTERVAL}, GB igb=5 + PB fillratio=4.0)."
echo "NOTE: Configurational entropy (-T*DeltaS) is NOT computed; report results strictly as effective enthalpy (DeltaH_eff)."

if ! mpirun -np 8 gmx_MMPBSA -O -i mmpbsa.in -cs "$TPR" -ci "$NDX" \
        -cg "$RECEPTOR_GROUP" "$LIGAND_GROUP" -ct "$XTC" -cp "$TOP" \
        -o FINAL_RESULTS_MMPBSA.dat -eo FINAL_RESULTS_MMPBSA.csv -nogui; then
    echo "WARNING: mpirun -np 8 failed; retrying with -np 4..."
    mpirun -np 4 gmx_MMPBSA -O -i mmpbsa.in -cs "$TPR" -ci "$NDX" \
        -cg "$RECEPTOR_GROUP" "$LIGAND_GROUP" -ct "$XTC" -cp "$TOP" \
        -o FINAL_RESULTS_MMPBSA.dat -eo FINAL_RESULTS_MMPBSA.csv -nogui
fi

echo "Done! Review FINAL_RESULTS_MMPBSA.dat and FINAL_RESULTS_MMPBSA.csv (DeltaH_eff only)."
