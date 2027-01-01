#!/usr/bin/env bash
# ==============================================================================
# Script: 02a_run_soluble_MD.sh (v2.0.0)
# Type: PROTEIN IN WATER (EM -> NVT -> NPT -> LINCS=0 gate -> Production)
# ==============================================================================
set -euo pipefail

SYS_NAME="${1:-step5_input}"
TOP="${2:-topol.top}"
MDP_DIR="${3:-mdp_templates/soluble}"
NTOMP="${4:-8}"
USE_GPU="${USE_GPU:-0}" # Set USE_GPU=1 for full GPU offload

GPU_FLAGS=""
if [ "$USE_GPU" = "1" ]; then
    GPU_FLAGS="-ntmpi 1 -pin on -nb gpu -pme gpu -pmefft gpu -bonded gpu -update gpu"
fi

echo "1. Energy Minimization"
gmx grompp -f "${MDP_DIR}/minimization.mdp" -c "${SYS_NAME}.pdb" -p "${TOP}" -o em.tpr -maxwarn 1
gmx mdrun -v -deffnm em -ntomp "$NTOMP"

echo "2. NVT Equilibration"
gmx grompp -f "${MDP_DIR}/nvt.mdp" -c em.gro -r em.gro -p "${TOP}" -o nvt.tpr -maxwarn 1
gmx mdrun -v -deffnm nvt -ntomp "$NTOMP" $GPU_FLAGS
NVT_LINCS=$(grep -c "LINCS WARNING" nvt.log || true)
echo "  [PREFLIGHT] nvt.log LINCS WARNINGS = $NVT_LINCS"
[ "$NVT_LINCS" -eq 0 ] || { echo "ERROR: LINCS warnings in nvt.log!"; exit 1; }

echo "3. NPT Equilibration"
gmx grompp -f "${MDP_DIR}/npt.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p "${TOP}" -o npt.tpr -maxwarn 1
gmx mdrun -v -deffnm npt -ntomp "$NTOMP" $GPU_FLAGS
NPT_LINCS=$(grep -c "LINCS WARNING" npt.log || true)
echo "  [PREFLIGHT] npt.log LINCS WARNINGS = $NPT_LINCS"
[ "$NPT_LINCS" -eq 0 ] || { echo "ERROR: LINCS warnings in npt.log!"; exit 1; }

echo "4. Production MD"
gmx grompp -f "${MDP_DIR}/production.mdp" -c npt.gro -t npt.cpt -p "${TOP}" -o md.tpr -maxwarn 1
gmx mdrun -v -deffnm md -ntomp "$NTOMP" $GPU_FLAGS
echo "Production MD complete!"
