#!/usr/bin/env bash
# ==============================================================================
# Script: 03_center_pbc.sh (v2.0.0)
# Purpose: Centers PBC-wrapped trajectories, verifies periodic-image clearance
#          (gmx mindist -pi), and exports dry solute-only archive files.
# ==============================================================================
set -euo pipefail

TPR="${1:-md.tpr}"
XTC="${2:-md.xtc}"
NDX="${3:-../01_Preparation/index.ndx}"
OUT="${4:-md_center.xtc}"
SYS_LABEL="${5:-complex}"
COMPLEX_GRP="${COMPLEX_GRP:-Protein_LIG}"

echo "Step 1: Centering and making molecules whole (compact unit cell)..."
printf "Protein\nSystem\n" | gmx trjconv -s "$TPR" -f "$XTC" -n "$NDX" -o "$OUT" -pbc mol -center -ur compact

echo "Step 2: Checking minimum distance to periodic image (box-size safety gate)..."
printf "%s\n" "$COMPLEX_GRP" | gmx mindist -s "$TPR" -f "$OUT" -n "$NDX" -pi -od mindist_pi.xvg

echo "Step 3: Exporting dry solute-only trajectory/topology for archiving & PandaMap..."
printf "Protein\n%s\n" "$COMPLEX_GRP" | gmx trjconv -s "$TPR" -f "$OUT" -n "$NDX" -o "${SYS_LABEL}_dry.xtc" -pbc mol -center -ur compact
printf "%s\n" "$COMPLEX_GRP" | gmx trjconv -s "$TPR" -f "$OUT" -n "$NDX" -o "${SYS_LABEL}_dry.pdb" -dump 0
printf "%s\n" "$COMPLEX_GRP" | gmx convert-tpr -s "$TPR" -n "$NDX" -o "${SYS_LABEL}_dry.tpr"

echo "Done! Centered: $OUT | Dry archive: ${SYS_LABEL}_dry.{pdb,xtc,tpr} | Box check: mindist_pi.xvg"
