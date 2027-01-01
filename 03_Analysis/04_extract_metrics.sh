#!/usr/bin/env bash
# ==============================================================================
# Script: 04_extract_metrics.sh (v2.0.0)
# Purpose: Extracts protein & ligand RMSD, C-alpha RMSF, Rg, protein + ligand
#          free/complex SASA, contacts, and 2D PCA FEL (with GROMACS 2025.2
#          two-group stdin fix for gmx covar).
# ==============================================================================
set -euo pipefail

TPR="${1:-md.tpr}"
XTC="${2:-md_center.xtc}"
NDX="${3:-../01_Preparation/index.ndx}"
LIG_GRP="${4:-13}"
PROT_GRP="${5:-1}"
COMPLEX_GRP="${COMPLEX_GRP:-Protein_LIG}"

echo "1. Protein Backbone RMSD (nm, time in ns)..."
printf "Backbone\nBackbone\n" | gmx rms -s "$TPR" -f "$XTC" -n "$NDX" -o rmsd_backbone.xvg -tu ns

echo "2. Ligand Backbone-Fit RMSD (nm, time in ns)..."
printf "Backbone\n%s\n" "$LIG_GRP" | gmx rms -s "$TPR" -f "$XTC" -n "$NDX" -o rmsd_ligand.xvg -tu ns

echo "3. Per-Residue C-alpha RMSF (nm)..."
printf "C-alpha\n" | gmx rmsf -s "$TPR" -f "$XTC" -n "$NDX" -o rmsf_ca.xvg -res

echo "4. Radius of Gyration (nm)..."
printf "Protein\n" | gmx gyrate -s "$TPR" -f "$XTC" -n "$NDX" -o gyrate.xvg

echo "5. SASA (protein, isolated ligand, and bound ligand inside complex)..."
gmx sasa -s "$TPR" -f "$XTC" -n "$NDX" -surface 'group Protein' -output 'group Protein' -o sasa_protein.xvg
gmx sasa -s "$TPR" -f "$XTC" -n "$NDX" -surface "$LIG_GRP" -output "$LIG_GRP" -o sasa_ligand_free.xvg
# NOTE: gmx sasa writes col 1 = Total (-surface) and col 2 = ligand (-output)!
gmx sasa -s "$TPR" -f "$XTC" -n "$NDX" -surface "group ${COMPLEX_GRP}" -output "$LIG_GRP" -o sasa_ligand_complex.xvg

echo "6. Minimum Distance & Heavy-Atom Contacts (< 0.4 nm)..."
printf "%s\n%s\n" "$PROT_GRP" "$LIG_GRP" | gmx mindist -s "$TPR" -f "$XTC" -n "$NDX" -od mindist.xvg -on contact_num.xvg -d 0.4

echo "7. 2D PCA Essential Dynamics (note TWO 'C-alpha' prompts for gmx covar!)..."
printf "C-alpha\nC-alpha\n" | gmx covar -s "$TPR" -f "$XTC" -n "$NDX" -o eigenvalues.xvg -v eigenvectors.trr
printf "C-alpha\nC-alpha\n" | gmx anaeig -s "$TPR" -f "$XTC" -n "$NDX" -v eigenvectors.trr -first 1 -last 2 -2d pca_2d.xvg

echo "Done! Note: For GAFF ligands on GROMACS 2025.2, run 04_pandamap_and_hbond_audit.py for angle-verified H-bonds."
