#!/usr/bin/env bash
# ==============================================================================
# Script: 01_verify_and_prepare.sh (v2.0.0)
# Purpose: Verifies system coordinates, topology, ligand chemistry (connectivity,
#          sp/c1 artifact check, charge neutrality, optional RDKit formula match),
#          and creates index.ndx with a verified [ Protein_LIG ] group.
# ==============================================================================
set -euo pipefail

COMPLEX_PDB="${1:-step5_input.pdb}"
TOPOLOGY="${2:-topol.top}"
LIGAND_NAME="${3:-MOL}"       # Residue name of ligand in PDB (e.g., MOL, LIG, UNL)
LIGAND_ITP="${4:-ligand.itp}" # Optional ligand .itp for forensic chemistry gate
LIGAND_SMILES="${5:-}"        # Optional canonical SMILES for RDKit formula check
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "---------------------------------------------------"
echo "1. Checking Coordinate File ($COMPLEX_PDB)"
echo "---------------------------------------------------"
if [ ! -f "$COMPLEX_PDB" ]; then
    echo "ERROR: $COMPLEX_PDB not found!"
    exit 1
fi

LIG_COUNT=$(awk -v res="$LIGAND_NAME" '($1=="ATOM" || $1=="HETATM") && substr($0,18,3)==sprintf("%-3s",res) {c++} END {print c+0}' "$COMPLEX_PDB")
if [ "$LIG_COUNT" -eq 0 ]; then
    # Fallback loose match for non-standard PDB column spacing
    LIG_COUNT=$(grep -E "^(ATOM|HETATM)" "$COMPLEX_PDB" | grep -c "$LIGAND_NAME" || true)
fi
if [ "$LIG_COUNT" -eq 0 ]; then
    echo "ERROR: Ligand '$LIGAND_NAME' is missing from $COMPLEX_PDB."
    exit 1
fi
echo "SUCCESS: Found $LIG_COUNT atoms for ligand '$LIGAND_NAME' in $COMPLEX_PDB."

echo ""
echo "---------------------------------------------------"
echo "2. Checking Topology File ($TOPOLOGY)"
echo "---------------------------------------------------"
if [ ! -f "$TOPOLOGY" ]; then
    echo "ERROR: $TOPOLOGY not found!"
    exit 1
fi
if ! grep -qiE "(ligand_h|${LIGAND_NAME})" "$TOPOLOGY"; then
    echo "ERROR: Neither '$LIGAND_NAME' nor 'ligand_h' found in $TOPOLOGY!"
    exit 1
fi
echo "SUCCESS: Ligand entry present in $TOPOLOGY."

if [ -f "$LIGAND_ITP" ] && command -v python3 >/dev/null 2>&1; then
    echo ""
    echo "---------------------------------------------------"
    echo "3. Running Ligand Topology Chemistry Gate ($LIGAND_ITP)"
    echo "---------------------------------------------------"
    if [ -n "$LIGAND_SMILES" ]; then
        python3 "${SCRIPT_DIR}/01_topology_chemistry_gate.py" --itp "$LIGAND_ITP" --smiles "$LIGAND_SMILES"
    else
        python3 "${SCRIPT_DIR}/01_topology_chemistry_gate.py" --itp "$LIGAND_ITP"
    fi
else
    echo "NOTE: Skipping chemistry gate (provide existing ligand .itp and python3 to enable)."
fi

echo ""
echo "---------------------------------------------------"
echo "4. Generating Standard Index File (index.ndx)"
echo "---------------------------------------------------"
if command -v gmx >/dev/null 2>&1; then
    LIG_IDX=$(printf 'q\n' | gmx make_ndx -f "$COMPLEX_PDB" -o _tmp_probe.ndx 2>/dev/null \
        | awk -v res="$LIGAND_NAME" '$2 == res {print $1; exit}')
    if [ -n "$LIG_IDX" ]; then
        MAX_IDX=$(grep -c '^\[' _tmp_probe.ndx)
        printf "1 | %s\nname %s Protein_LIG\nq\n" "$LIG_IDX" "$MAX_IDX" | gmx make_ndx -f "$COMPLEX_PDB" -o index.ndx >/dev/null
        rm -f _tmp_probe.ndx
        echo "$LIG_IDX" > lig_grp.txt
        echo "SUCCESS: Built index.ndx with [ Protein_LIG ] and saved ligand group index ($LIG_IDX) to lig_grp.txt."
    else
        rm -f _tmp_probe.ndx
        echo "WARNING: Could not auto-detect group '$LIGAND_NAME' in gmx make_ndx; generating default index.ndx."
        printf "q\n" | gmx make_ndx -f "$COMPLEX_PDB" -o index.ndx >/dev/null
    fi
else
    echo "WARNING: 'gmx' not found in PATH; skipped index.ndx generation."
fi

echo "Preparation checks passed! You can proceed to 02_Simulation."
