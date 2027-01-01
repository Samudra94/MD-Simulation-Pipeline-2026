#!/usr/bin/env python3
"""
01_topology_chemistry_gate.py — Forensic Ligand .itp Chemistry & Connectivity Gate (v2.0.0)

Catches the three most common silent ligand parameterization failures before MD runs:
  1. Disconnected molecular fragments (nComps != 1) via BFS over [ bonds ]
     (e.g., an unbonded hydroxyl oxygen drifting away across the box).
  2. Bogus sp triple-bond carbons (GAFF type 'c1') caused by feeding Polar-H-only
     PDBQT files into antechamber/acpype without nonpolar hydrogens.
  3. Non-neutral total partial charge (|qtot| > max_abs_charge) or wrong elemental
     formula vs. expected RDKit canonical SMILES (when --smiles is supplied).

Exit codes: 0 = PASS, 1 = FAIL.
"""
from __future__ import annotations

import argparse
from collections import Counter, deque
import json
import os
import sys
from typing import Dict, List, Optional, Tuple


def mass_to_element(mass: float) -> str:
    """Infer element symbol from atomic mass in GROMACS [ atoms ]."""
    if 0.8 <= mass < 2.5:
        return "H"
    if 6.5 <= mass < 7.5:
        return "Li"
    if 10.5 <= mass < 11.5:
        return "B"
    if 11.5 <= mass < 13.0:
        return "C"
    if 13.5 <= mass < 15.0:
        return "N"
    if 15.2 <= mass < 17.0:
        return "O"
    if 18.0 <= mass < 20.0:
        return "F"
    if 22.0 <= mass < 24.0:
        return "Na"
    if 23.5 <= mass < 25.0:
        return "Mg"
    if 30.0 <= mass < 31.6:
        return "P"
    if 31.6 <= mass < 33.5:
        return "S"
    if 34.5 <= mass < 36.8:
        return "Cl"
    if 38.5 <= mass < 40.5:
        return "K"
    if 78.0 <= mass < 81.5:
        return "Br"
    if 125.5 <= mass < 128.5:
        return "I"
    return "?"


def parse_itp(itp_path: str) -> Tuple[List[dict], List[Tuple[int, int]]]:
    """Parse [ atoms ] and [ bonds ] sections from a GROMACS ligand .itp file."""
    atoms: List[dict] = []
    bonds: List[Tuple[int, int]] = []
    section: Optional[str] = None
    with open(itp_path, encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = raw.split(";", 1)[0].strip()
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line[1:-1].strip().lower()
                continue
            parts = line.split()
            if section == "atoms" and len(parts) >= 8:
                try:
                    nr = int(parts[0])
                    atype = parts[1]
                    resname = parts[3]
                    aname = parts[4]
                    charge = float(parts[6])
                    mass = float(parts[7])
                except ValueError:
                    continue
                atoms.append({
                    "nr": nr,
                    "type": atype,
                    "resname": resname,
                    "name": aname,
                    "charge": charge,
                    "mass": mass,
                    "elem": mass_to_element(mass),
                })
            elif section == "bonds" and len(parts) >= 2:
                try:
                    i, j = int(parts[0]), int(parts[1])
                except ValueError:
                    continue
                bonds.append((i, j))
    return atoms, bonds


def count_connected_components(atom_nrs: List[int], bonds: List[Tuple[int, int]]) -> int:
    """Count covalent connected components via BFS."""
    if not atom_nrs:
        return 0
    adj: Dict[int, List[int]] = {n: [] for n in atom_nrs}
    valid = set(atom_nrs)
    for i, j in bonds:
        if i in valid and j in valid:
            adj[i].append(j)
            adj[j].append(i)
    seen = set()
    n_comps = 0
    for n in atom_nrs:
        if n in seen:
            continue
        n_comps += 1
        q = deque([n])
        seen.add(n)
        while q:
            u = q.popleft()
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    q.append(v)
    return n_comps


def hill_formula(counts: Counter) -> str:
    """Format elemental counts in Hill notation (C, H, then alphabetical)."""
    parts = []
    for elem in ("C", "H"):
        if counts.get(elem, 0) > 0:
            c = counts[elem]
            parts.append(f"{elem}{c if c > 1 else ''}")
    for elem in sorted(k for k in counts if k not in ("C", "H") and counts[k] > 0):
        c = counts[elem]
        parts.append(f"{elem}{c if c > 1 else ''}")
    return "".join(parts)


def expected_counts_from_smiles(smiles: str) -> Counter:
    """Compute exact all-atom elemental counts (with explicit H) via RDKit."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    mol_h = Chem.AddHs(mol)
    return Counter(atom.GetSymbol() for atom in mol_h.GetAtoms())


def audit_itp(
    itp_path: str,
    smiles: Optional[str] = None,
    max_abs_charge: float = 0.005,
    expected_charge: float = 0.0,
    allow_c1: bool = False,
) -> dict:
    """Run all chemistry & connectivity checks on a GROMACS ligand .itp file."""
    if not os.path.exists(itp_path):
        raise FileNotFoundError(f".itp file not found: {itp_path}")

    atoms, bonds = parse_itp(itp_path)
    failures: List[str] = []
    if not atoms:
        return {"itp": itp_path, "passed": False, "failures": ["No [ atoms ] entries parsed"]}

    atom_nrs = [a["nr"] for a in atoms]
    n_comps = count_connected_components(atom_nrs, bonds)
    qtot = sum(a["charge"] for a in atoms)
    c1_count = sum(1 for a in atoms if a["type"] == "c1")
    counts = Counter(a["elem"] for a in atoms)
    formula = hill_formula(counts)
    n_heavy = sum(v for k, v in counts.items() if k != "H")
    n_h = counts.get("H", 0)

    if n_comps != 1:
        failures.append(f"Disconnected ligand topology: nComps={n_comps} (expected 1)")
    if not allow_c1 and c1_count > 0:
        failures.append(f"Suspicious GAFF sp carbon type 'c1' count={c1_count} (possible Polar-H PDBQT input!)")
    if abs(qtot - expected_charge) > max_abs_charge:
        failures.append(f"Total charge mismatch: qtot={qtot:+.6f} vs expected {expected_charge:+.3f} (tol={max_abs_charge})")
    if counts.get("?", 0) > 0:
        failures.append(f"Unrecognized element masses detected: count={counts['?']}")

    exp_formula = None
    if smiles:
        exp_counts = expected_counts_from_smiles(smiles)
        exp_formula = hill_formula(exp_counts)
        if counts != exp_counts:
            failures.append(f"Formula mismatch: itp={formula} ({len(atoms)} atoms) vs SMILES={exp_formula} ({sum(exp_counts.values())} atoms)")

    return {
        "itp": itp_path,
        "resname": atoms[0]["resname"],
        "n_atoms": len(atoms),
        "n_heavy": n_heavy,
        "n_h": n_h,
        "n_bonds": len(bonds),
        "n_comps": n_comps,
        "c1_count": c1_count,
        "qtot": round(qtot, 6),
        "formula": formula,
        "expected_formula": exp_formula,
        "passed": len(failures) == 0,
        "failures": failures,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Forensic GROMACS ligand .itp chemistry & connectivity gate.")
    parser.add_argument("--itp", required=True, help="Path to ligand .itp file")
    parser.add_argument("--smiles", default=None, help="Expected ligand SMILES (requires RDKit)")
    parser.add_argument("--expected-charge", type=float, default=0.0, help="Expected formal net charge (default: 0.0)")
    parser.add_argument("--charge-tol", type=float, default=0.005, help="Allowed |qtot - expected| tolerance (default: 0.005)")
    parser.add_argument("--allow-c1", action="store_true", help="Allow GAFF 'c1' atoms (for genuine alkynes/nitriles)")
    parser.add_argument("--json", action="store_true", help="Emit JSON result")
    args = parser.parse_args(argv)

    res = audit_itp(
        args.itp,
        smiles=args.smiles,
        max_abs_charge=args.charge_tol,
        expected_charge=args.expected_charge,
        allow_c1=args.allow_c1,
    )
    if args.json:
        print(json.dumps(res, indent=2))
    else:
        status = "PASS" if res["passed"] else "FAIL"
        exp_note = f" (expected {res['expected_formula']})" if res.get("expected_formula") else ""
        print(
            f"[{status}] {res['itp']} | {res.get('resname','?')} | "
            f"{res.get('formula','?')}{exp_note} | atoms={res.get('n_atoms',0)} | "
            f"nComps={res.get('n_comps',0)} | c1={res.get('c1_count',0)} | qtot={res.get('qtot',0.0):+.6f}"
        )
        for msg in res["failures"]:
            print(f"  - ERROR: {msg}")
    return 0 if res["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
