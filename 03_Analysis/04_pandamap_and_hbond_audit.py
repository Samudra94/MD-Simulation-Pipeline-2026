#!/usr/bin/env python3
"""
04_pandamap_and_hbond_audit.py — PandaMap Dynamic Occupancy + MDAnalysis H-Bond Audit (v2.0.0)

Solves two real-world pitfalls in dynamic interaction analysis:
  1. GROMACS exports ligands as ATOM records (missing element columns), causing PandaMap
     to miss HETATM ligands. This script writes a HETATM copy with exact elements parsed
     from the ligand .itp atomic masses.
  2. PandaMap's Rust trajectory engine uses distance-only (<= 3.5 A) polar/H-bond detection
     (ignoring --strict-hbond-geometry for trajectories), and GROMACS 2025.2 gmx hbond
     ignores lowercase GAFF atom types (oh/os/o). This script automatically cross-checks
     every PandaMap hydrogen_bonds row against MDAnalysis exact D-A <= 3.5 A AND
     D-H-A >= 150 deg geometry using the .itp covalent [ bonds ] graph.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd

# Allow importing mass_to_element / parse_itp from 01_Preparation if present
_PREP_DIR = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "01_Preparation"))
if _PREP_DIR not in sys.path:
    sys.path.insert(0, _PREP_DIR)

from importlib import import_module

_gate = import_module("01_topology_chemistry_gate")


def prep_hetatm_pdb(src_pdb: str, dst_pdb: str, lig_resn: str, itp_elems: Dict[str, str]) -> int:
    n_het = 0
    with open(src_pdb, encoding="utf-8", errors="ignore") as fi, open(dst_pdb, "w", encoding="utf-8", newline="\n") as fo:
        for ln in fi:
            if ln.startswith(("ATOM  ", "HETATM")):
                resn = ln[17:20].strip()
                aname = ln[12:16].strip()
                elem = ln[76:78].strip()
                if not elem:
                    if resn == lig_resn and itp_elems.get(aname, "?") != "?":
                        elem = itp_elems[aname]
                    else:
                        elem = next((ch.upper() for ch in aname if ch.isalpha()), "C")
                base = ln.rstrip("\r\n")
                if len(base) < 78:
                    base = base.ljust(76) + f"{elem:>2s}"
                if resn == lig_resn:
                    base = "HETATM" + base[6:]
                    n_het += 1
                fo.write(base + "\n")
            else:
                fo.write(ln)
    return n_het


def cross_check_hbonds_mda(
    pdb_path: str,
    xtc_path: str,
    lig_resn: str,
    lig_bonds_0based: List[Tuple[int, int]],
    occ_df: pd.DataFrame,
    min_occ: float = 10.0,
) -> pd.DataFrame:
    import MDAnalysis as mda
    from scipy.spatial.distance import cdist

    hb_rows = occ_df[(occ_df["interaction_type"] == "hydrogen_bonds") & (occ_df["occupancy_pct"] >= min_occ)]
    if hb_rows.empty:
        return pd.DataFrame()

    u = mda.Universe(pdb_path, xtc_path)
    lig_all = u.select_atoms(f"resname {lig_resn}")
    lig_on_idx = [i for i, a in enumerate(lig_all) if a.name.startswith(("O", "N"))]
    lig_donors: List[Tuple[int, int]] = []
    for i, j in lig_bonds_0based:
        if i < len(lig_all) and j < len(lig_all):
            if i in lig_on_idx and lig_all[j].name.startswith("H"):
                lig_donors.append((i, j))
            elif j in lig_on_idx and lig_all[i].name.startswith("H"):
                lig_donors.append((j, i))

    prot_on = u.select_atoms("protein and (name O* or name N*)")
    prot_h = u.select_atoms("protein and name H*")
    u.trajectory[0]
    dp0 = cdist(prot_on.positions, prot_h.positions)
    prot_donors = [(oi, int(hi)) for oi in range(len(prot_on)) for hi in np.where(dp0[oi] <= 1.15)[0]]

    target_res = sorted(set(int(r["resnum"]) for _, r in hb_rows.iterrows()))
    res_to_pon = {rn: [i for i, a in enumerate(prot_on) if int(a.resid) == rn] for rn in target_res}
    res_to_pdon = {rn: [(oi, hi) for oi, hi in prot_donors if int(prot_on[oi].resid) == rn] for rn in target_res}
    stats = {rn: {"d35": [], "a120": [], "a150": [], "ang": [], "t_ns": []} for rn in target_res}

    for ts in u.trajectory:
        lp, pp_on, pp_h = lig_all.positions, prot_on.positions, prot_h.positions
        t_ns = ts.time / 1000.0
        for rn in target_res:
            hit35 = hit120 = hit150 = False
            best_a = 0.0
            for lo, lh in lig_donors:
                D, H = lp[lo], lp[lh]
                for pi in res_to_pon[rn]:
                    A = pp_on[pi]
                    if float(np.linalg.norm(A - D)) <= 3.5:
                        hit35 = True
                        v1, v2 = D - H, A - H
                        ang = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0))))
                        best_a = max(best_a, ang)
                        if ang >= 120.0: hit120 = True
                        if ang >= 150.0: hit150 = True
            for pi, ph in res_to_pdon[rn]:
                D, H = pp_on[pi], pp_h[ph]
                for lo in lig_on_idx:
                    A = lp[lo]
                    if float(np.linalg.norm(A - D)) <= 3.5:
                        hit35 = True
                        v1, v2 = D - H, A - H
                        ang = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0))))
                        best_a = max(best_a, ang)
                        if ang >= 120.0: hit120 = True
                        if ang >= 150.0: hit150 = True
            for pi in res_to_pon[rn]:
                for lo in lig_on_idx:
                    if float(np.linalg.norm(pp_on[pi] - lp[lo])) <= 3.5:
                        hit35 = True
            stats[rn]["d35"].append(hit35)
            stats[rn]["a120"].append(hit120)
            stats[rn]["a150"].append(hit150)
            stats[rn]["t_ns"].append(t_ns)
            if hit35:
                stats[rn]["ang"].append(best_a)

    out_rows = []
    for _, r in hb_rows.iterrows():
        rn = int(r["resnum"])
        st = stats[rn]
        pm_pct = float(r["occupancy_pct"])
        d35 = 100.0 * float(np.mean(st["d35"]))
        a120 = 100.0 * float(np.mean(st["a120"]))
        a150 = 100.0 * float(np.mean(st["a150"]))
        m50 = np.asarray(st["t_ns"]) >= 50.0
        a150_50 = 100.0 * float(np.mean(np.asarray(st["a150"])[m50])) if np.any(m50) else a150
        verdict = (
            "TRUE H-BOND (>=150 deg)" if a150 >= 0.5 * pm_pct
            else ("WEAK/BENT POLAR CONTACT" if d35 >= 0.5 * pm_pct else "CHECK_GEOMETRY")
        )
        out_rows.append({
            "Residue": f"{r['residue']}{rn}",
            "Lig_Atom": r["ligand_atom"],
            "Prot_Atom": r["protein_atom"],
            "PM_Occ_0_100_%": round(pm_pct, 1),
            "PM_MeanDist_A": round(float(r["mean_dist_A"]), 2),
            "MDA_d35_0_100_%": round(d35, 1),
            "MDA_ang120_0_100_%": round(a120, 1),
            "MDA_ang150_0_100_%": round(a150, 1),
            "MDA_ang150_50_100_%": round(a150_50, 1),
            "MDA_MeanAng_deg": round(float(np.mean(st["ang"])) if st["ang"] else 0.0, 1),
            "Verdict": verdict,
        })
    return pd.DataFrame(out_rows)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Run PandaMap dynamic occupancy + MDAnalysis H-bond angle audit.")
    parser.add_argument("--pdb", required=True, help="Dry complex PDB")
    parser.add_argument("--xtc", required=True, help="Dry complex XTC")
    parser.add_argument("--itp", required=True, help="Ligand .itp topology")
    parser.add_argument("--ligand", required=True, help="Ligand residue name (e.g., MOL, UNL, CAT)")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--title", default="Dynamic 2D Interaction Map", help="Plot title")
    parser.add_argument("--min-occupancy", type=float, default=20.0, help="Min occupancy (%%) for 2D map")
    parser.add_argument("--every", default="50ns", help="Snapshot interval for PandaMap (default: 50ns)")
    parser.add_argument("--dpi", type=int, default=300, help="PNG DPI (default: 300)")
    parser.add_argument("--pandamap-bin", default="pandamap", help="Path to pandamap executable")
    args = parser.parse_args(argv)

    os.makedirs(args.outdir, exist_ok=True)
    atoms, bonds = _gate.parse_itp(args.itp)
    itp_elems = {a["name"]: a["elem"] for a in atoms}
    bonds_0 = [(i - 1, j - 1) for i, j in bonds]

    het_pdb = os.path.join(args.outdir, "complex_dry_HETATM.pdb")
    n_het = prep_hetatm_pdb(args.pdb, het_pdb, args.ligand, itp_elems)
    if n_het != len(atoms):
        raise ValueError(f"Ligand atom count mismatch: PDB {args.ligand}={n_het} vs ITP={len(atoms)}")

    pm_out = os.path.join(args.outdir, "pandamap_out")
    os.makedirs(pm_out, exist_ok=True)
    cmd = [
        args.pandamap_bin, het_pdb, "--traj", args.xtc, "--ligand", args.ligand,
        "--every", args.every, "--outdir", pm_out, "--min-occupancy", str(args.min_occupancy),
        "--dpi", str(args.dpi), "--strict-hbond-geometry", "--title", args.title,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"PandaMap failed (rc={res.returncode}):\n{res.stderr[-800:]}")

    occ_df = pd.read_csv(os.path.join(pm_out, "contact_occupancy.csv"))
    audit_df = cross_check_hbonds_mda(args.pdb, args.xtc, args.ligand, bonds_0, occ_df)
    audit_csv = os.path.join(args.outdir, "PandaMap_vs_MDAnalysis_Audit.csv")
    audit_df.to_csv(audit_csv, index=False)

    man = json.load(open(os.path.join(pm_out, "engine_manifest.json"), encoding="utf-8"))
    print(f"[OK] PandaMap analyzed {man['n_frames']} frames in {man['elapsed_sec']:.3f}s -> {pm_out}")
    print(f"[OK] MDAnalysis H-bond angle audit ({len(audit_df)} polar rows >=10%) -> {audit_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
