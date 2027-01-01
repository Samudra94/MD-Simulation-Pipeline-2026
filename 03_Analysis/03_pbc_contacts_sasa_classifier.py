#!/usr/bin/env python3
"""
03_pbc_contacts_sasa_classifier.py — Quantitative MD Stability, Buried SASA & Classification (v2.0.0)

Fixes two frequent post-processing errors:
  1. gmx sasa column mix-up: '-surface Protein_LIG -output LIG' outputs Total surface
     in col 1 and bound ligand SASA in col 2 (col -1). This script always uses col -1
     and asserts bound_sasa <= free_sasa * 1.05.
  2. Ambiguous qualitative labels: applies explicit non-overlapping numeric thresholds:
       - Pocket-Retained:    BB-fit <= 5.0 A, native contacts >= 70%, 0 jumps > 10 A
       - Intra-Pocket Shift: BB-fit >  5.0 A, native contacts >= 50%, 0 jumps > 10 A
       - Non-Bound:          native contacts < 20%
       - Marginal / Drift:   otherwise
"""
from __future__ import annotations

import argparse
import json
import os
from typing import Optional
import numpy as np


def read_xvg(path: str) -> np.ndarray:
    rows = []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            s = ln.strip()
            if not s or s[0] in ("#", "@"):
                continue
            try:
                rows.append([float(x) for x in s.split()])
            except ValueError:
                continue
    if not rows:
        raise ValueError(f"No numeric rows parsed from {path}")
    return np.asarray(rows, dtype=float)


def compute_buried_sasa_pct(sf: np.ndarray, sc: np.ndarray, t_start_ns: float = 50.0) -> float:
    """Compute mean buried ligand SASA % over [t_start_ns, end] using col -1 (-output group)."""
    if sf.ndim != 2 or sc.ndim != 2 or sf.shape[1] < 2 or sc.shape[1] < 3:
        raise ValueError(f"Unexpected SASA array shapes: free={sf.shape}, complex={sc.shape}")
    if len(sf) != len(sc):
        raise ValueError(f"SASA frame count mismatch: free={len(sf)} vs complex={len(sc)}")
    t_ns = sf[:, 0] / 1000.0 if sf[:, 0].max() > 500.0 else sf[:, 0]
    mask = t_ns >= t_start_ns
    if not np.any(mask):
        mask = np.ones(len(t_ns), dtype=bool)
    s_free = sf[mask, -1]
    s_bound = sc[mask, -1]
    if not np.all(s_bound <= s_free * 1.05):
        raise AssertionError(
            f"SASA column error: bound mean={s_bound.mean():.3f} > free mean={s_free.mean():.3f} nm^2"
        )
    return float(np.mean(100.0 * (1.0 - s_bound / np.maximum(s_free, 1e-6))))


def classify_stability(bb_fit_a: float, nat_contact_frac: float, jumps_gt10a: int) -> str:
    if nat_contact_frac < 0.20:
        return "Non-Bound (<20% contacts)"
    if bb_fit_a <= 5.0 and nat_contact_frac >= 0.70 and jumps_gt10a == 0:
        return "Pocket-Retained (<=5.0 A, >=70% cont.)"
    if nat_contact_frac >= 0.50 and jumps_gt10a == 0:
        return "Intra-Pocket Shift (>5.0 A, >=50% cont.)"
    return "Marginal / Drift (flag)"


def compute_native_contacts_mda(pdb_path: str, xtc_path: str, lig_sel: str, t_start_ns: float = 50.0) -> dict:
    import MDAnalysis as mda
    from MDAnalysis.analysis import rms
    from scipy.spatial.distance import cdist

    u = mda.Universe(pdb_path, xtc_path)
    prot_h = u.select_atoms("protein and not name H*")
    lig_h = u.select_atoms(f"({lig_sel}) and not name H*")
    bb = u.select_atoms("protein and backbone")
    u.trajectory[0]
    d0 = cdist(lig_h.positions, prot_h.positions)
    pairs0 = np.argwhere(d0 <= 5.0)
    if len(pairs0) == 0:
        return {"nat_contact_frac": 0.0, "n_pairs0": 0, "self_fit_a": float("nan"), "poc_disp_a": float("nan")}

    ref_lig0 = lig_h.positions.copy()
    bb0 = bb.positions.copy()
    nat_list, sf_list, disp_list = [], [], []
    for ts in u.trajectory:
        if ts.time / 1000.0 < t_start_ns - 1e-6:
            continue
        dmat = cdist(lig_h.positions, prot_h.positions)
        kept = int(np.sum(dmat[pairs0[:, 0], pairs0[:, 1]] <= 5.0))
        nat_list.append(kept / len(pairs0))
        sf_list.append(rms.rmsd(lig_h.positions, ref_lig0, superposition=True))
        rot, _ = rms.rotation_matrix(bb.positions - bb.positions.mean(0), bb0 - bb0.mean(0))
        lp_al = (lig_h.positions - bb.positions.mean(0)) @ rot.T + bb0.mean(0)
        disp_list.append(float(np.linalg.norm(lp_al.mean(0) - ref_lig0.mean(0))))
    return {
        "nat_contact_frac": float(np.mean(nat_list)),
        "n_pairs0": int(len(pairs0)),
        "self_fit_a": float(np.mean(sf_list)),
        "poc_disp_a": float(np.mean(disp_list)),
    }


def main(argv: Optional[list] = None) -> int:
    parser = argparse.ArgumentParser(description="Compute buried SASA%, block drift, native contacts & classification.")
    parser.add_argument("--dir", required=True, help="Simulation directory containing .xvg files")
    parser.add_argument("--pdb", default=None, help="Dry complex PDB for native-contact calculation")
    parser.add_argument("--xtc", default=None, help="Dry complex XTC for native-contact calculation")
    parser.add_argument("--lig-sel", default="resname MOL", help="MDAnalysis ligand selection (default: 'resname MOL')")
    parser.add_argument("--t-start-ns", type=float, default=50.0, help="Equilibration cutoff in ns (default: 50.0)")
    parser.add_argument("--min-pi-tol", type=float, default=1.0, help="Minimum periodic-image clearance in nm")
    parser.add_argument("--out-json", default=None, help="Optional JSON output path")
    args = parser.parse_args(argv)

    rb = read_xvg(os.path.join(args.dir, "rmsd_backbone.xvg"))
    rl = read_xvg(os.path.join(args.dir, "rmsd_ligand.xvg"))
    t_ns = rl[:, 0] / 1000.0 if rl[:, 0].max() > 500.0 else rl[:, 0]
    lig_a = rl[:, 1] * 10.0
    bb_a = rb[:, 1] * 10.0
    t_mid = 0.5 * (args.t_start_ns + float(t_ns.max()))
    m50 = t_ns >= args.t_start_ns
    m_b1 = (t_ns >= args.t_start_ns) & (t_ns < t_mid)
    m_b2 = t_ns >= t_mid
    jumps10 = int(np.sum(np.abs(np.diff(lig_a)) > 10.0))

    summary = {
        "n_frames": int(len(rl)),
        "prot_bb_rmsd_A": round(float(np.mean(bb_a[m50])), 2),
        "lig_bbfit_rmsd_A": round(float(np.mean(lig_a[m50])), 2),
        "lig_bbfit_sd_A": round(float(np.std(lig_a[m50])), 2),
        "lig_block1_A": round(float(np.mean(lig_a[m_b1])), 2),
        "lig_block2_A": round(float(np.mean(lig_a[m_b2])), 2),
        "lig_max_A": round(float(np.max(lig_a)), 2),
        "jumps_gt10A": jumps10,
    }

    pi_p = os.path.join(args.dir, "mindist_pi.xvg")
    if os.path.exists(pi_p):
        mpi = read_xvg(pi_p)
        min_pi = float(mpi[:, 1].min())
        summary["mindist_pi_min_nm"] = round(min_pi, 3)
        if min_pi < args.min_pi_tol:
            raise AssertionError(f"Periodic-image violation: min={min_pi:.3f} nm < {args.min_pi_tol:.3f} nm")

    sf_p = os.path.join(args.dir, "sasa_ligand_free.xvg")
    sc_p = os.path.join(args.dir, "sasa_ligand_complex.xvg")
    if os.path.exists(sf_p) and os.path.exists(sc_p):
        summary["buried_sasa_pct"] = round(compute_buried_sasa_pct(read_xvg(sf_p), read_xvg(sc_p), args.t_start_ns), 2)

    if args.pdb and args.xtc:
        nc = compute_native_contacts_mda(args.pdb, args.xtc, args.lig_sel, args.t_start_ns)
        summary.update({k: (round(v, 3) if isinstance(v, float) else v) for k, v in nc.items()})
        summary["classification"] = classify_stability(summary["lig_bbfit_rmsd_A"], nc["nat_contact_frac"], jumps10)

    print(json.dumps(summary, indent=2))
    if args.out_json:
        open(args.out_json, "w", encoding="utf-8", newline="\n").write(json.dumps(summary, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
