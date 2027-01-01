# Troubleshooting Guide (v2.0.0)

## 1. The Disappearing Ligand (CHARMM-GUI output)
**Symptom:** `gmx grompp` complains about missing molecules, or the ligand is absent from `topol.top` / `step5_input.pdb`.
**Fix:** Open `step5_input.pdb` in PyMOL/VMD immediately after download and run `01_Preparation/01_verify_and_prepare.sh`. If the ligand is missing, re-run the CHARMM-GUI Ligand Reader module before minimization.

## 2. Trajectory Naming Mismatches
**Symptom:** Post-processing scripts fail with `File md.xtc not found`.
**Fix:** CHARMM-GUI wrapper scripts emit `step7_production.xtc`, whereas standard `gmx mdrun -deffnm md` emits `md.xtc`. Standardize filenames to `md.xtc` before running `03_Analysis/`.

## 3. Jumping or Broken Protein / Ligand (PBC Artifacts)
**Symptom:** The complex jumps across box edges or splits apart during visualization.
**Fix:** Run `03_Analysis/03_center_pbc.sh` (`-center -pbc mol -ur compact`) first and inspect `mindist_pi.xvg` (see Section 11 below) to confirm it is purely visual wrapping rather than a real periodic-image collision.

## 4. "System Exploded" (`LINCS WARNING`)
**Symptom:** `mdrun` emits `LINCS WARNING` messages and crashes with a segfault or `1-4 interaction` error.
**Fix:**
1. Verify Energy Minimization converged with a negative potential energy (`potential.xvg`).
2. Lower equilibration timestep `dt` from `0.002` to `0.001` ps if needed.
3. Both `02a_run_soluble_MD.sh` and `02_gpu_queue_orchestrator.py` abort automatically if `LINCS WARNING != 0` in `nvt.log` or `npt.log`.

## 5. "No default TIP3P / Water model not found"
**Symptom:** `pdb2gmx` fails on water topology selection.
**Fix:** Match the water model to the force field (e.g., `TIP3P` for AMBER/CHARMM).

## 6. Silent Polar-H Chemistry Defects (`c1` carbons & `nComps > 1` fragments)
**Symptom:** Simulation runs without crashing, yet the ligand formula is missing nonpolar hydrogens (e.g., `C29H1O1` instead of `C29H48O`), contains bogus GAFF `sp` triple-bond carbons (`c1`), or has a disconnected atom (`nComps = 2`) floating tens of Å away from the molecule.
**Cause:** Feeding a **Polar-H-only AutoDock Vina `.pdbqt`** file directly into `antechamber`/`acpype`.
**Fix:** Always build ligand topologies from RDKit/OpenBabel **all-atom 3D structures with explicit hydrogens** (`AM1-BCC` or `CGenFF`), and run:
```bash
python3 01_Preparation/01_topology_chemistry_gate.py --itp ligand.itp --smiles "<SMILES>"
```
Exit code must be `0` (`nComps=1`, `c1=0`, exact formula & charge match) before starting MD.

## 7. `gmx sasa` Negative Buried SASA (Column Mix-Up)
**Symptom:** Calculated buried ligand SASA turns out wildly negative (e.g., `-2000%`).
**Cause:** Running `gmx sasa -surface 'group Protein_LIG' -output <lig_grp>` writes **total complex surface area** to column 1 (`[:, 1]`) and **bound ligand SASA** to column 2 (`[:, -1]`). Reading column 1 divides the entire protein+ligand area by free-ligand area.
**Fix:** Always use `col -1` (`sc[:, -1]`). `03_Analysis/03_pbc_contacts_sasa_classifier.py` enforces this and asserts `bound <= free * 1.05`.

## 8. `gmx covar` Stdin Crash (`Cannot read from input`)
**Symptom:** Automated PCA fails during post-processing with `Fatal error: Cannot read from input`.
**Cause:** `gmx covar` prompts **twice** — once for least-squares fit group and once for covariance calculation group. Piping `'C-alpha\n'` only once crashes at the second prompt.
**Fix:** Pipe `'C-alpha\nC-alpha\n'` (already fixed in `04_extract_metrics.sh` and `02_gpu_queue_orchestrator.py`).

## 9. `GROMACS 2025.2` `gmx hbond` Ignores Lowercase GAFF Atom Types
**Symptom:** `gmx hbond` reports `0` H-bonds for a GAFF/ACPYPE ligand even when clear hydroxyl/carbonyl H-bonds exist.
**Cause:** `GROMACS 2025.2` `gmx hbond` fails to recognize lowercase GAFF donor/acceptor atom types (`oh`, `os`, `o`, `nh`, `na`).
**Fix:** Compute H-bonds independently with `MDAnalysis` using the `.itp` `[ bonds ]` covalent graph (`03_Analysis/04_pandamap_and_hbond_audit.py`).

## 10. `PandaMap 4.18.0` Pitfalls: `ATOM` vs `HETATM` & Distance-Only H-Bonds
**Symptom A:** `PandaMap` fails with `No ligand (HETATM) found`.
**Cause:** `gmx trjconv` exports ligand coordinates as `ATOM` records and may omit element symbols in columns `77–78`.
**Fix:** `04_pandamap_and_hbond_audit.py` automatically writes `complex_dry_HETATM.pdb` with element symbols parsed from `.itp` masses.

**Symptom B:** `PandaMap` reports ~`90%` H-bond occupancy for a residue that shows only ~`10%` true H-bonding under `∠D–H–A ≥ 150°`.
**Cause:** `PandaMap`'s Rust trajectory engine uses **distance-only (`≤ 3.5 Å`)** detection and ignores `--strict-hbond-geometry` in trajectory mode.
**Fix:** Always review `PandaMap_vs_MDAnalysis_Audit.csv` emitted by `04_pandamap_and_hbond_audit.py` before calling any polar contact a "hydrogen bond" in a manuscript. Also note `--start` / `--end` only filter snapshots — the Rust engine still fingerprints all trajectory frames.

## 11. Periodic-Image Self-Interaction (`mindist -pi`)
**Symptom:** Compact simulation boxes risk the protein contacting its own periodic image.
**Fix:** Always run `gmx mindist -s md.tpr -f md_center.xtc -pi -od mindist_pi.xvg -n index.ndx`. `03_pbc_contacts_sasa_classifier.py` asserts `mindist_pi_min_nm >= 1.0` nm (`10 Å`) by default (exceeds typical `1.0–1.2 nm` nonbonded cutoffs; adjust `--min-pi-tol` if using a larger cutoff).
