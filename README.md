# MD-Simulation-Pipeline-2026 (v2.0.0)

A battle-tested, end-to-end **GROMACS Molecular Dynamics, Forensic QC, Dynamic Interaction (`PandaMap 4.18.0` + `MDAnalysis`), and End-State `MM/PB(GB)SA`** pipeline for both **soluble** and **membrane-bound** protein–ligand complexes.

`v2.0.0` adds automated topology chemistry gates, a resumable `LINCS`-gated multi-system GPU queue, fixed GROMACS post-processing (`mindist -pi`, `gmx sasa` column handling, `gmx covar` two-group stdin), geometry-verified H-bond auditing alongside `PandaMap`, dual PB/GB `ΔH_eff` reporting, and flat POSIX LF `SHA256SUMS.txt` archiving.

---

## Repository Structure & Workflow

### `00_System_Preparation_and_Parameterization/`
- `00_complex_and_topology_guide.md`: Complex assembly and parameterization via `pdb2gmx`, CGenFF, ACPYPE, and CHARMM-GUI.

### `01_Preparation/`
- **`01_topology_chemistry_gate.py`** *(New in v2.0.0)*: Forensic ligand `.itp` gate run **before** any MD job.
  - Verifies covalent connectivity (`nComps == 1`) via BFS over `[ bonds ]` (catches unbonded floating atoms).
  - Flags suspicious GAFF `sp` triple-bond carbons (`c1 > 0`), the classic signature of feeding Polar-H-only PDBQT files into `antechamber`/`acpype`.
  - Checks total partial charge (`|qtot - expected| <= 0.005`) and mass-inferred Hill elemental formula.
  - Optional `--smiles` comparison against exact RDKit explicit-H elemental counts.
- **`01_verify_and_prepare.sh`**: Checks ligand atom count and `topol.top`, invokes `01_topology_chemistry_gate.py`, builds `[ Protein_LIG ]` in `index.ndx`, and writes `lig_grp.txt`.

### `02_Simulation/`
- **`02a_run_soluble_MD.sh`**: 4-step soluble workflow (`EM → NVT → NPT → Production`) with mandatory `LINCS WARNING == 0` gates and optional `USE_GPU=1` offload flags.
- **`02b_run_membrane_MD.sh`**: 8-step membrane workflow with 6-stage gradual restraint release (`1000 → 500 → 250 → 100 → 50 → 0 kJ/mol`).
- **`02_gpu_queue_orchestrator.py`** *(New in v2.0.0)*: Resumable sequential multi-system GPU queue driven by a JSON manifest. Runs `EM → NVT → NPT` preflight (`LINCS == 0`), executes production MD, skips already-finished `.gro`/`.xvg`/`DONE_<name>.flag` outputs, runs corrected post-processing (`mindist -pi`, dry solute-only export, `gmx sasa`, two-group `gmx covar` + `gmx anaeig`), and launches equilibrated second-half `gmx_MMPBSA` (PB + GB).
- **`monitor_queue.py`** *(New in v2.0.0)*: Live queue monitor reading exact `Started mdrun on rank 0` timestamps from `md.log` (never inode `ctime`) for accurate `ns/day`, ETA, `LINCS` counts, and `nvidia-smi` telemetry.
- `mdp_templates/` & `hpc_gpu_submit.sh` & `00_hardware_optimization_guide.md`.

### `03_Analysis/`
- **`03_center_pbc.sh`**: Centers PBC (`-center -pbc mol -ur compact`), runs `gmx mindist -pi` to verify periodic-image clearance, and exports solute-only `*_dry.{pdb,xtc,tpr}`.
- **`04_extract_metrics.sh`**: Extracts protein BB RMSD, ligand BB-fit RMSD, `C-alpha` RMSF, `Rg`, protein/free-ligand/complex `gmx sasa`, contacts, and fixed two-group `gmx covar` (`C-alpha\nC-alpha\n`) + `gmx anaeig` 2D PCA.
- **`03_pbc_contacts_sasa_classifier.py`** *(New in v2.0.0)*:
  - Always reads `col -1` (`-output` group) from `gmx sasa` with an explicit `assert bound <= free * 1.05` check.
  - Reports equilibrated block-drift RMSD, `mindist_pi` minimum clearance, `MDAnalysis` native contacts (`≤ 5.0 Å`), self-fit RMSD, and pocket-centroid displacement.
  - Applies explicit, non-overlapping stability labels: `Pocket-Retained`, `Intra-Pocket Shift`, `Non-Bound`, or `Marginal / Drift`.
- **`04_pandamap_and_hbond_audit.py`** *(New in v2.0.0)*:
  - Writes a `HETATM` copy of the dry PDB with exact element symbols inferred from `.itp` atomic masses (fixing GROMACS `ATOM` exports).
  - Runs `PandaMap 4.18.0` for dynamic 2D interaction occupancy maps.
  - **Crucial safeguard:** Cross-checks every `PandaMap` `hydrogen_bonds` row (`≥ 10%`) against `MDAnalysis` exact donor–acceptor distance (`D–A ≤ 3.5 Å`) **and** angle (`∠D–H–A ≥ 150°`) using the `.itp` covalent `[ bonds ]` graph. Distinguishes **true directional H-bonds** from bent polar contacts (since `PandaMap`'s Rust trajectory engine uses distance-only detection and `GROMACS 2025.2` `gmx hbond` skips lowercase GAFF atom types).
- `plot_metrics.py` & `00_visualization_guide.md`.

### `04_MMPBSA/`
- **`05_run_mmpbsa.sh`**: Runs equilibrated second-half `gmx_MMPBSA` (`startframe=501`, `endframe=1001`, `interval=5`) with **both** GB (`igb=5`) and PB (`istrng=0.150`, `fillratio=4.0`), omitting `−TΔS` and explicitly labeling results as **effective binding enthalpy (`ΔH_eff`)**.
- **`00_mmpbsa_interpretation_guide.md`**: Explains `ΔH_eff` vs. true `ΔG`, PB vs. GB consistency checks, multimer/PBC outlier checks, and proper statistical reporting.

### `05_Archive_and_Audit/`
- **`generate_sha256_manifest.py`** *(New in v2.0.0)*: Generates and verifies flat, relative **POSIX LF** `SHA256SUMS.txt` manifests compatible with `sha256sum -c SHA256SUMS.txt` (no circular self-hashes, no CRLF, no placeholder byte counts).

### `tests/` & `.github/workflows/`
- Lightweight unit test suite (`tests/test_chemistry_gate.py`) covering synthetic `.itp` checks, `col -1` buried SASA assertions, stability classification, and POSIX LF SHA-256 round-trips — no heavy sample trajectories stored in the repository.

---

## Quickstart

```bash
# 1. Install Python dependencies (Python 3.10+)
pip install -r requirements.txt

# 2. Gate ligand topology chemistry BEFORE running MD
python3 01_Preparation/01_topology_chemistry_gate.py \
  --itp ligand.itp --smiles "YOUR_CANONICAL_SMILES" --expected-charge 0.0

# 3. Verify complex & build index groups ([ Protein_LIG ], lig_grp.txt)
bash 01_Preparation/01_verify_and_prepare.sh

# 4. Run a single soluble MD (GPU-accelerated, LINCS-gated)
USE_GPU=1 bash 02_Simulation/02a_run_soluble_MD.sh

#    ...OR run a resumable detached multi-system GPU queue:
setsid -f python3 -u 02_Simulation/02_gpu_queue_orchestrator.py --config queue.json > queue.log 2>&1 </dev/null
python3 02_Simulation/monitor_queue.py --config queue.json

# 5. Compute buried SASA%, native contacts & explicit stability class
python3 03_Analysis/03_pbc_contacts_sasa_classifier.py \
  --dir ./sys_dir --pdb sys_dry.pdb --xtc sys_dry.xtc --lig-sel "resname MOL"

# 6. Generate PandaMap dynamic occupancy map + MDAnalysis H-bond angle audit
python3 03_Analysis/04_pandamap_and_hbond_audit.py \
  --pdb sys_dry.pdb --xtc sys_dry.xtc --itp ligand.itp \
  --ligand MOL --outdir ./pandamap_audit

# 7. Run equilibrated PB + GB gmx_MMPBSA (outputs DeltaH_eff; -T*DeltaS omitted)
bash 04_MMPBSA/05_run_mmpbsa.sh

# 8. Generate and verify POSIX LF archive checksums
python3 05_Archive_and_Audit/generate_sha256_manifest.py --dir ./release_bundle
python3 05_Archive_and_Audit/generate_sha256_manifest.py --dir ./release_bundle --verify
```

---

## Running Tests

```bash
python3 -m unittest discover -s tests -v
```

## License & Citation

Released under the [MIT License](LICENSE). See [CITATION.cff](CITATION.cff) for citation metadata.
