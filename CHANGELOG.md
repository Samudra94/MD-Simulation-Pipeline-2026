# Changelog

All notable changes to `MD-Simulation-Pipeline-2026` are documented in this file.

## [2.0.0] - 2027-01-01

### Added
- **`01_Preparation/01_topology_chemistry_gate.py`**: Pre-MD forensic `.itp` check enforcing BFS covalent connectivity (`nComps == 1`), flagging Polar-H-derived GAFF `sp` carbons (`c1 > 0`), checking partial-charge neutrality (`|qtot - expected| <= 0.005`), inferring Hill elemental formula from atomic masses, and optionally validating against canonical SMILES via RDKit.
- **`02_Simulation/02_gpu_queue_orchestrator.py`**: Resumable sequential multi-system GPU queue with JSON manifest, mandatory `EM -> NVT -> NPT` preflight (`LINCS WARNING == 0`), automatic post-processing, and equilibrated second-half PB+GB `gmx_MMPBSA`.
- **`02_Simulation/monitor_queue.py`**: Live queue telemetry parser using exact `Started mdrun on rank 0` timestamps from `md.log` (never inode `ctime`) plus `LINCS` counts and `nvidia-smi`.
- **`03_Analysis/03_pbc_contacts_sasa_classifier.py`**: Exact `col -1` buried SASA `%` calculator (`assert bound <= free * 1.05`), block-drift RMSD, `mindist -pi` clearance assertion, `MDAnalysis` native contacts (`<= 5.0 Å`), pocket-centroid displacement, and explicit stability classification (`Pocket-Retained`, `Intra-Pocket Shift`, `Non-Bound`, `Marginal / Drift`).
- **`03_Analysis/04_pandamap_and_hbond_audit.py`**: Automates `.itp`-mass `ATOM -> HETATM` PDB preparation, `PandaMap 4.18.0` dynamic occupancy mapping, and independent `MDAnalysis` donor–acceptor (`<= 3.5 Å`) + angle (`>= 150°`) H-bond auditing to catch distance-only polar false positives.
- **`05_Archive_and_Audit/generate_sha256_manifest.py`**: Generates and verifies flat POSIX LF `SHA256SUMS.txt` manifests compatible with `sha256sum -c`.
- **`tests/test_chemistry_gate.py`**, **`.github/workflows/ci.yml`**, **`CITATION.cff`**, and **`RELEASE_NOTES_v2.0.0.md`**.

### Changed
- **`01_Preparation/01_verify_and_prepare.sh`**: Added ligand atom-count checks, `01_topology_chemistry_gate.py` invocation, `[ Protein_LIG ]` group creation, and `lig_grp.txt` output.
- **`02_Simulation/02a_run_soluble_MD.sh`**: Added `LINCS WARNING == 0` gates and optional `USE_GPU=1` flags.
- **`03_Analysis/03_center_pbc.sh`**: Added `gmx mindist -pi` periodic-image check and dry solute-only export.
- **`03_Analysis/04_extract_metrics.sh`**: Fixed `gmx covar` two-group stdin (`C-alpha\nC-alpha\n`), added `gmx anaeig` 2D PCA, and aligned `gmx sasa` outputs for free vs. complex buried SASA.
- **`04_MMPBSA/05_run_mmpbsa.sh`**: Updated to equilibrated second-half window (`501..1001`, stride `5`) running both GB (`igb=5`) and PB (`istrng=0.150`, `fillratio=4.0`), labeling output explicitly as `ΔH_eff` (`-TΔS` omitted).
- **`04_MMPBSA/00_mmpbsa_interpretation_guide.md`**: Replaced misleading `ΔG` wording with rigorous `ΔH_eff` vs. `ΔG` guidance.
- **`README.md`**, **`TROUBLESHOOTING.md`**, and **`requirements.txt`**: Updated for `v2.0.0` modules, dependencies, and empirically discovered pitfalls.

## [1.0.0] - 2026-09-15
- Initial release of the `00_`–`04_` soluble and membrane GROMACS MD tutorial pipeline.
