# Release Notes — `v2.0.0`

**Major reliability & reproducibility upgrade** capturing every simulation, topology, post-processing, and dynamic interaction safeguard discovered in multi-system production GPU MD runs.

### Highlights
1. **Forensic Pre-MD Ligand Chemistry Gate (`01_Preparation/01_topology_chemistry_gate.py`)**
   - Blocks broken Polar-H-only PDBQT parameterizations before wasting GPU time: checks BFS covalent connectivity (`nComps == 1`), bogus GAFF `sp` triple-bond carbons (`c1 == 0`), total partial charge neutrality, mass-to-element Hill formula, and optional RDKit `--smiles` match.
2. **Resumable, `LINCS`-Gated GPU Queue (`02_Simulation/02_gpu_queue_orchestrator.py` + `monitor_queue.py`)**
   - JSON-configured multi-system queue with mandatory `EM -> NVT -> NPT` (`LINCS WARNING == 0`) preflight, resume-safe skipping, accurate `Started mdrun on rank 0` `ns/day` + ETA reporting, and automatic post-processing + PB/GB `MM/PB(GB)SA`.
3. **Corrected Post-Processing & Stability Classification (`03_Analysis/`)**
   - Fixes the `gmx sasa` `col 1` vs `col -1` buried-SASA bug with an explicit `bound <= free * 1.05` assertion.
   - Fixes the `gmx covar` `Cannot read from input` crash via two-group stdin (`C-alpha\nC-alpha\n`).
   - Enforces `gmx mindist -pi` periodic-image clearance (`>= 1.0 nm` default) and exports dry solute-only trajectories.
   - Applies explicit, non-overlapping stability labels (`Pocket-Retained`, `Intra-Pocket Shift`, `Non-Bound`, `Marginal / Drift`).
4. **Dynamic Interaction Maps with True H-Bond Verification (`03_Analysis/04_pandamap_and_hbond_audit.py`)**
   - Automatically prepares `HETATM` PDBs with `.itp`-derived element symbols and runs `PandaMap 4.18.0`.
   - Independently cross-checks every polar contact against `MDAnalysis` exact `D–A <= 3.5 Å` **and** `∠D–H–A >= 150°` geometry — preventing distance-only false-positive "H-bond" claims and working around `GROMACS 2025.2` `gmx hbond` skipping lowercase GAFF atom types (`oh/os/o`).
5. **Scientifically Rigorous `MM/PB(GB)SA` (`04_MMPBSA/`) & Archiving (`05_Archive_and_Audit/`)**
   - Runs equilibrated second-half windows with both GB (`igb=5`) and PB (`istrng=0.150`, `fillratio=4.0`), explicitly reporting **`ΔH_eff`** (`-TΔS` omitted) rather than `ΔG`.
   - Generates/verifies flat POSIX LF `SHA256SUMS.txt` manifests compatible with `sha256sum -c`.
6. **Lightweight CI & Zero Sample Bloat**
   - Includes `tests/test_chemistry_gate.py` (synthetic `.itp` + SASA + classifier + SHA-256 tests) and `.github/workflows/ci.yml` (`py_compile`, `bash -n`, `unittest`).

### Upgrade Notes
- Backward-compatible with the `00_`–`04_` layout from `v1.0.0`.
- Install new optional/analysis dependencies with `pip install -r requirements.txt`.
- No large sample trajectories or PNGs are bundled in this release.
