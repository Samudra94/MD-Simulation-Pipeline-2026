# How to Interpret MM-PBSA / MM-GBSA Results (v2.0.0)

When `gmx_MMPBSA` finishes, it produces `FINAL_RESULTS_MMPBSA.dat` and `FINAL_RESULTS_MMPBSA.csv`.

> **CRITICAL REPORTING NOTE (`ΔH_eff` vs. `ΔG`):**
> Standard single-trajectory `gmx_MMPBSA` runs **without** normal-mode (`NMA`), quasi-harmonic (`QH`), or interaction-entropy (`IE`) calculations omit solute configurational entropy (`−TΔS`).
> Always report those values strictly as **effective binding enthalpy (`ΔH_eff`)** for **relative within-receptor comparison**, NOT as absolute binding free energies (`ΔG`) or experimental `Kd` values.

## The Core Equation
**`ΔH_eff = ΔE_vdW + ΔE_elec + ΔG_polar + ΔG_nonpolar`** (`−TΔS` omitted)

*Negative values indicate more favorable enthalpic compatibility in the sampled window.*

### 1. `ΔVDWAALS` (Van der Waals Energy)
Shape complementarity and hydrophobic packing inside the pocket.

### 2. `ΔEEL` (Electrostatic Energy)
Coulombic attraction from hydrogen bonds, salt bridges, and polar contacts.

### 3. `ΔEPB` / `ΔEGB` (Polar Solvation Penalty)
Desolvation cost of removing water from polar groups during binding (typically positive/unfavorable).

### 4. `ΔENPOLAR` / `ΔESURF` (Non-Polar Solvation Energy)
Hydrophobic burial contribution (typically mildly negative).

## Equilibration & Outlier Checks
1. **Use the equilibrated window** (e.g., `50–100 ns`, `startframe=501, endframe=1001, interval=5`), never un-equilibrated frame `1`.
2. **Inspect per-frame `FINAL_RESULTS_MMPBSA.csv`** for transient desolvation spikes (e.g., a single frame `> 0 kcal/mol`) and report median alongside `mean ± SD`.
3. **Never mix multimeric PBC-jumped trajectories** with continuum solvation calculations — always verify `gmx mindist -pi` and covalent connectivity first.
