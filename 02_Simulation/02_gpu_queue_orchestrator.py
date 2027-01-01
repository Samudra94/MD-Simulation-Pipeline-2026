#!/usr/bin/env python3
"""
02_gpu_queue_orchestrator.py — Resumable, LINCS-Gated Multi-System GROMACS GPU Queue (v2.0.0)

Features battle-tested across multi-day GPU workstations:
  - Sequential multi-system queue configured via a simple JSON manifest.
  - Mandatory EM -> NVT -> NPT preflight asserting LINCS WARNING == 0 before md.tpr.
  - Resume-safe: skips completed md.gro / .xvg / DONE_<sys>.flag automatically.
  - Fixed GROMACS post-processing:
      * gmx trjconv -center -pbc mol -ur compact (whole complex)
      * gmx mindist -pi (periodic-image minimum distance check!)
      * Dry solute-only export (*_dry.pdb / *_dry.xtc / *_dry.tpr)
      * Protein BB RMSD, Ligand BB-fit RMSD, C-alpha RMSF, Rg
      * gmx sasa (-surface 'group Protein_LIG' -output <lig_grp>) for true buried SASA
      * gmx covar (C-alpha\\nC-alpha\\n two-group stdin fix!) + gmx anaeig 2D PCA
      * Equilibrated second-half gmx_MMPBSA (PB + GB igb=5, -T*DeltaS omitted -> DeltaH_eff)

Launch detached so SSH/network drops never interrupt runs:
  setsid -f python3 -u 02_gpu_queue_orchestrator.py --config queue.json > queue.log 2>&1 </dev/null
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time


def run_shell(cmd: str, cwd: str, gmx_rc: str = "", check: bool = True) -> subprocess.CompletedProcess:
    prefix = f"source {gmx_rc} && " if gmx_rc else ""
    print(f"  $ {cmd}", flush=True)
    res = subprocess.run(["bash", "-lc", prefix + cmd], cwd=cwd)
    if check and res.returncode != 0:
        raise RuntimeError(f"Command failed (rc={res.returncode}): {cmd}")
    return res


def assert_zero_lincs(log_path: str) -> None:
    txt = open(log_path, encoding="utf-8", errors="ignore").read()
    n_warn = len(re.findall(r"LINCS WARNING", txt))
    print(f"  [PREFLIGHT] {os.path.basename(log_path)}: LINCS WARNINGS = {n_warn}", flush=True)
    if n_warn != 0:
        raise RuntimeError(f"Aborting: {n_warn} LINCS WARNING(s) in {log_path}")


def preflight_system(spec: dict, cfg: dict) -> None:
    wdir = spec["dir"]
    gmx_rc = cfg.get("gmx_rc", "")
    ntomp = int(cfg.get("ntomp", 16))
    gpu_flags = cfg.get(
        "gpu_flags",
        f"-ntmpi 1 -ntomp {ntomp} -pin on -nb gpu -pme gpu -pmefft gpu -bonded gpu -update gpu",
    )
    if os.path.exists(os.path.join(wdir, "md.tpr")) and os.path.exists(os.path.join(wdir, "lig_grp.txt")):
        print(f"[SKIP PREFLIGHT] {spec['name']}: md.tpr + lig_grp.txt already present.", flush=True)
        return

    print(f"\n==================== PREFLIGHT: {spec['name']} ====================", flush=True)
    if not os.path.exists(os.path.join(wdir, "em.gro")):
        run_shell("gmx grompp -f minim.mdp -c ions.gro -p topol.top -o em.tpr -maxwarn 1", wdir, gmx_rc)
        run_shell(f"gmx mdrun -v -deffnm em -ntomp {ntomp}", wdir, gmx_rc)
    if not os.path.exists(os.path.join(wdir, "nvt.gro")):
        run_shell("gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx -o nvt.tpr -maxwarn 1", wdir, gmx_rc)
        run_shell(f"gmx mdrun -v -deffnm nvt {gpu_flags}", wdir, gmx_rc)
    assert_zero_lincs(os.path.join(wdir, "nvt.log"))
    if not os.path.exists(os.path.join(wdir, "npt.gro")):
        run_shell("gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -n index.ndx -o npt.tpr -maxwarn 1", wdir, gmx_rc)
        run_shell(f"gmx mdrun -v -deffnm npt {gpu_flags}", wdir, gmx_rc)
    assert_zero_lincs(os.path.join(wdir, "npt.log"))
    run_shell("gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md.tpr -maxwarn 1", wdir, gmx_rc)
    print(f"[PREFLIGHT OK] {spec['name']} ready for production MD.", flush=True)


def run_production_and_post(spec: dict, cfg: dict) -> None:
    name = spec["name"]
    wdir = spec["dir"]
    done_flag = os.path.join(wdir, f"DONE_{name}.flag")
    if os.path.exists(done_flag):
        print(f"[SKIP] {name}: already marked complete ({done_flag}).", flush=True)
        return

    gmx_rc = cfg.get("gmx_rc", "")
    conda_sh = cfg.get("conda_sh", "")
    mmpbsa_env = cfg.get("mmpbsa_env", "gmxMMPBSA")
    ntomp = int(cfg.get("ntomp", 16))
    gpu_flags = cfg.get(
        "gpu_flags",
        f"-ntmpi 1 -ntomp {ntomp} -pin on -nb gpu -pme gpu -pmefft gpu -bonded gpu -update gpu",
    )
    lig_g = str(spec.get("lig_grp") or open(os.path.join(wdir, "lig_grp.txt")).read().strip())
    prot_g = str(spec.get("prot_grp", "1"))
    ff_leap = spec.get("forcefields", "oldff/leaprc.ff03,leaprc.gaff")
    start_f = int(spec.get("mmpbsa_startframe", 501))
    end_f = int(spec.get("mmpbsa_endframe", 1001))
    interval_f = int(spec.get("mmpbsa_interval", 5))

    if not os.path.exists(os.path.join(wdir, "md.gro")):
        print(f"\n==================== PRODUCTION MD: {name} ====================", flush=True)
        t0 = time.time()
        run_shell(f"gmx mdrun -v -deffnm md {gpu_flags}", wdir, gmx_rc)
        print(f"  [MD DONE] {name} in {(time.time() - t0) / 3600:.2f} h", flush=True)
    else:
        print(f"\n==================== RESUMING POST-PROC: {name} ====================", flush=True)

    # Center PBC, check periodic-image clearance, export dry solute-only complex
    steps = [
        ("md_center.xtc", "printf 'Protein\\nSystem\\n' | gmx trjconv -s md.tpr -f md.xtc -o md_center.xtc -center -pbc mol -ur compact -n index.ndx"),
        ("mindist_pi.xvg", "printf 'Protein_LIG\\n' | gmx mindist -s md.tpr -f md_center.xtc -pi -od mindist_pi.xvg -n index.ndx"),
        (f"{name}_dry.xtc", f"printf 'Protein\\nProtein_LIG\\n' | gmx trjconv -s md.tpr -f md_center.xtc -o {name}_dry.xtc -center -pbc mol -ur compact -n index.ndx"),
        (f"{name}_dry.pdb", f"printf 'Protein_LIG\\n' | gmx trjconv -s md.tpr -f md_center.xtc -o {name}_dry.pdb -dump 0 -n index.ndx"),
        (f"{name}_dry.tpr", f"printf 'Protein_LIG\\n' | gmx convert-tpr -s md.tpr -n index.ndx -o {name}_dry.tpr"),
        ("rmsd_backbone.xvg", "printf 'Backbone\\nBackbone\\n' | gmx rms -s md.tpr -f md_center.xtc -o rmsd_backbone.xvg -n index.ndx -tu ns"),
        ("rmsd_ligand.xvg", f"printf 'Backbone\\n{lig_g}\\n' | gmx rms -s md.tpr -f md_center.xtc -o rmsd_ligand.xvg -n index.ndx -tu ns"),
        ("rmsf_ca.xvg", "printf 'C-alpha\\n' | gmx rmsf -s md.tpr -f md_center.xtc -o rmsf_ca.xvg -n index.ndx -res"),
        ("gyrate.xvg", "printf 'Protein\\n' | gmx gyrate -s md.tpr -f md_center.xtc -o gyrate.xvg -n index.ndx"),
        ("sasa_protein.xvg", "gmx sasa -s md.tpr -f md_center.xtc -n index.ndx -surface 'group Protein' -output 'group Protein' -o sasa_protein.xvg"),
        ("sasa_ligand_free.xvg", f"gmx sasa -s md.tpr -f md_center.xtc -n index.ndx -surface {lig_g} -output {lig_g} -o sasa_ligand_free.xvg"),
        ("sasa_ligand_complex.xvg", f"gmx sasa -s md.tpr -f md_center.xtc -n index.ndx -surface 'group Protein_LIG' -output {lig_g} -o sasa_ligand_complex.xvg"),
        ("contact_num.xvg", f"printf '{prot_g}\\n{lig_g}\\n' | gmx mindist -s md.tpr -f md_center.xtc -od mindist.xvg -on contact_num.xvg -d 0.4 -n index.ndx"),
        # NOTE: gmx covar requires TWO group prompts (fit + analysis)
        ("eigenvectors.trr", "printf 'C-alpha\\nC-alpha\\n' | gmx covar -s md.tpr -f md_center.xtc -o eigenvalues.xvg -v eigenvectors.trr -n index.ndx"),
        ("pca_2d.xvg", "printf 'C-alpha\\nC-alpha\\n' | gmx anaeig -s md.tpr -f md_center.xtc -v eigenvectors.trr -first 1 -last 2 -2d pca_2d.xvg -n index.ndx"),
    ]
    for out_fn, cmd in steps:
        if not os.path.exists(os.path.join(wdir, out_fn)):
            run_shell(cmd, wdir, gmx_rc)

    # Note: GROMACS 2025.2 gmx hbond skips lowercase GAFF types (oh/os/o); use
    # 03_Analysis/04_pandamap_and_hbond_audit.py for exact angle-verified H-bonds!
    if not os.path.exists(os.path.join(wdir, "FINAL_RESULTS_MMPBSA.dat")) and not cfg.get("skip_mmpbsa", False):
        mmpbsa_in = (
            f'&general\n  sys_name="{name}",\n  startframe={start_f},\n'
            f'  endframe={end_f},\n  interval={interval_f},\n  forcefields="{ff_leap}"\n/\n'
            "&gb\n  igb=5, saltcon=0.150,\n/\n"
            "&pb\n  istrng=0.150, fillratio=4.0\n/\n"
        )
        open(os.path.join(wdir, "mmpbsa.in"), "w", encoding="utf-8", newline="\n").write(mmpbsa_in)
        env_init = f"source {conda_sh} && conda activate {mmpbsa_env} && " if conda_sh else ""
        if gmx_rc:
            env_init = f"source {gmx_rc} && " + env_init
        mm_cmd = (
            f"{env_init}mpirun -np 8 gmx_MMPBSA -O -i mmpbsa.in -cs md.tpr -ci index.ndx "
            f"-cg {prot_g} {lig_g} -ct md_center.xtc -cp topol.top "
            f"-o FINAL_RESULTS_MMPBSA.dat -eo FINAL_RESULTS_MMPBSA.csv -nogui > mmpbsa.log 2>&1"
        )
        r = subprocess.run(["bash", "-lc", mm_cmd], cwd=wdir)
        if r.returncode != 0:
            print(f"  [WARN] mpirun -np 8 failed (rc={r.returncode}); retrying -np 4 ...", flush=True)
            subprocess.run(["bash", "-lc", mm_cmd.replace("mpirun -np 8", "mpirun -np 4")], cwd=wdir, check=True)

    open(done_flag, "w", encoding="utf-8").write(f"DONE {name} at {time.ctime()}\n")
    print(f"=== ALL DONE: {name} ===", flush=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Resumable LINCS-gated multi-system GROMACS GPU queue.")
    parser.add_argument("--config", required=True, help="Path to JSON queue config file")
    parser.add_argument("--mode", choices=("all", "prep", "run"), default="all", help="Execution phase")
    args = parser.parse_args()

    cfg = json.load(open(args.config, encoding="utf-8"))
    for spec in cfg["systems"]:
        if args.mode in ("all", "prep"):
            preflight_system(spec, cfg)
        if args.mode in ("all", "run"):
            run_production_and_post(spec, cfg)
    if args.mode in ("all", "run"):
        marker = cfg.get("done_marker", "ALL_QUEUE_COMPLETE.done")
        open(marker, "w", encoding="utf-8").write(f"COMPLETE {time.ctime()}\n")
        print(f"\n*** ALL {len(cfg['systems'])} QUEUE SYSTEMS COMPLETE! ***", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
