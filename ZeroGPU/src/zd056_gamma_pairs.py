#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd056_gamma_pairs.py — Cr3Ir/RhV3/MoNiP 的 Gamma-only + 1.671 修正流程。"""
import os
import shutil

BASE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dft_inputs")
SSSP = "/Users/oygb/qe75_env/share/sssp/efficiency"
MAT = {
    "Cr3Ir": {"upf": ["cr_pbe_v1.5.uspp.F.UPF", "Ir_pbe_v1.2.uspp.F.UPF"], "k": 4},
    "RhV3": {"upf": ["v_pbe_v1.4.uspp.F.UPF", "Rh_ONCV_PBE-1.0.oncvpsp.upf"], "k": 4},
    "MoNiP": {"upf": ["Mo_ONCV_PBE-1.0.oncvpsp.upf", "ni_pbe_v1.4.uspp.F.UPF",
                      "P.pbe-n-rrkjus_psl.1.0.0.UPF"], "k": 4},
}
for name, m in MAT.items():
    d = os.path.join(BASE, name, "qe")
    pseudo = os.path.join(d, "pseudo")
    os.makedirs(pseudo, exist_ok=True)
    for u in m["upf"]:
        shutil.copy(os.path.join(SSSP, u), os.path.join(pseudo, u))
    # pw.in: replace UPF placeholders in ATOMIC_SPECIES, k-grid
    s = open(os.path.join(d, "pw.in")).read().splitlines()
    out, i = [], 0
    while i < len(s):
        l = s[i]
        if l.strip() == "ATOMIC_SPECIES":
            out.append(l); i += 1
            for u in m["upf"]:
                parts = s[i].split()
                out.append(f"{parts[0]} {parts[1]} {u}")
                i += 1
            continue
        if l.strip().startswith("8 8 8 0 0 0"):
            out.append("  4 4 4 0 0 0")
        else:
            out.append(l)
        i += 1
    open(os.path.join(d, "pw.in"), "w").write("\n".join(out) + "\n")
    # ph.in fix
    open(os.path.join(d, "ph.in"), "w").write(
        "&inputph\n"
        f"  prefix='{name}', outdir='./tmp', fildvscf='dvscf',\n"
        f"  electron_phonon='simple', trans=.true., fildyn='{name}.dyn',\n"
        "  el_ph_nsigma=1, el_ph_sigma=0.01, verbosity='low'\n/\n"
        "0.0 0.0 0.0\n")
    open(os.path.join(d, "lambda.in"), "w").write(
        "100.0 0.01 0\n1\n0.0 0.0 0.0 1.0\n"
        f"{name}.dyn.elph.1\n0.1\n")
    open(os.path.join(d, "run.sh"), "w").write(
        "#!/bin/bash\nset -e\nexport PATH=/Users/oygb/qe75_env/bin:$PATH\n"
        "export OMP_NUM_THREADS=1\n"
        "mpirun -np 4 pw.x -in pw.in > pw.out 2>&1\n"
        "mpirun -np 4 ph.x -in ph.in > ph.out 2>&1\n"
        "lambda.x < lambda.in > lambda.out 2>&1\n")
    print("prepared", d)
