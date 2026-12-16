#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd053_qgrid.py — BMo 2x2x2 q 网格的 ph.x/lambda.x 输入（4x4x4 pilot）。"""
import itertools
import os
import numpy as np

D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                 "dft_inputs", "BMo", "qe", "quick4")

def cell():
    lines = open(os.path.join(D, "pw.in")).read().splitlines()
    i = lines.index("CELL_PARAMETERS angstrom")
    return np.array([[float(x) for x in lines[i + 1 + k].split()] for k in range(3)])

A = cell()
alat = np.linalg.norm(A[0])
B = alat * np.linalg.inv(A).T
qs = [np.array([i / 2, j / 2, k / 2]) for i, j, k in itertools.product((0, 1), repeat=3)]
qcart = [q @ B for q in qs]

for idx, (q, qc) in enumerate(zip(qs, qcart)):
    open(os.path.join(D, f"ph_q{idx}.in"), "w").write(
        "&inputph\n"
        f"  prefix='BMo', outdir='./tmp', fildvscf='dvscf{idx}',\n"
        f"  electron_phonon='simple', trans=.true., fildyn='BMo.dyn{idx}',\n"
        "  el_ph_nsigma=1, el_ph_sigma=0.01, verbosity='low'\n/\n"
        f"{qc[0]:.10f} {qc[1]:.10f} {qc[2]:.10f}\n")

lam = ["100.0 0.01 0", str(len(qs))]
for q in qs:
    lam.append(f"{q[0]:.10f} {q[1]:.10f} {q[2]:.10f} {1/len(qs):.10f}")
for idx in range(len(qs)):
    lam.append(f"BMo.dyn{idx}.elph.1")
lam.append("0.1")
open(os.path.join(D, "lambda.in"), "w").write("\n".join(lam) + "\n")

open(os.path.join(D, "run_qgrid.sh"), "w").write(
    "#!/bin/bash\nset -e\nexport PATH=/Users/oygb/qe75_env/bin:$PATH\n"
    "export OMP_NUM_THREADS=1\n"
    "for i in 0 1 2 3 4 5 6 7; do\n"
    "  mpirun -np 4 ph.x -in ph_q$i.in > ph_q$i.out 2>&1\n"
    "done\n"
    "lambda.x < lambda.in > lambda_full.out 2>&1\n")
print("q_cart:")
for q, qc in zip(qs, qcart):
    print(q, "->", np.round(qc, 4))
print("wrote", D)
