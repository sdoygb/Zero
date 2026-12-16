#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd055_quick2k.py — BMo 2x2x2 k + 6 个不可约 q 的 10 分钟流程。"""
import itertools
import os
import shutil
import numpy as np

D4 = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                  "dft_inputs", "BMo", "qe", "quick4")
D = os.path.join(os.path.dirname(D4), "quick2k")
os.makedirs(D, exist_ok=True)
A = None
lines = open(os.path.join(D4, "pw.in")).read().splitlines()
i = lines.index("CELL_PARAMETERS angstrom")
A = np.array([[float(x) for x in lines[i + 1 + k].split()] for k in range(3)])
alat = np.linalg.norm(A[0]); B = alat * np.linalg.inv(A).T
# 6 irreducible q in crystal: (0,0,0),(0,0,1/2),(1/2,1/2,0)?  use the same 6 as zd054 groups
qs = [np.array([0, 0, 0]), np.array([0, 0, .5]), np.array([0, .5, 0]),
      np.array([0, .5, .5]), np.array([.5, .5, 0]), np.array([.5, .5, .5])]
# actual crystal q for the 4x4x4 grid were i/2; for the 2x2x2 we use 0/0.5; the star weights below
weights = [0.125, 0.125, 0.25, 0.25, 0.125, 0.125]
qcart = [q @ B for q in qs]

# pw.in: 2x2x2 k
pw = open(os.path.join(D4, "pw.in")).read().replace("8 8 8 0 0 0", "2 2 2 0 0 0")
open(os.path.join(D, "pw.in"), "w").write(pw)
if not os.path.exists(os.path.join(D, "pseudo")):
    shutil.copytree(os.path.join(D4, "pseudo"), os.path.join(D, "pseudo"))

for idx, qc in enumerate(qcart):
    open(os.path.join(D, f"ph_q{idx}.in"), "w").write(
        "&inputph\n"
        f"  prefix='BMo', outdir='./tmp', fildvscf='dvscf{idx}',\n"
        f"  electron_phonon='simple', trans=.true., fildyn='BMo2.dyn{idx}',\n"
        "  el_ph_nsigma=1, el_ph_sigma=0.01, verbosity='low'\n/\n"
        f"{qc[0]:.10f} {qc[1]:.10f} {qc[2]:.10f}\n")

lam = ["100.0 0.01 0", str(len(qs))]
for q, w in zip(qs, weights):
    lam.append(f"{q[0]:.10f} {q[1]:.10f} {q[2]:.10f} {w:.10f}")
for idx in range(len(qs)):
    lam.append(f"BMo2.dyn{idx}.elph.1")
lam.append("0.1")
open(os.path.join(D, "lambda.in"), "w").write("\n".join(lam) + "\n")

open(os.path.join(D, "patch_lambda.py"), "w").write('''import glob, subprocess
q0=[l for l in open("BMo2.dyn0.elph.1") if l.strip().startswith("DOS =")][0]
for f in sorted(glob.glob("BMo2.dyn*.elph.1"))[1:]:
    ls=open(f).read().splitlines(True)
    ls=[q0 if l.strip().startswith("DOS =") else l for l in ls]
    open(f,"w").writelines(ls)
r=subprocess.run(["lambda.x"], stdin=open("lambda.in"), capture_output=True, text=True)
open("lambda2k.out","w").write(r.stdout+r.stderr)
print(r.stdout[-500:])
''')

open(os.path.join(D, "run.sh"), "w").write('''#!/bin/bash
set -e
export PATH=/Users/oygb/qe75_env/bin:$PATH
export OMP_NUM_THREADS=1
mpirun -np 4 pw.x -in pw.in > pw.out 2>&1
for i in 0 1 2 3 4 5; do
  mpirun -np 4 ph.x -in ph_q$i.in > ph_q$i.out 2>&1
done
python3 patch_lambda.py
''')
print("wrote", D)
for q, qc, w in zip(qs, qcart, weights):
    print(q, "->", np.round(qc, 4), "w", w)
