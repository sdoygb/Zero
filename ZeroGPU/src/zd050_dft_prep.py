#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd050_dft_prep.py — DFPT 三线的可投递输入与同源基表。

1. 从 JARVIS 结构生成 4 个关键对（Cr3Ir/BMo/RhV3/MoNiP）的 VASP/QE 输入；
2. 生成 74 对的同源基表（JARVIS 结构/λ/ω/Tc ＋ 3DSC 行元数据）；
3. 记录 3DSC CIF 的路径（CIF 不在 HF 仓库，需 MP API key 或 CIF 归档）。

输出：
  · `ZeroGPU/dft_inputs/<name>/`（POSCAR/INCAR/KPOINTS、qe/pw.in、qe/ph.in、qe/lambda.in、README.md）
  · `ZeroGPU/results/zd050_pair_table.csv`
"""
from __future__ import annotations

import csv
import glob
import json
import os
import re
import shutil
import statistics
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT_DIR = os.path.join(ZERO, "ZeroGPU", "dft_inputs")
OUT_CSV = os.path.join(ZERO, "ZeroGPU", "results", "zd050_pair_table.csv")

KEY = {"Cr3Ir": "JVASP-19777", "BMo": "JVASP-37096",
       "RhV3": "JVASP-19765", "MoNiP": "JVASP-14900"}
MASS = {"Cr": 51.996, "Ir": 192.217, "B": 10.811, "Mo": 95.95,
        "Rh": 102.906, "V": 50.942, "Ni": 58.693, "P": 30.974,
        "Mg": 24.305, "Nb": 92.906, "Sn": 118.71, "O": 15.999,
        "Ti": 47.867, "Al": 26.982, "C": 12.011, "N": 14.007,
        "Si": 28.085, "S": 32.06, "Fe": 55.845, "Co": 58.933,
        "Cu": 63.546, "Zr": 91.224, "Hf": 178.49, "Ta": 180.948,
        "W": 183.84, "Re": 186.207, "Os": 190.23, "Pt": 195.084,
        "Pb": 207.2, "Bi": 208.98, "La": 138.905, "Sc": 44.956,
        "Y": 88.906, "Ca": 40.078, "Sr": 87.62, "Ba": 137.327,
        "Na": 22.990, "K": 39.098, "Li": 6.94, "Be": 9.012,
        "Zn": 65.38, "Ga": 69.723, "Ge": 72.63, "As": 74.922,
        "Se": 78.971, "Te": 127.60, "Ru": 101.07, "Pd": 106.42,
        "Ag": 107.868, "Cd": 112.414, "In": 114.818, "Sb": 121.760,
        "Cs": 132.905, "Ce": 140.116, "Pr": 140.908, "Nd": 144.242,
        "Sm": 150.36, "Eu": 151.964, "Gd": 157.25, "Tb": 158.925,
        "Dy": 162.500, "Ho": 164.930, "Er": 167.259, "Tm": 168.934,
        "Yb": 173.045, "Lu": 174.967, "Th": 232.038, "U": 238.029}


def comp(f):
    if not f:
        return None
    toks = re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f)
    d = {}
    for el, n in toks:
        if not el:
            continue
        d[el] = d.get(el, 0.0) + (float(n) if n else 1.0)
    return "".join("%s%.1f" % (k, d[k]) for k in sorted(d)) if d else None


def write_inputs(name: str, struct: dict) -> str:
    at = struct["atoms"]
    lat = np.array(at["lattice_mat"], dtype=float)
    cart = np.array(at["coords"], dtype=float)
    frac = cart @ np.linalg.inv(lat)
    els = at["elements"]
    order = []
    for e in els:
        if e not in order:
            order.append(e)
    counts = [els.count(e) for e in order]
    d = os.path.join(OUT_DIR, name)
    os.makedirs(os.path.join(d, "qe"), exist_ok=True)

    # POSCAR
    lines = [name + " from JARVIS " + struct["jid"], "1.0"]
    for row in lat:
        lines.append("  %.10f %.10f %.10f" % tuple(row))
    lines.append("  " + " ".join(order))
    lines.append("  " + " ".join(str(c) for c in counts))
    lines.append("Direct")
    for p in frac:
        lines.append("  %.10f %.10f %.10f" % tuple(p))
    open(os.path.join(d, "POSCAR"), "w").write("\n".join(lines) + "\n")

    # INCAR（SCF 参考；DFPT 设置见 README）
    open(os.path.join(d, "INCAR"), "w").write(
        "SYSTEM = %s\nENCUT = 520\nPREC = Accurate\nEDIFF = 1E-8\n"
        "ISMEAR = 0\nSIGMA = 0.05\nIBRION = -1\nNSW = 0\nLREAL = Auto\n"
        "ADDGRID = .TRUE.\n" % name)
    open(os.path.join(d, "KPOINTS"), "w").write(
        "Automatic\n0\nGamma\n8 8 8\n0 0 0\n")

    # QE pw.in
    species = "\n".join("%s %.3f %s.pbe-n-kjpaw_psl.1.0.0.UPF" % (e, MASS.get(e, 1.0), e)
                        for e in order)
    cell = "\n".join("  %.10f %.10f %.10f" % tuple(row) for row in lat)
    pos = "\n".join("  %s %.10f %.10f %.10f" % (e, *p) for e, p in zip(els, frac))
    open(os.path.join(d, "qe", "pw.in"), "w").write(
        "&control\n  calculation='scf', prefix='%s', outdir='./tmp', pseudo_dir='./pseudo'\n/\n"
        "&system\n  ibrav=0, nat=%d, ntyp=%d, ecutwfc=60, ecutrho=480,\n"
        "  occupations='smearing', smearing='mv', degauss=0.02\n/\n"
        "&electrons\n  conv_thr=1.0d-10, mixing_beta=0.4\n/\n"
        "ATOMIC_SPECIES\n%s\nCELL_PARAMETERS angstrom\n%s\nATOMIC_POSITIONS crystal\n%s\n"
        "K_POINTS automatic\n  8 8 8 0 0 0\n" % (name, len(els), len(order), species, cell, pos))

    # QE ph.in（Gamma；q 网格循环见 run_qe.sh）
    open(os.path.join(d, "qe", "ph.in"), "w").write(
        "&inputph\n  prefix='%s', outdir='./tmp', fildvscf='dvscf',\n"
        "  electron_phonon='simple', trans=.true., fildyn='%s.dyn', iverbosity=1\n/\n"
        "0.0 0.0 0.0\n" % (name, name))
    # lambda.x 输入是**平表**（不是 namelist）：emax degaussq ngaussq / nks /
    # qx qy qz wk / filelph。filelph 由 ph.x 的 electron_phonon 运行产生。
    open(os.path.join(d, "qe", "lambda.in"), "w").write(
        "# emax(THz) degaussq(THz) ngaussq\n100.0 0.01 0\n"
        "# nks\n1\n# qx qy qz weight\n0.0 0.0 0.0 1.0\n"
        "# filelph\nelph.0\n")
    open(os.path.join(d, "qe", "run_qe.sh"), "w").write(
        "#!/bin/bash\n# 需要：pw.x / ph.x / lambda.x 在 PATH；先放好 pseudo/ 下的 UPF\n"
        "set -e\nmpirun -np 4 pw.x -in pw.in > pw.out\n"
        "for q in 0.0 0.0 0.0; do :; done\n"
        "mpirun -np 4 ph.x -in ph.in > ph.out\n"
        "# 完整 lambda 需按 q 网格循环 ph.x；lambda.x < lambda.in > lambda.out\n")

    open(os.path.join(d, "README.md"), "w").write(
        "# %s（JARVIS %s）\n\n"
        "- 结构来源：JARVIS `atoms`（lattice_mat/coords/elements），已转成分数坐标。\n"
        "- `POSCAR`/`INCAR`/`KPOINTS`：VASP 的 SCF 参考；DFPT 需 `IBRION=8` 与 `LPHON_*`，"
        "或改用 QE 的 `ph.x`/`lambda.x`。\n"
        "- `qe/pw.in`：SCF（ecutwfc 60 Ry，ecutrho 480 Ry，8×8×8）。\n"
        "- `qe/ph.in`：Gamma 点的 electron-phonon（`electron_phonon='simple'`）；"
        "完整 λ 要在 q 网格上循环 `ph.x` 再跑 `lambda.x`，见 `run_qe.sh`。\n"
        "- **必须替换**：`pseudo/` 下的 UPF（当前是占位文件名），以及 q 网格/MPI 规模。\n"
        "- 实测相结构：3DSC 只给 CIF 路径（MP CIF），本地没有；需要 MP API key 或 CIF 归档。\n"
        % (name, struct["jid"]))
    return d


def main() -> None:
    jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
        ZERO, "_staging/材料库/jarvis_epc_data_figshare_1058.json")))}
    os.makedirs(OUT_DIR, exist_ok=True)
    for name, jid in KEY.items():
        d = write_inputs(name, jarvis[jid])
        print("wrote", d)

    # 74 对同源基表
    pairs = json.load(open(os.path.join(ZERO, "_staging/实验Tc_匹配.json")))["pairs"]
    tab = {r["jid"]: r for r in csv.DictReader(open(os.path.join(ZERO, "_staging/批量Tc_全表.csv")))}
    me = {r["jid"]: r for r in json.load(open(os.path.join(
        os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}
    rows3 = []
    for f in glob.glob(os.path.join(os.path.dirname(ZERO), "Zero261117", "data",
                                    "external", "3dsc_*.csv")):
        rows3 += list(csv.DictReader(open(f)))
    by = {}
    for r in rows3:
        c = comp(r.get("formula_sc"))
        if c:
            by.setdefault(c, []).append(r)

    out = []
    for p in pairs:
        c = comp(p["formula"])
        cand = by.get(c, [])
        sg = Counter(x.get("spacegroup_2") for x in cand).most_common(1)[0][0] if cand else ""
        hull = []
        for x in cand:
            try:
                hull.append(float(x.get("e_above_hull_2") or "nan"))
            except ValueError:
                pass
        hull = [h for h in hull if np.isfinite(h)]
        mag = Counter(x.get("magnetic_type_2") for x in cand).most_common(1)[0][0] if cand else ""
        cif = cand[0].get("cif", "") if cand else ""
        j = jarvis.get(p["jid"], {})
        m = me.get(p["jid"], {})
        out.append({
            "formula": p["formula"], "jid": p["jid"],
            "Tc_exp": p["Tc_exp"], "lam": p["lam"], "wlog": p["wlog"],
            "mustar": tab.get(p["jid"], {}).get("mustar", ""),
            "V_atom": tab.get(p["jid"], {}).get("V_atom", ""),
            "Tc_db": p["Tc_db"],
            "Tc_me": m.get("Tc_full", ""),
            "n_3dsc_rows": len(cand), "sg_3dsc": sg,
            "e_above_hull": round(statistics.median(hull), 4) if hull else "",
            "magnetic": mag, "cif_path": cif,
        })
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print("wrote", OUT_CSV, len(out), "rows")


if __name__ == "__main__":
    main()
