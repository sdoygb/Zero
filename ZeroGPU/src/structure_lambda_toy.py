#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""structure_lambda_toy.py — 7 材料结构→λ 的最小图模型试点（Zb128 扩展）。

用 pymatgen 读 JARVIS 结构，按共价半径建键，单轨道 Hückel（β=-1 eV），
键级→键深→力常数→ω_log→λ=C(D/t)^2（C=1 口径，与 Zb128 一致）。
目的：不是给预言，而是给结构→λ 理论层一个可复现的基线，并标出它错在哪。
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from pymatgen.core import Structure, Lattice, Element

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "_staging" / "材料库" / "jarvis_epc_data_figshare_1058.json"
SCREEN = ROOT / "_staging" / "超导筛选_20261214" / "screen_results_fixed.csv"
OUT = ROOT / "ZeroGPU" / "results" / "structure_lambda_toy.json"

CASES = [
    ("Al", "JVASP-816"), ("Pb", "JVASP-961"), ("Nb", "JVASP-934"),
    ("V", "JVASP-14837"), ("Sn", "JVASP-14601"), ("MgB2", "JVASP-19821"),
    ("MoNiP", "JVASP-14900"),
]

ME = 1.66053906660e-27  # kg
AMU = 1.66053906660e-27
EV = 1.602176634e-19
ANG = 1e-10


def load_structure(atoms):
    lat = np.array(atoms["lattice_mat"], float)
    coords = np.array(atoms["coords"], float)
    els = atoms["elements"]
    st = Structure(Lattice(lat), els, coords, coords_are_cartesian=bool(atoms.get("cartesian", True)), to_unit_cell=True)
    return st, els


def graph(st, els, cutoff_scale=1.25):
    n = len(st)
    # neighbor list with cutoff generous, then filter by covalent radii (atomic_radius)
    rad = [float(Element(e).atomic_radius or 1.5) for e in els]
    maxr = max(rad)
    neigh = st.get_all_neighbors(r=2 * cutoff_scale * maxr)
    bonds = []
    seen = set()
    for i, nbrs in enumerate(neigh):
        for nb in nbrs:
            j = nb.index
            if j <= i:
                continue
            d = float(nb.nn_distance)
            if d < cutoff_scale * (rad[i] + rad[j]):
                key = (i, j) if i < j else (j, i)
                if key not in seen:
                    seen.add(key)
                    bonds.append((key[0], key[1], d))
    return bonds, rad


def toy(st, els, on_site_mode="zero", beta=-1.0, a_inv=2.0):
    n = len(st)
    bonds, rad = graph(st, els)
    H = np.zeros((n, n), dtype=float)
    if on_site_mode == "electronegativity":
        for i, e in enumerate(els):
            H[i, i] = -float(Element(e).X or 0.0)
    for i, j, d in bonds:
        H[i, j] = H[j, i] = beta
    w, v = np.linalg.eigh(H)
    occ = max(1, n // 2)
    P = 2.0 * v[:, :occ] @ v[:, :occ].T
    p = [2.0 * P[i, j] for i, j, d in bonds]
    D = [2.0 * pj * abs(beta) for pj in p]
    mass = np.mean([float(Element(e).atomic_mass) for e in els])
    mu = mass / 2.0
    # Phi = 2 D a^2 in eV/A^2; omega from sqrt(Phi/mu)
    conv = EV / ANG ** 2  # eV/A^2 -> J/m^2? actually eV/A^2 -> N/m = J/m^2
    Phi = [2.0 * Dj * a_inv * a_inv for Dj in D]
    omega_THz = []
    for ph in Phi:
        if ph > 0:
            # k = 2*ph? Morse: Phi=2 D_b a^2? Zb128 uses Phi=2 D a^2; omega=sqrt(Phi/(mu*AMU))
            omega_rad = math.sqrt(ph * conv / (mu * AMU))
            omega_THz.append(omega_rad / (2 * math.pi) / 1e12)
    wlog_THz = math.exp(np.mean(np.log(omega_THz))) if omega_THz else 0.0
    # Zb128 lambda = N0 * (mean D / |beta|)^2, N0=0.1427/|beta|
    N0 = 0.1427 / abs(beta)
    lam = N0 * (np.mean(D) / abs(beta)) ** 2 if D else 0.0
    return {
        "n_atoms": n, "n_bonds": len(bonds),
        "mean_bond_A": round(float(np.mean([d for _, _, d in bonds])), 3) if bonds else None,
        "mean_p": round(float(np.mean(p)), 4) if p else None,
        "mean_D_eV": round(float(np.mean(D)), 4) if D else None,
        "wlog_THz": round(float(wlog_THz), 3),
        "N0": round(N0, 4),
        "lambda_toy": round(float(lam), 4),
    }


def main():
    raw = {x["jid"]: x for x in json.load(open(RAW, encoding="utf-8"))}
    screen = {r["jid"]: r for r in __import__("csv").DictReader(open(SCREEN, encoding="utf-8"))}
    out = []
    for name, jid in CASES:
        x = raw.get(jid)
        if not x:
            continue
        st, els = load_structure(x["atoms"])
        r = screen.get(jid, {})
        lam_j = float(r.get("lam_field", "nan") or "nan")
        w_j = float(r.get("wlog_field", "nan") or "nan")
        row = {"name": name, "jid": jid, "elements": els, "formula": r.get("formula", ""),
               "lam_jarvis": round(lam_j, 4) if math.isfinite(lam_j) else None,
               "wlog_K_jarvis": round(w_j, 1) if math.isfinite(w_j) else None,
               "zero_onsite": toy(st, els, "zero"),
               "electronegativity_onsite": toy(st, els, "electronegativity")}
        row["ratio_zero_to_jarvis"] = round(row["zero_onsite"]["lambda_toy"] / lam_j, 3) if (lam_j > 0) else None
        row["ratio_en_to_jarvis"] = round(row["electronegativity_onsite"]["lambda_toy"] / lam_j, 3) if (lam_j > 0) else None
        out.append(row)
        print(f"{name:6s} {jid:14s} bonds={row['zero_onsite']['n_bonds']:2d} "
              f"lam_toy(zero)={row['zero_onsite']['lambda_toy']} lam_toy(EN)={row['electronegativity_onsite']['lambda_toy']} "
              f"lam_J={row['lam_jarvis']} ratio={row['ratio_zero_to_jarvis']} "
              f"w_toy={row['zero_onsite']['wlog_THz']}THz w_J={row['wlog_K_jarvis']}K")
    json.dump({"rows": out}, open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    print("saved", OUT)


if __name__ == "__main__":
    main()
