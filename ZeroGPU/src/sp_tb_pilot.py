#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sp_tb_pilot.py — 4 个 sp 基准材料（Al、Pb、Sn、MgB2）的 s,p 紧束缚波函数层试点。

从 JARVIS 结构建 s,p 轨道 + Harrison 两中心积分（s-s、s-p、p-p），
在 k 网格上对角化，按价电子数填到费米面，给 DOS(E_F) 与带结构统计。
这不是完整 EPC：先只检验波函数/费米面层是否给出合理 N(0) 量级。
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from pymatgen.core import Structure, Lattice, Element

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "_staging" / "材料库" / "jarvis_epc_data_figshare_1058.json"
OUT = ROOT / "ZeroGPU" / "results" / "sp_tb_pilot.json"

CASES = [("Al", "JVASP-816", 3), ("Pb", "JVASP-961", 4), ("Sn", "JVASP-14601", 4), ("MgB2", "JVASP-19821", 8)]
RY_EV_A2 = 7.62  # hbar^2/(2 m_e) in eV A^2? Harrison uses hbar^2/m d^2 = 2*3.81/d^2; use 7.62 eV A^2
# Harrison eta for s,p (V = eta * 7.62 / d^2)
ETA_SS = -1.40
ETA_SP = 1.84
ETA_PP_S = 3.24
ETA_PP_P = -0.81


def orb_shells(el):
    e = Element(el)
    row = e.row
    keys = [f"{row}s", f"{row}p"]
    if el == "Mg":
        keys = ["3s"]  # Mg 3p empty; omit for stability
    energies = e.atomic_orbitals_eV
    out = []
    for k in keys:
        if k in energies:
            if k.endswith("s"):
                out.append((k, float(energies[k])))
            elif k.endswith("p"):
                for axis in ("px", "py", "pz"):
                    out.append((k[:-1] + axis, float(energies[k])))
    return out


def build_struct(atoms):
    lat = np.array(atoms["lattice_mat"], float)
    coords = np.array(atoms["coords"], float)
    st = Structure(Lattice(lat), atoms["elements"], coords,
                   coords_are_cartesian=bool(atoms.get("cartesian", True)), to_unit_cell=True)
    return st


def build_bonds(st):
    # use empirical atomic radii
    rad = [float(Element(e).atomic_radius or 1.5) for e in st.species]
    maxr = max(rad)
    nl = st.get_neighbor_list(r=max(5.0, 4.0 * maxr))
    ci, pi, off, dist = nl
    bonds = []
    seen = set()
    for i, j, R, d in zip(ci, pi, off, dist):
        i = int(i); j = int(j); R = tuple(int(x) for x in np.round(R).tolist())
        if i > j:
            continue
        if i == j and tuple(-x for x in R) < R:
            # keep one of ±R for self images
            continue
        d = float(d)
        if d < 1e-6:
            continue
        if d > 1.25 * (rad[i] + rad[j]):
            continue
        key = (i, j, R)
        if key in seen:
            continue
        seen.add(key)
        bonds.append((i, j, R, d))
    return bonds


def tb_hamiltonian(st, bonds, k_frac):
    elems = [str(s) for s in st.species]
    shells = [orb_shells(e) for e in elems]
    offsets = []
    off = 0
    for sh in shells:
        offsets.append(off)
        off += len(sh)
    norb = off
    lat = st.lattice.matrix
    H = np.zeros((norb, norb), dtype=complex)
    # on-site
    for a, sh in enumerate(shells):
        o = offsets[a]
        for idx, (name, en) in enumerate(sh):
            H[o + idx, o + idx] += en
    # bonds
    frac = st.frac_coords
    for i, j, R, d in bonds:
        vec = (frac[j] + np.array(R) - frac[i]) @ lat
        dist = np.linalg.norm(vec)
        if dist < 1e-6:
            continue
        n = vec / dist
        c2 = RY_EV_A2 / dist ** 2
        Vss = ETA_SS * c2
        Vsp = ETA_SP * c2
        Vpps = ETA_PP_S * c2
        Vppp = ETA_PP_P * c2
        si, sj = shells[i], shells[j]
        oi, oj = offsets[i], offsets[j]
        # phase for Bloch: exp(i k . R) (R in fractional coords; k fractional 2π)
        phase = np.exp(2j * np.pi * np.dot(k_frac, np.array(R, float)))
        # block matrix (only s,p; Mg may have only s)
        di = len(si); dj = len(sj)
        blk = np.zeros((di, dj), dtype=complex)
        # index of p in each shell: 1..3 if present
        for a_idx, (na, ea) in enumerate(si):
            for b_idx, (nb, eb) in enumerate(sj):
                la = "s" if na.endswith("s") else na[-1]
                lb = "s" if nb.endswith("s") else nb[-1]
                if la == "s" and lb == "s":
                    val = Vss
                elif la == "s" and lb in ("x", "y", "z"):
                    val = n[["x", "y", "z"].index(lb)] * Vsp
                elif la in ("x", "y", "z") and lb == "s":
                    val = n[["x", "y", "z"].index(la)] * Vsp
                else:
                    aa = ["x", "y", "z"].index(la); bb = ["x", "y", "z"].index(lb)
                    val = n[aa] * n[bb] * Vpps + ((1.0 if aa == bb else 0.0) - n[aa] * n[bb]) * Vppp
                blk[a_idx, b_idx] = val
        # add block and hermitian conjugate
        H[oi:oi + di, oj:oj + dj] += blk * phase
        H[oj:oj + dj, oi:oi + di] += blk.T * np.conj(phase)
    return H


def solve_case(name, jid, nelec, nk=10, sigma=0.12):
    raw = {x["jid"]: x for x in json.load(open(RAW, encoding="utf-8"))}
    st = build_struct(raw[jid]["atoms"])
    bonds = build_bonds(st)
    ks = np.stack(np.meshgrid(*[np.linspace(0, 1, nk, endpoint=False)] * 3, indexing="ij"), -1).reshape(-1, 3)
    evals = []
    for k in ks:
        H = tb_hamiltonian(st, bonds, k)
        w = np.linalg.eigvalsh(H)
        evals.append(w)
    eig = np.array(evals)  # (nk^3, norb)
    # fill nelec electrons: states per spin = nelec/2, quantile over all k-point eigenvalues (1 state per k per band per spin)
    flat = np.sort(eig.ravel())
    nspin_states = nelec / 2.0
    q = nspin_states / len(flat)
    # interpolate Fermi: use quantile
    eF = float(np.quantile(flat, q))
    # DOS at eF via gaussian smearing of all states (per cell per spin)
    gamma = sigma
    dosE = np.exp(-0.5 * ((eig - eF) / gamma) ** 2) / (gamma * math.sqrt(2 * math.pi))
    n0_spin = float(np.mean(dosE.sum(axis=1)))
    # bandwidth stats
    return {
        "name": name, "jid": jid, "n_atoms": len(st), "n_bonds": len(bonds),
        "n_orb": eig.shape[1], "nelec": nelec, "nk": nk,
        "sigma_eV": sigma, "eF": round(eF, 3),
        "N0_per_cell_per_spin": round(n0_spin, 4),
        "N0_per_atom_per_spin": round(n0_spin / len(st), 4),
        "band_min": round(float(eig.min()), 3), "band_max": round(float(eig.max()), 3),
        "bandwidth": round(float(eig.max() - eig.min()), 3),
    }


def main():
    out = []
    for name, jid, ne in CASES:
        r = solve_case(name, jid, ne)
        out.append(r)
        print(json.dumps(r, ensure_ascii=False))
    json.dump({"rows": out}, open(OUT, "w"), ensure_ascii=False, indent=2)
    print("saved", OUT)


if __name__ == "__main__":
    main()
