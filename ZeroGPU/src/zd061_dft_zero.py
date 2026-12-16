#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd061_dft_zero.py — BMo 的 DFPT Zero 化测量：图本征→键级/键深→力常数/ω_log→λ→Tc。"""
import json, os, statistics
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd061_dft_zero.json")
RAD = {"B": 0.84, "Mo": 1.54, "Cr": 1.39, "Ir": 1.41, "V": 1.53, "Rh": 1.42,
       "Ni": 1.24, "P": 1.07}
MASS = {"B": 10.811, "Mo": 95.95, "Cr": 51.996, "Ir": 192.217, "V": 50.942,
        "Rh": 102.906, "Ni": 58.693, "P": 30.974}

jarvis = {r["jid"]: r for r in json.load(open(os.path.join(
    ZERO, "_staging", "材料库", "jarvis_epc_data_figshare_1058.json")))}
pairs = {p["jid"]: p for p in json.load(open(os.path.join(
    ZERO, "_staging", "实验Tc_匹配.json")))["pairs"]}
me = {r["jid"]: r for r in json.load(open(os.path.join(
    os.path.dirname(ZERO), "Zero261117", "data", "eliashberg_full.json")))["rows"]}


def zero_ize(jid):
    at = jarvis[jid]["atoms"]
    lat = np.array(at["lattice_mat"], float)
    cart = np.array(at["coords"], float)
    els = at["elements"]
    n = len(els)
    # graph: bond if distance < 1.25*(r_i+r_j), with minimum image for small cells
    bonds = []
    for i in range(n):
        for j in range(i + 1, n):
            d = np.linalg.norm(cart[i] - cart[j])
            # minimum image
            best = d
            for sx in (-1, 0, 1):
                for sy in (-1, 0, 1):
                    for sz in (-1, 0, 1):
                        v = cart[i] - cart[j] + np.array([sx, sy, sz]) @ lat
                        best = min(best, np.linalg.norm(v))
            if best < 1.25 * (RAD.get(els[i], 1.5) + RAD.get(els[j], 1.5)):
                bonds.append((i, j, best))
    # Hückel
    H = np.zeros((n, n))
    eps = {"B": 0.0, "Mo": -0.5}
    beta = -1.0
    for i in range(n):
        H[i, i] = eps.get(els[i], 0.0)
    for i, j, d in bonds:
        H[i, j] = H[j, i] = beta
    w, v = np.linalg.eigh(H)
    occ = n // 2
    P = 2.0 * v[:, :occ] @ v[:, :occ].T
    p = [2.0 * P[i, j] for i, j, d in bonds]
    D = [2.0 * pj * abs(beta) for pj in p]
    a = 2.0  # Å^-1, 具名常数
    mu = statistics.mean([MASS.get(els[i], 1) for i, j, d in bonds]) / 2.0
    conv = 1.602176634e-19 / 1e-20  # eV/Å^2 -> kg/s^2
    Phi = [2.0 * Dj * a * a for Dj in D]          # eV/Å^2
    om = [np.sqrt(ph * conv / (mu * 1.66053906660e-27)) / (2 * np.pi) / 1e12
          for ph in Phi]                          # THz
    om = [x for x in om if x > 0]
    wlog = float(np.exp(np.mean(np.log(om)))) if om else 0.0
    N0 = 0.1427 / abs(beta)                       # states/spin/eV
    lam = N0 * (np.mean(D) / abs(beta)) ** 2      # C=1 口径（Zc035 §5.5）
    return {"n": n, "bonds": len(bonds), "p": [round(x, 4) for x in p],
            "D_eV": [round(x, 4) for x in D], "Phi_eV_A2": [round(x, 3) for x in Phi],
            "omega_THz": [round(x, 3) for x in om], "wlog_THz": round(wlog, 3),
            "N0": round(N0, 4), "lambda_zero": round(float(lam), 4),
            "C": 1.0, "a_inv_A": a, "beta_eV": beta}


out = {}
for name, jid in (("BMo", "JVASP-37096"), ("Cr3Ir", "JVASP-19777"),
                  ("RhV3", "JVASP-19765"), ("MoNiP", "JVASP-14900")):
    if jid not in jarvis:
        continue
    z = zero_ize(jid)
    p = pairs.get(jid, {})
    m = me.get(jid, {})
    out[name] = {"jid": jid, "zero": z,
                 "jarvis": {"lam": p.get("lam"), "wlog": p.get("wlog"),
                            "Tc_db": p.get("Tc_db"), "Tc_me": m.get("Tc_full"),
                            "Tc_exp": p.get("Tc_exp")},
                 "ratio_lam": (round(z["lambda_zero"] / p["lam"], 3)
                               if p.get("lam") else None)}
json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
