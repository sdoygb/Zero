#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd107_chain.py — 量纲正确的桥：
ρ=(m/(ne²))Γ，Γ=g²∫_{2Δ}^∞ S_A ρ_ω n_B，∫S_A=⟨A²⟩。
无量纲“可参与耗散比例” = ∫_{2Δ}^∞ S_A / ⟨A²⟩ ≤ 1。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd107_chain.json")

def build(L, t=1.0):
    H = np.zeros((L, L), complex); S = np.zeros((L, L), complex)
    for i in range(L-1):
        H[i, i+1] = H[i+1, i] = -t; S[i, i+1] = 1.0
    J = -1j*t*(S - S.T)
    return H, J

out = {"meta": {"model": "L 开边界链，A=J（键电流）", "definition": "∫S_A=⟨A²⟩；比例=∫_{2Δ}^∞S_A/⟨A²⟩"}, "rows": []}
for L in (4, 6, 8):
    H, J = build(L); w, V = np.linalg.eigh(H)
    g = V[:, 0]; Jg = J @ g
    A2 = float(np.real(np.vdot(Jg, Jg)))
    weights = [abs(np.vdot(V[:, n], Jg))**2 for n in range(L)]
    tot = sum(weights)
    # 2Δ 用第 0-1 能隙的 2 倍作代理（2Δ=2*gap）；也可用 gap 本身
    gap = w[1]-w[0]
    above_2gap = sum(weights[n] for n in range(L) if w[n]-w[0] >= 2*gap-1e-9)
    out["rows"].append({"L": L, "A2": round(A2, 6), "intS": round(tot, 6),
                        "ratio_intS_A2": round(tot/A2, 8) if A2 else None,
                        "frac_above_2gap": round(above_2gap/A2, 6) if A2 else None})
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
