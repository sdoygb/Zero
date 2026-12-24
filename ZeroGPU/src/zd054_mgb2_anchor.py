#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd054_mgb2_anchor.py — Zd054 第二例外部锚：MgB2 的 phi = dlnλ/dlnV。

外部输入（arXiv:cond-mat/0203195，MgB2 压力模型）：
  B0 = 147.2 GPa, λ=0.87, μ*=0.10, γ_N=0.46, S=-1.13,
  γ_G = 1.2 / 1.83 / 2.3  ->  φ = S + 2 γ_G
  Table I: dlnTc/dP = -0.0199 / -0.0286 GPa^-1 (γ_G=1.83/2.3)
Zd054: φ = dlnλ/dlnV = (2n/3) η  ->  η = 3φ/(2n)
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "ZeroGPU" / "results" / "zd054_mgb2_anchor.json"

B0 = 147.2
S = -1.13
GAMMAS = [1.2, 1.83, 2.3]
N_LIST = [2.76, 4.0, 5.0]  # 2.76: Slater B-B p estimate; 4/5: sensitivity
DLNTC_DP = [0.0199, 0.0286]  # magnitude, GPa^-1, paper Table I (-1.99, -2.86 in 10^-2 GPa^-1)


def main():
    rows = []
    for g in GAMMAS:
        phi = S + 2 * g
        for n in N_LIST:
            eta = 3 * phi / (2 * n)
            rows.append({
                "gamma_G": g, "phi_dlnlambda_dlnV": round(phi, 3),
                "n": n, "eta_from_zd054": round(eta, 3),
                "dlnlambda_dP_GPa_inv": round(-phi / B0, 5),
            })
    out = {
        "inputs": {"B0_GPa": B0, "S": S, "gammas": GAMMAS, "n_list": N_LIST,
                   "dlnTc_dP_table_GPa_inv": [-x for x in DLNTC_DP]},
        "rows": rows,
        "notes": "phi from external MgB2 pressure model; eta=3*phi/(2n) under Zd054's single-band power-law model; n not directly known for MgB2.",
    }
    OUT.write_text(json.dumps(out, ensure_ascii=False, indent=2))
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
