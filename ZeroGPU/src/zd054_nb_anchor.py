#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd054_nb_anchor.py — Zd054 的第一例实验锚：Nb 的压强导数。

外部读数（F）：
  - d ln lambda / dP = -0.0047 GPa^-1（Neve & Rapp 1983，Nb，0-1 GPa）
  - B_Nb = 172.05 GPa（Materials Project mp-75，VRH）
  - lambda_Nb ≈ 1.05、omega_log ≈ 229 K（外部实验表；用作对照）
公式（Zd054）：
  eta = x/(x+y) = -(3B/(2n)) dlnlambda/dP
  dlnlambda/dlnV = -B dlnlambda/dP = (2n/3) eta
  |x+y| = sqrt(lambda/C); |x| = eta*|x+y|, |y| = (1-eta)*|x+y|
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "ZeroGPU" / "results" / "zd054_nb_anchor.json"

B_NB = 172.05            # GPa, MP mp-75 VRH
DLAM_DP = -0.0047        # GPa^-1, Neve & Rapp 1983
LAMBDA_LIT = 1.05        # external table (Nb)
LAMBDA_JARVIS = 0.7741   # JARVIS field lambda
C_ENDS = (1.366, 0.455)  # Zd014: g_L=1 / 1/3
N_RANGE = (4.5, 5.0, 5.5)


def main():
    dlnV = -B_NB * DLAM_DP  # dlnlambda/dlnV
    rows = []
    ok = True
    for n in N_RANGE:
        eta = -3.0 * B_NB / (2.0 * n) * DLAM_DP
        # route 2: (2n/3)*eta = dlnV
        eta_from_v = 3.0 * dlnV / (2.0 * n)
        ok &= abs(eta - eta_from_v) < 1e-12
        for lam_name, lam in (("lit", LAMBDA_LIT), ("jarvis", LAMBDA_JARVIS)):
            for C in C_ENDS:
                s = math.sqrt(lam / C)
                x = eta * s
                y = (1 - eta) * s
                rows.append({
                    "n": n, "lambda_source": lam_name, "lambda": lam,
                    "C": C, "eta": round(eta, 4), "x": round(x, 4), "y": round(y, 4),
                    "x_over_y": round(x / y, 4) if y else None,
                })
    # baseline: pure-hopping prediction would be dlnV = 0
    out = {
        "inputs": {"B_GPa": B_NB, "dlnlambda_dP_GPa_inv": DLAM_DP,
                   "lambda_lit": LAMBDA_LIT, "lambda_jarvis": LAMBDA_JARVIS,
                   "C_ends": list(C_ENDS), "n_range": list(N_RANGE)},
        "dlnlambda_dlnV": round(dlnV, 4),
        "eta_range": [round(-3.0 * B_NB / (2.0 * n) * DLAM_DP, 4) for n in N_RANGE],
        "rows": rows,
        "checks": {
            "dlnlambda_dP_negative": bool(DLAM_DP < 0),
            "dlnlambda_dlnV_positive": bool(dlnV > 0),
            "eta_between_0_and_1": bool(all(0 < -3.0 * B_NB / (2.0 * n) * DLAM_DP < 1 for n in N_RANGE)),
            "two_routes_agree": bool(ok),
            "PASS": bool(DLAM_DP < 0 and dlnV > 0 and ok and
                         all(0 < -3.0 * B_NB / (2.0 * n) * DLAM_DP < 1 for n in N_RANGE)),
        },
    }
    OUT.write_text(json.dumps(out, ensure_ascii=False, indent=2))
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0 if out["checks"]["PASS"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
