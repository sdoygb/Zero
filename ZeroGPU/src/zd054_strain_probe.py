#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd054_strain_probe.py — 形变势两通道的应变/压强导数核验。

模型（Zd014、Zd021、Zd042）：
  t(a)=t0*(a/a0)^(-n), e=eps_F/t 固定（固定填充）, Xi_d 常数,
  x=Xi_d/t, y=n*e, n_eff=x+y, lambda=C*(x+y)^2.
结论：
  d ln lambda / d ln a = 2 n x/(x+y).
  d ln lambda / d P = -(2 n/(3B)) x/(x+y).
"""
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "ZeroGPU" / "results" / "zd054_strain_probe.json"


def symbolic_check():
    a, a0, t0, n, e, Xi, C = sp.symbols("a a0 t0 n e Xi C", positive=True)
    t = t0 * (a / a0) ** (-n)
    x = Xi / t
    y = n * e
    lam = C * (x + y) ** 2
    slope = sp.simplify(a * sp.diff(lam, a) / lam)
    target = sp.simplify(2 * n * x / (x + y))
    diff = sp.simplify(slope - target)
    # general m: Xi_d ~ a^m
    m = sp.symbols("m", real=True)
    Xi_m = Xi * (a / a0) ** m
    x_m = Xi_m / t
    lam_m = C * (x_m + y) ** 2
    slope_m = sp.simplify(a * sp.diff(lam_m, a) / lam_m)
    target_m = sp.simplify(2 * (m + n) * x_m / (x_m + y))
    diff_m = sp.simplify(slope_m - target_m)
    return {
        "slope": str(slope),
        "target": str(target),
        "diff": str(diff),
        "general_m_diff": str(diff_m),
        "PASS": bool(diff == 0 and diff_m == 0),
    }


def numeric_check():
    rng = np.random.default_rng(0)
    rows = []
    ok = True
    for i in range(20):
        n = rng.uniform(1.5, 5.0)
        e = rng.uniform(0.05, 1.0)
        x0 = rng.uniform(0.05, 2.0)
        y0 = n * e
        C = rng.uniform(0.5, 2.0)
        a0 = 1.0
        t0 = 1.0
        Xi0 = x0 * t0
        a = np.linspace(0.999, 1.001, 201)
        t = t0 * (a / a0) ** (-n)
        x = Xi0 / t
        y = y0
        lam = C * (x + y) ** 2
        # derivative w.r.t ln a via central difference on ln lambda vs ln a
        lna = np.log(a)
        dlnlam = np.gradient(np.log(lam), lna)
        slope_num = float(dlnlam[np.argmin(np.abs(a - 1.0))])
        slope_exact = float(2 * n * x0 / (x0 + y0))
        rel = abs(slope_num - slope_exact) / max(1e-12, abs(slope_exact))
        ok &= rel < 5e-3
        rows.append({"n": round(float(n), 4), "x": round(float(x0), 4), "y": round(float(y0), 4),
                     "slope_num": round(slope_num, 6), "slope_exact": round(slope_exact, 6),
                     "rel_err": rel})
    return {"rows": rows, "max_rel_err": max(r["rel_err"] for r in rows), "PASS": bool(ok)}


def special_cases():
    # pure hopping: Xi=0 -> slope 0; pure on-site: e=0 -> slope 2n
    out = {}
    for name, Xi, e in (("pure_hopping", 0.0, 0.7), ("pure_onsite", 0.6, 0.0)):
        n = 2.0
        a = np.linspace(0.999, 1.001, 201)
        t = a ** (-n)
        x = Xi / t
        y = n * e
        lam = (x + y) ** 2
        slope_num = float(np.gradient(np.log(lam), np.log(a))[100])
        target = 0.0 if name == "pure_hopping" else 2 * n
        out[name] = {"slope_num": slope_num, "target": target,
                     "PASS": abs(slope_num - target) < 1e-3}
    return out


def pressure_check():
    # a(P)=a0*exp(-P/(3B)) -> d ln a/dP = -1/(3B)
    n, x, y, B = 2.0, 0.3, 0.5, 2.0
    P = np.linspace(-1e-4, 1e-4, 201)
    a = np.exp(-P / (3 * B))
    t = a ** (-n)
    xa = x / t  # Xi constant, x0=x at a=1
    ya = y
    lam = (xa + ya) ** 2
    slopeP_num = float(np.gradient(np.log(lam), P)[100])
    slopeP_exact = float(-2 * n / (3 * B) * x / (x + y))
    return {"slopeP_num": slopeP_num, "slopeP_exact": slopeP_exact,
            "rel_err": abs(slopeP_num - slopeP_exact) / abs(slopeP_exact),
            "PASS": abs(slopeP_num - slopeP_exact) / abs(slopeP_exact) < 1e-3}


def table():
    rows = []
    for n in (2.0, 5.0):
        for eta in (0.0, 0.25, 0.5, 0.75, 1.0):
            rows.append({"n": n, "eta_x_fraction": eta, "slope_dlnlambda_dlna": 2 * n * eta})
    return rows


def main():
    out = {
        "symbolic": symbolic_check(),
        "numeric": numeric_check(),
        "special_cases": special_cases(),
        "pressure": pressure_check(),
        "slope_table": table(),
    }
    out["ALL_PASS"] = bool(
        out["symbolic"]["PASS"]
        and out["numeric"]["PASS"]
        and all(v["PASS"] for v in out["special_cases"].values())
        and out["pressure"]["PASS"]
    )
    OUT.write_text(json.dumps(out, ensure_ascii=False, indent=2))
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0 if out["ALL_PASS"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
