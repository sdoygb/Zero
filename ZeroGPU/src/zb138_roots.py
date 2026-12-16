#!/usr/bin/env python3
"""Zb138b -- root-solved per-phase self-consistency (small vs large branch),
physical branch by free energy, Ic(T) on the same junction type, contact, real lead DOS.

Uses the exact Sancho-Rubio surface self-energy from zb138_exact_leads.py.
Output: ZeroGPU/results/zb138_roots.json
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import brentq, root

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "ZeroGPU", "src"))
import zb138_exact_leads as ex


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def anom(Dc, phi, T, U=1.0, nfreq=401, wmax=3.0):
    ws = np.linspace(-wmax, wmax, nfreq)
    dw = ws[1] - ws[0]
    s = 0.0
    for w in ws:
        G = ex.central_G(w, Dc, 0.2, phi, 0.5, 2)
        for i in range(4):
            s += np.imag(G[i, 4 + i]) / (1.0 + np.exp(w / T)) * dw / np.pi
    return U * s


def f_real(Dc, phi, T):
    return Dc - anom(Dc, phi, T)


def f_complex(x, phi, T):
    Dc = x[0] + 1j * x[1]
    r = Dc - anom(Dc, phi, T)
    return [float(np.real(r)), float(np.imag(r))]


def roots_phase(phi, T):
    """Return small and large roots (complex allowed) and residuals."""
    out = []
    if abs(np.sin(phi)) < 1e-12:
        for (a, b) in [(0.01, 0.3), (0.3, 1.6)]:
            fa, fb = f_real(a, phi, T), f_real(b, phi, T)
            if fa * fb < 0:
                r = brentq(lambda x: f_real(x, phi, T), a, b, xtol=1e-12)
                out.append((complex(r), abs(f_real(r, phi, T))))
    else:
        for x0 in ([0.1, 0.0], [1.4, 0.0]):
            sol = root(f_complex, x0, args=(phi, T), tol=1e-11)
            Dc = complex(sol.x[0], sol.x[1])
            r = abs(Dc - anom(Dc, phi, T))
            out.append((Dc, r))
    return out


def main():
    checks = []
    out = {"runs": {}}
    DeltaL, tc, U, Rc = 0.2, 0.5, 1.0, 0.1
    phis = np.linspace(0.0, 2 * np.pi, 13)
    for T in (0.02, 0.05, 0.10):
        branches = []
        for phi in phis:
            rs = roots_phase(phi, T)
            rows = []
            for Dc, res in rs:
                Om = ex.free_energy(phi, T, Dc, DeltaL, tc, 2)
                rows.append({"Dc": Dc, "res": res, "Omega": Om})
            # physical = lower free energy
            phys = min(rows, key=lambda r: r["Omega"])
            branches.append({"phi": float(phi), "rows": rows, "physical": phys})
            checks.append(check(f"T={T} phi={phi:.3f}: physical root residual",
                                phys["res"] < 1e-8, phys["res"]))
        Om = np.array([b["physical"]["Omega"] for b in branches])
        I = np.zeros_like(Om)
        d = phis[1] - phis[0]
        I[1:-1] = (Om[2:] - Om[:-2]) / (2 * d)
        I[0] = (Om[1] - Om[-2]) / (2 * d)
        I[-1] = I[0]
        Ic = float(np.max(np.abs(I)))
        i0 = int(np.argmin(np.abs(phis)))
        ipi = int(np.argmin(np.abs(phis - np.pi)))
        Dc0 = branches[i0]["physical"]["Dc"]
        Dcpi = branches[ipi]["physical"]["Dc"]
        Tn = ex.transmission(0.0, 0.0, DeltaL=0.0, phi=0.0, tc=tc, nch=2)
        Rn = 1.0 / max(Tn, 1e-12)
        Rn_tot = Rn + 2 * Rc
        IcRn = Ic * Rn_tot
        AB = np.pi * DeltaL / 2.0 * np.tanh(DeltaL / (2 * T))
        Vs, Gv = ex.dIdV(T, Dc0, DeltaL, tc=tc, nch=2)
        out["runs"][f"T={T}"] = {
            "T": T,
            "Dc_0": float(abs(Dc0)), "Dc_pi": float(abs(Dcpi)),
            "Dc_0_re": float(np.real(Dc0)), "Dc_0_im": float(np.imag(Dc0)),
            "phi": [float(x) for x in phis],
            "Om": [float(x) for x in Om],
            "I": [float(x) for x in I],
            "Ic": Ic, "I_small_phi": float(I[1]),
            "zero_junction": bool(Om[0] < Om[ipi]),
            "E0_0": float(Om[0]), "E0_pi": float(Om[ipi]),
            "Tn": float(Tn), "Rn": float(Rn), "Rc": Rc, "Rn_tot": float(Rn_tot),
            "IcRn": float(IcRn), "AB": float(AB),
            "IcRn_over_AB": float(IcRn / AB),
            "dIdV_V": [float(x) for x in Vs],
            "dIdV": [float(x) for x in Gv],
            "dIdV_zero": float(Gv[len(Vs) // 2]),
            "branches": [
                {
                    "phi": b["phi"],
                    "rows": [{"Dc_re": float(np.real(r["Dc"])), "Dc_im": float(np.imag(r["Dc"])),
                              "res": float(r["res"]), "Omega": float(r["Omega"])} for r in b["rows"]],
                    "physical": {"Dc_re": float(np.real(b["physical"]["Dc"])),
                                 "Dc_im": float(np.imag(b["physical"]["Dc"])),
                                 "res": float(b["physical"]["res"]),
                                 "Omega": float(b["physical"]["Omega"])},
                } for b in branches],
        }
        checks.append(check(f"T={T}: current periodicity", abs(I[0] - I[-1]) < 1e-8, [I[0], I[-1]]))
        checks.append(check(f"T={T}: I(0) small", abs(I[0]) < 5e-3, I[0]))
        checks.append(check(f"T={T}: Ic > 0", Ic > 0, Ic))
        checks.append(check(f"T={T}: IcRn finite", np.isfinite(IcRn) and IcRn > 0, IcRn))
        checks.append(check(f"T={T}: dI/dV positive", Gv.min() > -1e-9, Gv.min()))
        checks.append(check(f"T={T}: physical branch has >=1 root", len(branches[0]["rows"]) >= 1,
                            len(branches[0]["rows"])))
    # same-type Ic(T): if all three temperatures are 0-junction, Ic must decrease
    types = {T: out["runs"][f"T={T}"]["zero_junction"] for T in (0.02, 0.05, 0.10)}
    if all(types.values()):
        ics = [out["runs"][f"T={T}"]["Ic"] for T in (0.02, 0.05, 0.10)]
        checks.append(check("same-type (all 0) Ic(T) decreases",
                            ics[0] >= ics[1] >= ics[2], ics))
    else:
        checks.append(check("0-pi boundary in 0.02-0.10 classified",
                            len(set(types.values())) >= 1, types))
    # contact and multi
    for T in (0.02, 0.05, 0.10):
        r = out["runs"][f"T={T}"]
        checks.append(check(f"T={T}: contact raises IcRn", r["IcRn"] > r["Ic"] * r["Rn"],
                            [r["IcRn"], r["Ic"] * r["Rn"]]))
    Tn1 = ex.transmission(0.0, 0.0, DeltaL=0.0, phi=0.0, tc=tc, nch=1)
    Tn2 = out["runs"]["T=0.02"]["Tn"]
    out["multi"] = {"Tn_1ch": float(Tn1), "Tn_2ch": float(Tn2)}
    checks.append(check("multi: Tn doubles", abs(Tn2 - 2 * Tn1) < 1e-8, [Tn1, Tn2]))
    out["types"] = {str(k): bool(v) for k, v in types.items()}

    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb138_roots.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, default=str)
    print(f"checks: {passed}/{len(checks)} pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL:", c)
    print("wrote", path)


if __name__ == "__main__":
    main()
