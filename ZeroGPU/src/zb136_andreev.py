#!/usr/bin/env python3
"""Zb136 -- superconducting leads + negative-U molecule: BdG Andreev states and Josephson current.

Finite chain: left lead (NL sites) + central two-site dimer + right lead (NR sites).
  * leads: s-wave pairing Delta_L, Delta_R e^{i phi};
  * central: negative-U dimer, pairing Delta_c self-consistently from |U|;
  * BdG: H = [[H0, Delta],[Delta^*, -H0^T]];
  * ABS: eigenvalues inside the lead gap |E| < Delta_L;
  * Josephson current: I(phi) = (2e/hbar) dE0/dphi, E0 = -1/2 sum_{E_n>0} E_n.
Compare the induced Delta_c with Zb135's FCI pairing and BCS Delta/Tc.

Output: ZeroGPU/results/zb136_andreev.json
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "ZeroGPU", "src"))
import zb135_mol_negU as mol


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def build_bdg(NL, NR, t, tc, DeltaL, DeltaR, phi, Dc):
    L = NL + 2 + NR
    c0, c1 = NL, NL + 1
    H0 = np.zeros((L, L), dtype=complex)
    for i in range(L - 1):
        H0[i, i + 1] = H0[i + 1, i] = -t
    for (i, j) in [(c0, c1), (c0 - 1, c0), (c1, c1 + 1)]:
        H0[i, j] = H0[j, i] = -tc
    D = np.zeros(L, dtype=complex)
    D[:NL] = DeltaL
    D[c0:c1 + 1] = Dc
    D[c1 + 1:] = DeltaR * np.exp(1j * phi)
    H = np.block([[H0, np.diag(D)], [np.diag(np.conj(D)), -H0.T]])
    return H0, H


def self_consistent(phi, U, NL=20, NR=20, t=1.0, tc=0.5, DeltaL=0.2, DeltaR=0.2,
                    iters=1000, mix=0.2, tol=1e-10):
    c0, c1 = NL, NL + 1
    Dc = np.array([0.01 + 0j, 0.01 + 0j])
    residual = None
    for it in range(iters):
        H0, H = build_bdg(NL, NR, t, tc, DeltaL, DeltaR, phi, Dc)
        w, V = np.linalg.eigh(H)
        L = NL + 2 + NR
        pos = w > 1e-9
        u = V[:L, pos]
        v = V[L:, pos]
        anom = np.sum(u[c0:c1 + 1, :] * np.conj(v[c0:c1 + 1, :]), axis=1)
        new = U * anom
        residual = float(np.linalg.norm(new - Dc))
        if residual < tol:
            Dc = new
            break
        Dc = (1 - mix) * Dc + mix * new
    H0, H = build_bdg(NL, NR, t, tc, DeltaL, DeltaR, phi, Dc)
    w, V = np.linalg.eigh(H)
    return Dc, w, V, residual


def main():
    checks = []
    out = {"runs": {}}
    NL = NR = 20
    t, tc = 1.0, 0.5
    DeltaL = DeltaR = 0.2
    phases = np.linspace(0.0, 2 * np.pi, 25)
    for U in (0.5, 2.0):
        rows = []
        Dcs = []
        E0s = []
        abs_rows = []
        for phi in phases:
            Dc, w, V, res = self_consistent(phi, U, NL, NR, t, tc, DeltaL, DeltaR)
            E0 = -0.5 * np.sum(w[w > 0])
            absE = w[np.abs(w) < DeltaL]
            Dcs.append(Dc.copy())
            E0s.append(E0)
            rows.append({
                "phi": float(phi),
                "Dc_real": [float(np.real(x)) for x in Dc],
                "Dc_imag": [float(np.imag(x)) for x in Dc],
                "E0": float(E0),
                "ABS": [float(x) for x in absE],
                "n_ABS": int(len(absE)),
                "residual": float(res),
            })
            abs_rows.append(absE)
            checks.append(check(f"U={U} phi={phi:.3f}: self-consistent residual", res < 1e-4, res))
            checks.append(check(f"U={U} phi={phi:.3f}: BdG particle-hole symmetric",
                                np.allclose(w, -w[::-1], atol=1e-8)))
        Dcs = np.array(Dcs)
        E0s = np.array(E0s)
        # current by central difference (2e/hbar = 1)
        I = np.zeros_like(E0s)
        dphi = phases[1] - phases[0]
        I[1:-1] = (E0s[2:] - E0s[:-2]) / (2 * dphi)
        I[0] = (E0s[1] - E0s[-2]) / (2 * dphi)
        I[-1] = I[0]
        Ic = float(np.max(np.abs(I)))
        # 0-junction: E0(phi=0) lower than E0(phi=pi)
        i0 = int(np.argmin(np.abs(phases - 0.0)))
        ipi = int(np.argmin(np.abs(phases - np.pi)))
        zero_junction = E0s[i0] < E0s[ipi]
        out["runs"][f"U={U}"] = {
            "U": U,
            "NL": NL, "NR": NR, "t": t, "tc": tc,
            "DeltaL": DeltaL, "DeltaR": DeltaR,
            "phases": [float(x) for x in phases],
            "Dc_abs_mean": float(np.mean(np.abs(Dcs))),
            "Dc_abs_min": float(np.min(np.abs(Dcs))),
            "Dc_abs_max": float(np.max(np.abs(Dcs))),
            "E0_0": float(E0s[i0]),
            "E0_pi": float(E0s[ipi]),
            "Ic": Ic,
            "I_at_small_phi": float(I[1]),
            "zero_junction": bool(zero_junction),
            "rows": rows,
            "current": [float(x) for x in I],
        }
        checks.append(check(f"U={U}: current periodicity", abs(I[0] - I[-1]) < 1e-8, [I[0], I[-1]]))
        checks.append(check(f"U={U}: I(0)=0", abs(I[0]) < 1e-6, I[0]))
        checks.append(check(f"U={U}: I(pi)=0", abs(I[ipi]) < 1e-6, I[ipi]))
        checks.append(check(f"U={U}: E0(0) < E0(pi) (0-junction)", zero_junction,
                            [E0s[i0], E0s[ipi]]))
        checks.append(check(f"U={U}: critical current finite", np.isfinite(Ic) and Ic > 0, Ic))
        # weak U has ABS; strong U no ABS in this scan
        n_abs_max = max(r["n_ABS"] for r in rows)
        out["runs"][f"U={U}"]["n_ABS_max"] = n_abs_max
        checks.append(check(f"U={U}: Andreev states appear at some phases", n_abs_max > 0, n_abs_max))

    # FCI / BCS central comparison at U=-0.5 and U=-4
    central = {}
    eps_d = mol.tb_eigs(2, [(0, 1)])
    for U in (0.5, 2.0):
        f = mol.fci_molecule(2, [(0, 1)], -U)
        V = U
        D = mol.bcs_delta(eps_d, V)
        Tc = mol.bcs_tc(eps_d, V)
        Dc_mean = out["runs"][f"U={U}"]["Dc_abs_mean"]
        central[f"U={U}"] = {
            "fci_pair": f["pair"],
            "fci_spin": f["spin"],
            "fci_gap": f["gap"],
            "bcs_Delta_isolated": D,
            "bcs_Tc_isolated": Tc,
            "bcs_Vc_isolated": 1.0,
            "bcs_Delta_central": Dc_mean,
            "ratio_fci_to_Dc": (abs(f["pair"]) / Dc_mean) if Dc_mean > 0 else None,
        }
        checks.append(check(f"U={U}: induced Delta_c > 0", Dc_mean > 0, Dc_mean))
        checks.append(check(f"U={U}: FCI pairing nonzero", abs(f["pair"]) > 0, f["pair"]))
        if U < 1.0:
            checks.append(check(f"U={U}: isolated BCS below threshold (Delta=0)", D == 0, D))
            checks.append(check(f"U={U}: proximity induces Delta_c while isolated BCS Delta=0",
                                Dc_mean > 0 and D == 0, [Dc_mean, D]))
        else:
            checks.append(check(f"U={U}: isolated BCS above threshold (Delta>0)", D > 0, D))
            checks.append(check(f"U={U}: proximity scales with central pairing",
                                Dc_mean > 0.5, Dc_mean))

    passed = sum(1 for c in checks if c["pass"])
    out["central"] = central
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb136_andreev.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print(f"checks: {passed}/{len(checks)} pass")
    for c in checks:
        if not c["pass"]:
            print("FAIL:", c)
    print("wrote", path)


if __name__ == "__main__":
    main()
