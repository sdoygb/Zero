#!/usr/bin/env python3
"""Zb135 -- molecular negative-U junction: dimer and 2x2 plaquette FCI vs BCS Delta/Tc.

Central molecule: two-site dimer and four-site 2x2 plaquette (4-cycle), half filling.
  * FCI: exact pairing <eta_i^dag eta_j>, spin <S_i^+ S_j^->, P block, U -> -U dictionary.
  * BCS: same tight-binding stage; finite-spectrum gap equation and Tc; V = |U|.
  * Compare the FCI pairing (attractive) to the BCS Delta and Tc; test the Zb134
    pairing<->spin dictionary on these molecular models.
  * Lead coupling: Lorentzian broadening Gamma of the central levels; BCS Tc(Gamma)
    as the junction-environment scan (central molecule only; proximity gap is next).

Output: ZeroGPU/results/zb135_mol_negU.json
"""
import itertools
import json
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import sys

sys.path.insert(0, os.path.join(ROOT, "ZeroGPU", "src"))
import zb134_ph_fci as ph

_trapz = getattr(np, "trapezoid", None)
if _trapz is None:
    _trapz = np.trapz


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def build_H_graph(L, bonds, t, U, dets, index):
    n = len(dets)
    H = np.zeros((n, n), dtype=float)
    for col, mask in enumerate(dets):
        dbl = 0
        for i in range(L):
            if (mask >> (2 * i)) & 1 and (mask >> (2 * i + 1)) & 1:
                dbl += 1
        H[col, col] += U * dbl
        for (i, j) in bonds:
            for s in (0, 1):
                p, q = 2 * i + s, 2 * j + s
                bp, bq = (mask >> p) & 1, (mask >> q) & 1
                if bp and not bq:
                    new = mask ^ (1 << p) ^ (1 << q)
                    H[index[new], col] += -t * ph.hop_sign(mask, p, q)
                elif bq and not bp:
                    new = mask ^ (1 << p) ^ (1 << q)
                    H[index[new], col] += -t * ph.hop_sign(mask, q, p)
    return H


def tb_eigs(L, bonds):
    A = np.zeros((L, L))
    for (i, j) in bonds:
        A[i, j] = A[j, i] = -1.0
    return np.linalg.eigvalsh(A)


def bcs_delta(eps, V, mu=0.0, D_hi=20.0):
    N = len(eps)
    d = (eps - mu) ** 2

    def f(D):
        return V * np.sum(1.0 / (2.0 * np.sqrt(d + D * D))) - 1.0

    if f(1e-9) <= 0:
        return 0.0
    lo, hi = 1e-9, D_hi
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def bcs_tc(eps, V, mu=0.0, T_hi=50.0):
    N = len(eps)
    d = np.abs(eps - mu)
    # zero levels: the T -> 0 limit is 1/(2T); keep a small floor for the sum
    def f(T):
        x = np.maximum(d, 1e-12) / (2.0 * T)
        return V * np.sum(np.tanh(x) / (2.0 * np.maximum(d, 1e-12))) - 1.0

    if f(T_hi) > 0:
        return float("inf")
    lo, hi = 1e-12, T_hi
    if f(lo) < 0:
        return 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def bcs_pair_amp(eps, V, mu=0.0):
    """(1/N) sum Delta/(2E_k) at T=0; a dimensionless pairing amplitude."""
    D = bcs_delta(eps, V, mu)
    if D == 0:
        return 0.0
    E = np.sqrt((eps - mu) ** 2 + D * D)
    return float(np.mean(D / (2.0 * E)))


def fci_molecule(L, bonds, U):
    dets, index = ph.basis_half(L)
    H = build_H_graph(L, bonds, 1.0, U, dets, index)
    P, _ = ph.build_P(L, dets, index)
    comm = float(np.max(np.abs(H @ P - P @ H)))
    w, V = np.linalg.eigh(H)
    gs = V[:, 0]
    par = float(gs @ P @ gs)
    pair = 0.0
    spin = 0.0
    for i in range(L):
        for j in range(i + 1, L):
            pair += ph.pair_corr(gs, i, j, dets, index, L)
            spin += ph.spin_corr(gs, i, j, dets, index, L)
    evP = np.linalg.eigvalsh(P)
    npl = int(np.sum(evP > 0.5))
    nmi = int(np.sum(evP < -0.5))
    return {
        "dim": len(dets),
        "U": U,
        "E0": float(w[0]),
        "E1": float(w[1]),
        "gap": float(w[1] - w[0]),
        "commutator": comm,
        "P_plus": npl,
        "P_minus": nmi,
        "parity": par,
        "pair": float(pair),
        "spin": float(spin),
        "H": H,
        "dets": dets,
        "index": index,
    }


def main():
    checks = []
    out = {"models": {}}
    models = {
        "dimer": {"L": 2, "bonds": [(0, 1)]},
        "plaquette": {"L": 4, "bonds": [(0, 1), (1, 2), (2, 3), (3, 0)]},
    }
    for name, m in models.items():
        L, bonds = m["L"], m["bonds"]
        eps = tb_eigs(L, bonds)
        rows = []
        for U in (-1.0, -2.0, -4.0, 4.0):
            r = fci_molecule(L, bonds, U)
            V = abs(U)
            D = bcs_delta(eps, V)
            Tc = bcs_tc(eps, V)
            amp = bcs_pair_amp(eps, V)
            rows.append({
                "U": U,
                "dim": r["dim"],
                "E0": r["E0"],
                "E1": r["E1"],
                "gap": r["gap"],
                "commutator": r["commutator"],
                "P_plus": r["P_plus"],
                "P_minus": r["P_minus"],
                "parity": r["parity"],
                "pair": r["pair"],
                "spin": r["spin"],
                "V": V,
                "Delta": D,
                "Tc": Tc,
                "bcs_pair_amp": amp,
                "pair_over_Delta": (r["pair"] / D) if D else None,
            })
            checks.append(check(f"{name} U={U}: [H,P]=0", r["commutator"] < 1e-9, r["commutator"]))
            checks.append(check(f"{name} U={U}: P blocks equal", r["P_plus"] == r["P_minus"],
                                [r["P_plus"], r["P_minus"]]))
            checks.append(check(f"{name} U={U}: ground state P parity", abs(abs(r["parity"]) - 1) < 1e-6,
                                r["parity"]))
        # U -> -U dictionary on this molecule
        byU = {round(row["U"], 6): row for row in rows}
        spec_shift = abs((byU[4.0]["E0"] - byU[-4.0]["E0"]) - 4.0 * L / 2)
        pair_swap = abs(byU[-4.0]["pair"] - byU[4.0]["spin"])
        spin_swap = abs(byU[-4.0]["spin"] - byU[4.0]["pair"])
        out["models"][name] = {
            "L": L,
            "bonds": bonds,
            "eps": [float(x) for x in eps],
            "rows": rows,
            "spectral_shift_4": spec_shift,
            "pair_swap_4": pair_swap,
            "spin_swap_4": spin_swap,
        }
        checks.append(check(f"{name}: E0(-4) - E0(+4) = 4L/2", spec_shift < 1e-8, spec_shift))
        checks.append(check(f"{name}: pair(-4) = spin(+4)", pair_swap < 1e-8, pair_swap))
        checks.append(check(f"{name}: spin(-4) = pair(+4)", spin_swap < 1e-8, spin_swap))

        # BCS sanity: Delta > 0 for V above the finite-spectrum threshold
        Vc = 2.0 / np.sum(1.0 / np.abs(eps)) if np.all(np.abs(eps) > 1e-12) else 0.0
        out["models"][name]["Vc"] = float(Vc)
        for row in rows:
            if row["V"] > Vc + 1e-9:
                checks.append(check(f"{name} V={row['V']}: BCS Delta > 0", row["Delta"] > 0, row["Delta"]))
            checks.append(check(f"{name} V={row['V']}: BCS Tc >= 0", row["Tc"] >= 0, row["Tc"]))

        # comparison trend: FCI pairing magnitude vs BCS Delta across |U|
        abs_rows = [row for row in rows if row["U"] < 0]
        pair_mag = [abs(row["pair"]) for row in abs_rows]
        delta_mag = [row["Delta"] for row in abs_rows]
        monotone = all(pair_mag[i] <= pair_mag[i + 1] + 1e-9 for i in range(len(pair_mag) - 1))
        monotone_d = all(delta_mag[i] <= delta_mag[i + 1] + 1e-9 for i in range(len(delta_mag) - 1))
        out["models"][name]["pair_monotone"] = monotone
        out["models"][name]["delta_monotone"] = monotone_d
        checks.append(check(f"{name}: |FCI pairing| grows with |U|", monotone, pair_mag))
        checks.append(check(f"{name}: BCS Delta grows with |U|", monotone_d, delta_mag))

        # lead broadening scan: BCS Tc(Gamma) with a Lorentzian central DOS
        gammas = [0.0, 0.5, 1.0, 2.0]
        lead_rows = []
        for g in gammas:
            # sample the Lorentzian-broadened central DOS on a grid
            grid = np.linspace(-8.0, 8.0, 4001)
            dos = np.zeros_like(grid)
            for e in eps:
                dos += (g / (2 * np.pi)) / ((grid - e) ** 2 + (g / 2) ** 2) if g > 0 else 0.0
            if g == 0:
                lead_rows.append({"Gamma": 0.0, "Tc_broadened": bcs_tc(eps, abs(rows[2]["V"]))})
                continue
            # BCS Tc with the broadened DOS: 1 = V * int dos(e) tanh(|e|/2T)/(2|e|)
            V = abs(rows[2]["V"])
            def f(T):
                x = np.maximum(np.abs(grid), 1e-9) / (2 * T)
                return V * _trapz(dos * np.tanh(x) / (2.0 * np.maximum(np.abs(grid), 1e-9)), grid) - 1.0
            lo, hi = 1e-8, 50.0
            if f(hi) > 0:
                Tc = float("inf")
            elif f(lo) < 0:
                Tc = 0.0
            else:
                for _ in range(150):
                    mid = 0.5 * (lo + hi)
                    if f(mid) > 0:
                        lo = mid
                    else:
                        hi = mid
                Tc = 0.5 * (lo + hi)
            lead_rows.append({"Gamma": g, "Tc_broadened": Tc})
        out["models"][name]["lead_scan"] = lead_rows
        checks.append(check(f"{name}: lead broadening scan has finite entries",
                            all(np.isfinite(r["Tc_broadened"]) for r in lead_rows), lead_rows))

    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb135_mol_negU.json")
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
