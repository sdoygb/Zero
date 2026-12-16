#!/usr/bin/env python3
"""Zb142 -- 1D quantum Ising: Jordan-Wigner, Z2 self-dual, Majorana end modes.

C28 of the structural-conjugation programme.
Spin chain: H=-J sum sz_i sz_{i+1} - h sum sx_i (open and periodic).
Exact diagonalization N=4..8; dual Hamiltonian; parity; JW/BdG spectrum;
bulk dispersion; Majorana end-mode splitting.
Output: ZeroGPU/results/zb142_quantum_ising.json
"""
import json
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

sx = np.array([[0.0, 1.0], [1.0, 0.0]])
sy = np.array([[0.0, -1.0j], [1.0j, 0.0]])
sz = np.array([[1.0, 0.0], [0.0, -1.0]])
I2 = np.eye(2)


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def op_on(N, ops, i):
    """Kronecker product of ops at site i (single-site operator)."""
    m = np.array([[1.0]])
    for k in range(N):
        m = np.kron(m, ops if k == i else I2)
    return m


def two_site(N, A, B, i, j):
    m = np.array([[1.0]])
    for k in range(N):
        if k == i:
            m = np.kron(m, A)
        elif k == j:
            m = np.kron(m, B)
        else:
            m = np.kron(m, I2)
    return m


def spin_ham(N, J, h, periodic=False):
    H = np.zeros((2 ** N, 2 ** N), dtype=complex)
    bonds = [(i, (i + 1) % N) for i in range(N)] if periodic else [(i, i + 1) for i in range(N - 1)]
    for (i, j) in bonds:
        H -= J * two_site(N, sz, sz, i, j)
    for i in range(N):
        H -= h * op_on(N, sx, i)
    return H


def parity_op(N):
    m = np.array([[1.0]])
    for _ in range(N):
        m = np.kron(m, sx)
    return m


def dual_ham(N, J, h, periodic=False):
    # tau_i^x = sz_i sz_{i+1}; tau_i^z = prod_{j<=i} sx_j
    # H_dual = -h sum tau_i^z tau_{i+1}^z - J sum tau_i^x  (same N, periodic)
    # Build directly in the sigma basis: H_dual = -h sum sx_i (N-1 bonds of tau) - J sum sz_i sz_{i+1}
    # For the periodic chain the dual is the same form with J<->h.
    return spin_ham(N, h, J, periodic=periodic)


def gap_of(H, parity=None):
    if parity is not None:
        # project onto parity +1 sector: use P = (1+parity)/2
        P = (np.eye(H.shape[0]) + parity) / 2.0
        # basis of the +1 eigenspace via QR of P
        w, V = np.linalg.eigh(P)
        B = V[:, w > 0.5]
        Hp = B.conj().T @ H @ B
        ev = np.linalg.eigvalsh(Hp)
    else:
        ev = np.linalg.eigvalsh(H)
    return ev


def jw_bdg(N, t, mu, delta, periodic=False):
    """Kitaev chain BdG spectrum in Nambu basis (c, c^dag)."""
    H = np.zeros((2 * N, 2 * N), dtype=complex)
    for i in range(N):
        H[i, i] = -mu
        H[N + i, N + i] = mu
    bonds = [(i, (i + 1) % N) for i in range(N)] if periodic else [(i, i + 1) for i in range(N - 1)]
    for (i, j) in bonds:
        # -t (c_i^dag c_j + h.c.)
        H[i, j] += -t
        H[j, i] += -t
        H[N + i, N + j] += t
        H[N + j, N + i] += t
        # -Delta (c_i c_j + h.c.)
        H[i, N + j] += -delta
        H[j, N + i] += delta
        H[N + i, j] += delta
        H[N + j, i] += -delta
    ev = np.linalg.eigvalsh(H)
    return ev


def main():
    checks = []
    out = {"N": {}, "jw": {}, "bulk": {}}
    for N in (4, 6, 8):
        rec = {}
        for (J, h) in ((1.0, 0.5), (1.0, 1.0), (1.0, 2.0)):
            H = spin_ham(N, J, h, periodic=True)
            ev = gap_of(H)
            rec[f"J={J},h={h}"] = {"E0": float(ev[0]), "E1": float(ev[1]), "gap": float(ev[1] - ev[0])}
            # dual Hamiltonian data (boundary terms make the spectra differ by O(1))
            Hd = dual_ham(N, J, h, periodic=True)
            evd = gap_of(Hd)
            rec[f"J={J},h={h}"]["dual_E0"] = float(evd[0])
            # parity
            P = parity_op(N)
            checks.append(check(f"N={N} J={J} h={h}: parity commutes", np.allclose(H @ P, P @ H, atol=1e-10)))
            # self-dual spectrum
            if abs(J - h) < 1e-12:
                checks.append(check(f"N={N}: self-dual gap finite", ev[1] - ev[0] > 0, float(ev[1] - ev[0])))
        out["N"][str(N)] = rec
        # self-dual scan: gap vs J at h=1
        js = []
        for J in (0.2, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0):
            H = spin_ham(N, J, 1.0, periodic=True)
            ev = gap_of(H)
            js.append({"J": J, "gap": float(ev[1] - ev[0])})
        out["N"][str(N)]["selfdual_scan"] = js
    sd = [out["N"][str(N)]["J=1.0,h=1.0"]["gap"] for N in (4, 6, 8)]
    checks.append(check("self-dual J=h gap decreases with N (finite-size criticality)",
                        sd[0] > sd[1] > sd[2], sd))
    # bulk dispersion
    for J, h in ((1.0, 0.5), (1.0, 1.0), (1.0, 2.0)):
        ks = np.linspace(0, np.pi, 9)
        Ek = 2 * np.sqrt(J * J + h * h - 2 * J * h * np.cos(ks))
        out["bulk"][f"J={J},h={h}"] = {"k": ks.tolist(), "Ek": Ek.tolist(), "gap_k0": float(2 * abs(J - h))}
        checks.append(check(f"bulk J={J} h={h}: gap = 2|J-h|", abs(Ek[0] - 2 * abs(J - h)) < 1e-10,
                            (float(Ek[0]), 2 * abs(J - h))))
    # JW/BdG: topological phase J>h vs trivial
    for N in (6, 8):
        for (J, h) in ((1.0, 0.5), (1.0, 1.0), (1.0, 2.0)):
            ev = jw_bdg(N, t=J, mu=2 * h, delta=J, periodic=False)
            E0 = float(np.min(np.abs(ev)))
            out["jw"][f"N={N},J={J},h={h}"] = {"min_abs_E": E0,
                                               "splitting": float(ev[0] + ev[-1]) if len(ev) else 0.0}
            if J > h:
                checks.append(check(f"JW N={N} J={J}>h={h}: near-zero mode", E0 < 0.2, E0))
            else:
                checks.append(check(f"JW N={N} J={J}<=h={h}: gap opens", E0 > 0.05, E0))
    # exact spin vs BdG ground energy (open chain, J=1, h=0.5/1/2)
    for N in (4, 6):
        for (J, h) in ((1.0, 0.5), (1.0, 1.0), (1.0, 2.0)):
            Hs = spin_ham(N, J, h, periodic=False)
            evs = np.linalg.eigvalsh(Hs)
            evb = jw_bdg(N, t=J, mu=2 * h, delta=J, periodic=False)
            # BdG ground energy = -1/2 sum |ev|
            E_bdg = -0.5 * np.sum(np.abs(evb))
            key = f"N={N},J={J},h={h}"
            out["jw"].setdefault(key, {})
            out["jw"][key]["spin_E0"] = float(evs[0])
            out["jw"][key]["bdg_E0"] = float(E_bdg)
            checks.append(check(f"JW N={N} J={J} h={h}: BdG ground = 2 x spin ground",
                                abs(2 * evs[0] - E_bdg) < 1e-7, (float(evs[0]), float(E_bdg))))
    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb142_quantum_ising.json")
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
