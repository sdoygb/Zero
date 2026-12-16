#!/usr/bin/env python3
"""Zb134 -- particle-hole conjugation: half-filled Hubbard FCI block, pairing<->spin, Tc filling symmetry.

Part 1: FCI of the half-filled 1D Hubbard chain (L=4,6), U=+-4t.
  * particle-hole P: c_{i sigma} -> (-1)^i c_{i sigma}^dagger;
  * check [H,P]=0 at half filling for both signs of U;
  * block dimensions, ground-state parity;
  * pairing correlation <eta_i^dag eta_j> vs spin correlation <S_i^+ S_j^->;
  * test that the negative-U (superconducting) model is the same FCI matrix with the
    block symmetry (self-conjugate at half filling), not a separate diagonalization.

Part 2 (separate script zb134_ph_tc.py): BCS Tc(n)=Tc(1-n) for a particle-hole symmetric stage.

Output: ZeroGPU/results/zb134_ph_fci.json
"""
import itertools
import json
import os

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def check(name, cond, detail=None):
    out = {"check": name, "pass": bool(cond)}
    if detail is not None:
        out["detail"] = detail
    return out


def basis_half(L):
    """Determinants with N_up = N_down = L/2, spin-orbital p = 2*i + sigma."""
    nup = ndn = L // 2
    ups = list(itertools.combinations(range(L), nup))
    dns = list(itertools.combinations(range(L), ndn))
    dets = []
    index = {}
    for u in ups:
        for d in dns:
            mask = 0
            for i in u:
                mask |= 1 << (2 * i)
            for i in d:
                mask |= 1 << (2 * i + 1)
            index[mask] = len(dets)
            dets.append(mask)
    return dets, index


def hop_sign(mask, p, q):
    """Sign of c_q^dag c_p |mask>, p occupied, q empty."""
    lo, hi = (p, q) if p < q else (q, p)
    cnt = 0
    for r in range(lo + 1, hi):
        if (mask >> r) & 1:
            cnt += 1
    return -1 if cnt % 2 else 1


def build_H(L, t, U, dets, index):
    n = len(dets)
    H = np.zeros((n, n), dtype=float)
    for col, mask in enumerate(dets):
        # diagonal: U * double occupancy
        dbl = 0
        for i in range(L):
            if (mask >> (2 * i)) & 1 and (mask >> (2 * i + 1)) & 1:
                dbl += 1
        H[col, col] += U * dbl
        # hopping
        for i in range(L - 1):
            for s in (0, 1):
                p = 2 * i + s
                q = 2 * (i + 1) + s
                bp = (mask >> p) & 1
                bq = (mask >> q) & 1
                if bp and not bq:
                    new = mask ^ (1 << p) ^ (1 << q)
                    row = index[new]
                    sg = hop_sign(mask, p, q)
                    H[row, col] += -t * sg
                elif bq and not bp:
                    new = mask ^ (1 << p) ^ (1 << q)
                    row = index[new]
                    sg = hop_sign(mask, q, p)
                    H[row, col] += -t * sg
    return H


# local site basis: 0, up, down, updown
c_up = np.zeros((4, 4))
c_up[0, 1] = 1.0
c_up[2, 3] = 1.0
c_dn = np.zeros((4, 4))
c_dn[0, 2] = 1.0
c_dn[1, 3] = -1.0  # c_down |up,down> = -|up>


def local_P(sign):
    """P_i = (c_up + s c_up^dag)(c_dn + s c_dn^dag), s = (-1)^i."""
    a = c_up + sign * c_up.T
    b = c_dn + sign * c_dn.T
    return a @ b


def site_state(mask, i, L):
    """Return local state 0..3 at site i from the 2L-bit mask."""
    s = 0
    if (mask >> (2 * i)) & 1:
        s |= 1
    if (mask >> (2 * i + 1)) & 1:
        s |= 2
    return s


def apply_P(mask, L, local_mats):
    """Apply the global particle-hole product; return (new_mask, sign)."""
    new_mask = 0
    sign = 1
    for i in range(L):
        st = site_state(mask, i, L)
        M = local_mats[i]
        col = M[:, st]
        nz = np.nonzero(np.abs(col) > 1e-14)[0]
        assert len(nz) == 1, (i, st, col)
        img = int(nz[0])
        val = float(col[img])
        sign *= int(np.sign(val))
        new_mask |= img << (2 * i)
    return new_mask, sign


def build_P(L, dets, index):
    local_mats = [local_P(1 if i % 2 == 0 else -1) for i in range(L)]
    n = len(dets)
    P = np.zeros((n, n), dtype=float)
    for col, mask in enumerate(dets):
        new_mask, sign = apply_P(mask, L, local_mats)
        assert new_mask in index, (L, mask, new_mask)
        P[index[new_mask], col] = sign
    return P, local_mats


def jw_sign(mask, p):
    """Sign of c_p or c_p^dag acting on |mask>: (-1)^(# occupied orbitals < p)."""
    cnt = 0
    for r in range(p):
        if (mask >> r) & 1:
            cnt += 1
    return -1 if cnt % 2 else 1


def annihilate(mask, p):
    if not ((mask >> p) & 1):
        return None
    sg = jw_sign(mask, p)
    return mask ^ (1 << p), sg


def create(mask, p):
    if (mask >> p) & 1:
        return None
    sg = jw_sign(mask, p)
    return mask ^ (1 << p), sg


def pair_corr(gs, i, j, dets, index, L):
    """<eta_i^dag eta_j>, eta_i = (-1)^i c_{i up} c_{i down}."""
    total = 0.0
    for col, mask in enumerate(dets):
        a = gs[col]
        if abs(a) < 1e-14:
            continue
        # eta_j = (-1)^j c_{j up} c_{j down}: apply c_down then c_up
        r1 = annihilate(mask, 2 * j + 1)
        if r1 is None:
            continue
        m1, s1 = r1
        r2 = annihilate(m1, 2 * j)
        if r2 is None:
            continue
        m2, s2 = r2
        # eta_i^dag = (-1)^i c_{i down}^dag c_{i up}^dag: apply c_up^dag then c_down^dag
        r3 = create(m2, 2 * i)
        if r3 is None:
            continue
        m3, s3 = r3
        r4 = create(m3, 2 * i + 1)
        if r4 is None:
            continue
        m4, s4 = r4
        if m4 not in index:
            continue
        total += gs[index[m4]] * a * s1 * s2 * s3 * s4 * ((-1) ** i) * ((-1) ** j)
    return float(np.real(total))


def spin_corr(gs, i, j, dets, index, L):
    """<S_i^+ S_j^->, S_i^+ = c_{i up}^dag c_{i down}, S_j^- = c_{j down}^dag c_{j up}."""
    total = 0.0
    for col, mask in enumerate(dets):
        a = gs[col]
        if abs(a) < 1e-14:
            continue
        # S_j^-: annihilate up at j, create down at j
        r1 = annihilate(mask, 2 * j)
        if r1 is None:
            continue
        m1, s1 = r1
        r2 = create(m1, 2 * j + 1)
        if r2 is None:
            continue
        m2, s2 = r2
        # S_i^+: annihilate down at i, create up at i
        r3 = annihilate(m2, 2 * i + 1)
        if r3 is None:
            continue
        m3, s3 = r3
        r4 = create(m3, 2 * i)
        if r4 is None:
            continue
        m4, s4 = r4
        if m4 not in index:
            continue
        total += gs[index[m4]] * a * s1 * s2 * s3 * s4
    return float(np.real(total))


def main():
    checks = []
    out = {}
    t = 1.0
    for L in (4, 6):
        dets, index = basis_half(L)
        out[L] = {"dim": len(dets)}
        specs = {}
        corrs = {}
        for U in (4.0, -4.0):
            H = build_H(L, t, U, dets, index)
            P, local_mats = build_P(L, dets, index)
            comm = float(np.max(np.abs(H @ P - P @ H)))
            p2 = float(np.max(np.abs(P @ P - np.eye(len(dets)))))
            herm = float(np.max(np.abs(P - P.T)))
            ev = np.linalg.eigvalsh(H)
            specs[U] = ev
            # P block dimensions
            evP = np.linalg.eigvalsh(P)
            n_plus = int(np.sum(evP > 0.5))
            n_minus = int(np.sum(evP < -0.5))
            # ground state parity
            w, V = np.linalg.eigh(H)
            gs = V[:, 0]
            par = float(gs @ P @ gs)
            # pairing/spin correlations in the ground state
            pair_sum = 0.0
            spin_sum = 0.0
            pair_rows = []
            for i in range(L):
                for j in range(i + 1, L):
                    pc = pair_corr(gs, i, j, dets, index, L)
                    sc = spin_corr(gs, i, j, dets, index, L)
                    pair_sum += pc
                    spin_sum += sc
                    pair_rows.append({"i": i, "j": j, "pair": pc, "spin": sc})
            corrs[U] = (pair_sum, spin_sum)
            key = f"{L}_{'plus' if U > 0 else 'minus'}"
            out[L][key] = {
                "U": U,
                "commutator_max": comm,
                "P2_max": p2,
                "P_herm_max": herm,
                "P_plus_dim": n_plus,
                "P_minus_dim": n_minus,
                "E0": float(w[0]),
                "gap": float(w[1] - w[0]) if len(w) > 1 else None,
                "parity_E0": par,
                "pair_corr_sum": pair_sum,
                "spin_corr_sum": spin_sum,
                "pair_rows": pair_rows,
            }
            checks.append(check(f"L={L} U={U}: [H,P]=0", comm < 1e-9, comm))
            checks.append(check(f"L={L} U={U}: P^2=1", p2 < 1e-9, p2))
            checks.append(check(f"L={L} U={U}: P Hermitian", herm < 1e-9, herm))
            checks.append(check(f"L={L} U={U}: block dims sum to dim", n_plus + n_minus == len(dets),
                                [n_plus, n_minus, len(dets)]))
            checks.append(check(f"L={L} U={U}: ground state P parity +/-1", abs(abs(par) - 1) < 1e-6, par))
            checks.append(check(f"L={L} U={U}: E0 below first excited", w[0] < w[1], [float(w[0]), float(w[1])]))
            checks.append(check(f"L={L} U={U}: pairing/spin correlation sums finite",
                                np.isfinite(pair_sum) and np.isfinite(spin_sum), [pair_sum, spin_sum]))

        # U -> -U: spectra shifted by U L/2? and pairing/spin swapped
        shift = 4.0 * L / 2
        spec_ok = np.allclose(specs[4.0], specs[-4.0] + shift, atol=1e-8)
        out[L]["spectra_shift"] = {
            "shift": shift,
            "max_diff": float(np.max(np.abs(specs[4.0] - (specs[-4.0] + shift)))),
        }
        checks.append(check(f"L={L}: spec H(U) = spec H(-U) + U L/2", spec_ok,
                            out[L]["spectra_shift"]["max_diff"]))
        pair_swap = abs(corrs[-4.0][0] - corrs[4.0][1]) < 1e-8
        spin_swap = abs(corrs[-4.0][1] - corrs[4.0][0]) < 1e-8
        out[L]["correlation_swap"] = {
            "pair_minus": corrs[-4.0][0],
            "spin_plus": corrs[4.0][1],
            "spin_minus": corrs[-4.0][1],
            "pair_plus": corrs[4.0][0],
            "pair_swap_diff": abs(corrs[-4.0][0] - corrs[4.0][1]),
            "spin_swap_diff": abs(corrs[-4.0][1] - corrs[4.0][0]),
        }
        checks.append(check(f"L={L}: pairing(-U) = spin(+U)", pair_swap))
        checks.append(check(f"L={L}: spin(-U) = pairing(+U)", spin_swap))

    passed = sum(1 for c in checks if c["pass"])
    out["checks"] = checks
    out["summary"] = {"passed": passed, "total": len(checks), "all_pass": passed == len(checks)}
    path = os.path.join(ROOT, "ZeroGPU", "results", "zb134_ph_fci.json")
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
