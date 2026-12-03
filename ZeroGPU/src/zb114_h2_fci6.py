#!/usr/bin/env python3
"""Zb114：H2 的 6 函数（1s+2p+3d sigma）21 构型 FCI。

口径：原子单位。phi_1..6 = 1s_a,1s_b,2p_za,2p_zb,3d_a,3d_b。
3d 取 m=0（3z^2-r^2 的角向）：Y_20 = sqrt(5/16pi)(3cos^2-1)，R_32 = 4/(81 sqrt30) r^2 e^{-r/3}。
"""
import json
import math
import numpy as np

RNG = np.random.default_rng(41)


def sample_1s_mix(n, R):
    """三分量混合：1s_a、1s_b、3d（覆盖 3d 的宽径向）。"""
    m = RNG.integers(0, 4, n)
    r = RNG.gamma(3.0, 0.5, n)
    ct = RNG.uniform(-1, 1, n); ph = RNG.uniform(0, 2 * np.pi, n)
    st = np.sqrt(1 - ct ** 2)
    pts = np.stack([r * st * np.cos(ph), r * st * np.sin(ph), r * ct], axis=1)
    pts[(m == 1) | (m == 3), 2] += R
    return pts


C2P = 1 / (4 * math.sqrt(2 * math.pi))
C2S = 1 / (4 * math.sqrt(2 * math.pi))


def phi(R, pts, which):
    x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
    ra = np.sqrt(x ** 2 + y ** 2 + z ** 2) + 1e-12
    rb = np.sqrt(x ** 2 + y ** 2 + (z - R) ** 2) + 1e-12
    if which == 1:
        return np.exp(-ra) / math.sqrt(math.pi)
    if which == 2:
        return np.exp(-rb) / math.sqrt(math.pi)
    if which == 3:
        return C2P * ra * np.exp(-ra / 2) * (z / ra)
    if which == 4:
        return C2P * rb * np.exp(-rb / 2) * ((z - R) / rb)
    if which == 5:
        return C2S * (1 - ra / 2) * np.exp(-ra / 2)
    return C2S * (1 - rb / 2) * np.exp(-rb / 2)


def overlap6(R):
    """椭球坐标 6x6 重叠（含 3d）。"""
    mu = np.linspace(1, 30, 3000); nu = np.linspace(-1, 1, 3000)
    MU, NU = np.meshgrid(mu, nu, indexing="ij")
    ra = (R / 2) * (MU + NU); rb = (R / 2) * (MU - NU)
    jac = (R ** 3 / 8) * (MU ** 2 - NU ** 2) * 2 * np.pi
    cta = (MU * NU + 1) / (MU + NU + 1e-9); ctb = (MU * NU - 1) / (MU - NU + 1e-9)
    s1 = np.exp(-ra) / math.sqrt(math.pi); s2 = np.exp(-rb) / math.sqrt(math.pi)
    p1 = C2P * ra * np.exp(-ra / 2) * cta; p2 = C2P * rb * np.exp(-rb / 2) * ctb
    d1 = C2S * (1 - ra / 2) * np.exp(-ra / 2)
    d2 = C2S * (1 - rb / 2) * np.exp(-rb / 2)
    f = [s1, s2, p1, p2, d1, d2]
    dmu = mu[1] - mu[0]; dnu = nu[1] - nu[0]
    O = np.zeros((6, 6))
    for i in range(6):
        for j in range(i, 6):
            O[i, j] = O[j, i] = float(np.sum(f[i] * f[j] * jac) * dmu * dnu)
    return O


def OH(R, n=4000000):
    pts = sample_1s_mix(n, R)
    x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
    ra = np.sqrt(x ** 2 + y ** 2 + z ** 2) + 1e-12
    rb = np.sqrt(x ** 2 + y ** 2 + (z - R) ** 2) + 1e-12
    def dens(p):
        return (phi(R, p, 1) ** 2 + phi(R, p, 2) ** 2 + phi(R, p, 5) ** 2 + phi(R, p, 6) ** 2) / 4
    dps = dens(pts)
    F = [phi(R, pts, i) for i in range(1, 7)]
    def grad(i):
        if i in (1, 2):
            rr = ra if i == 1 else rb
            ex = np.stack([x, y, z]) if i == 1 else np.stack([x, y, z - R])
            return -F[i - 1] * ex / rr
        C = C2P if i in (3, 4) else C2S
        rr = ra if i in (3, 5) else rb
        zz = z if i in (3, 5) else (z - R)
        ct = zz / rr
        rho = np.sqrt(x ** 2 + y ** 2) + 1e-12
        er = np.stack([x / rr, y / rr, zz / rr])
        eth = np.stack([zz * x / (rr * rho), zz * y / (rr * rho), -rho / rr])
        if i in (3, 4):
            sinth = np.sqrt(np.maximum(1 - ct ** 2, 0))
            return C * np.exp(-rr / 2) * ((1 - rr / 2) * ct) * er - C * np.exp(-rr / 2) * sinth * eth
        # 2s: f = C (1-r/2) e^{-r/2}
        dr = C * np.exp(-rr / 2) * (-0.5 - 0.5 * (1 - rr / 2))
        return dr * er
    G = [grad(i) for i in range(1, 7)]
    O = np.zeros((6, 6)); H = np.zeros((6, 6)); Vp = 1 / ra + 1 / rb
    for i in range(6):
        for j in range(i, 6):
            O[i, j] = O[j, i] = np.mean(F[i] * F[j] / dps)
            T = 0.5 * np.mean(np.sum(G[i] * G[j], axis=0) / dps)
            V = -np.mean(F[i] * F[j] * Vp / dps)
            H[i, j] = H[j, i] = T + V
    return overlap6(R), H


def tei(R, n=1200000, eps=1e-9):
    p1 = sample_1s_mix(n, R); p2 = sample_1s_mix(n, R)
    def dens(p):
        return (phi(R, p, 1) ** 2 + phi(R, p, 2) ** 2 + phi(R, p, 5) ** 2 + phi(R, p, 6) ** 2) / 4
    dps = dens(p1) * dens(p2)
    d12 = np.linalg.norm(p1 - p2, axis=1) + eps
    F1 = [phi(R, p1, i) for i in range(1, 7)]
    F2 = [phi(R, p2, i) for i in range(1, 7)]
    tab = {}
    for i in range(6):
        for j in range(i, 6):
            for k in range(6):
                for l in range(k, 6):
                    key = tuple(sorted([(i + 1, j + 1), (k + 1, l + 1)]))
                    if key in tab:
                        continue
                    tab[key] = float(np.mean(F1[i] * F1[j] * F2[k] * F2[l] / dps / d12))
    return tab


CONFIGS = [(i, j) for i in range(1, 7) for j in range(i, 7)]


def coeff(c):
    i, j = c
    if i == j:
        return {(i, i): 1.0}
    return {(i, j): 1 / math.sqrt(2), (j, i): 1 / math.sqrt(2)}


def get(tab, i, j, k, l):
    p = tuple(sorted((i, j))); q = tuple(sorted((k, l)))
    return tab[tuple(sorted([p, q]))]


def build(O, H, tab):
    n = len(CONFIGS)
    Ho = np.zeros((n, n)); Oo = np.zeros((n, n))
    for a, ca in enumerate(CONFIGS):
        cA = coeff(ca)
        for b, cb in enumerate(CONFIGS):
            cB = coeff(cb)
            hh = 0.0; oo = 0.0
            for (i, j), va in cA.items():
                for (k, l), vb in cB.items():
                    hh += va * vb * (H[i - 1, k - 1] * O[j - 1, l - 1]
                                     + H[j - 1, l - 1] * O[i - 1, k - 1]
                                     + get(tab, i, k, j, l))
                    oo += va * vb * O[i - 1, k - 1] * O[j - 1, l - 1]
            Ho[a, b] = hh + oo / R
            Oo[a, b] = oo
    return Ho, Oo


def ci(O, H, tab, R):
    Ho, Oo = build(O, H, tab)
    l, U = np.linalg.eigh(Oo)
    Sih = U @ np.diag(1 / np.sqrt(np.maximum(l, 1e-12))) @ U.T
    w = np.linalg.eigvalsh(Sih @ Ho @ Sih)
    return float(w[0])


if __name__ == "__main__":
    OUT = {}
    for R in [1.4, 1.6, 1.8]:
        O, H = OH(R)
        tab = tei(R)
        E = ci(O, H, tab, R)
        OUT[str(R)] = {"E_CI_Ha": round(E, 4), "binding_eV": round(float(E + 1) * 27.2114, 2)}
        print(R, OUT[str(R)])
    with open("ZeroGPU/results/zb114_h2_fci6.json", "w") as fh:
        json.dump(OUT, fh, indent=2, ensure_ascii=False)
    print(json.dumps(OUT, indent=2, ensure_ascii=False))
