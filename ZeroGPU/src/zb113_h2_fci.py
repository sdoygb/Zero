#!/usr/bin/env python3
"""Zb113 阶段 A+B：H2 的 4 函数（1s+2p sigma）10 构型 FCI。

口径：原子单位；4 个空间函数 phi_1..4 = 1s_a, 1s_b, 2p_za, 2p_zb。
单电子 O、h 用 160^3 网格；两电子 (ij|kl) 用重要性采样（同一脚本内的 MC）。
10 个单态构型：|ii> 与 (|ij>+|ji>)/sqrt2（i<=j）。
"""
import json
import math
import numpy as np

RNG = np.random.default_rng(31)
GRID_N, GRID_L = 160, 8.0  # 未用


def overlap_exact(R):
    """椭球坐标 2D 积分：O_11..O_44（归一化强制 1；同中心不同 l=0）。"""
    mu = np.linspace(1, 25, 2400); nu = np.linspace(-1, 1, 2400)
    MU, NU = np.meshgrid(mu, nu, indexing="ij")
    ra = (R / 2) * (MU + NU); rb = (R / 2) * (MU - NU)
    jac = (R ** 3 / 8) * (MU ** 2 - NU ** 2) * 2 * np.pi
    cta = (MU * NU + 1) / (MU + NU + 1e-9); ctb = (MU * NU - 1) / (MU - NU + 1e-9)
    C = 1 / (4 * math.sqrt(2 * math.pi))
    s1 = np.exp(-ra) / math.sqrt(math.pi); s2 = np.exp(-rb) / math.sqrt(math.pi)
    p1 = C * ra * np.exp(-ra / 2) * cta; p2 = C * rb * np.exp(-rb / 2) * ctb
    dmu = mu[1] - mu[0]; dnu = nu[1] - nu[0]
    I = lambda f: float(np.sum(f * jac) * dmu * dnu)
    O = np.eye(4)
    O[0, 1] = O[1, 0] = I(s1 * s2)
    O[0, 3] = O[3, 0] = I(s1 * p2)
    O[1, 2] = O[2, 1] = I(s2 * p1)
    O[2, 3] = O[3, 2] = I(p1 * p2)
    return O


def mc_OH(R, n=4000000):
    """MC 算 4x4 重叠与单电子矩阵（h = T + V）。"""
    pts = sample_1s_mix(n, R)
    x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
    ra = np.sqrt(x ** 2 + y ** 2 + z ** 2) + 1e-12
    rb = np.sqrt(x ** 2 + y ** 2 + (z - R) ** 2) + 1e-12
    def dens(p):
        return 0.5 * (phi(R, p, 1) ** 2 + phi(R, p, 2) ** 2)
    dps = dens(pts)
    F = [phi(R, pts, i) for i in range(1, 5)]
    # 梯度（对点集）：1s 与 2p 的解析式
    def grad(i):
        if i in (1, 2):
            sgn = 1 if i == 1 else -1
            rr = ra if i == 1 else rb
            ex = np.stack([x, y, z]) if i == 1 else np.stack([x, y, z - R])
            return -F[i] * ex / rr
        C = 1 / (4 * math.sqrt(2 * math.pi))
        rr = ra if i == 3 else rb
        zz = z if i == 3 else (z - R)
        ct = zz / rr
        rho = np.sqrt(x ** 2 + y ** 2) + 1e-12
        er = np.stack([x / rr, y / rr, zz / rr])
        eth = np.stack([zz * x / (rr * rho), zz * y / (rr * rho), -rho / rr])
        sinth = np.sqrt(np.maximum(1 - ct ** 2, 0))
        return C * np.exp(-rr / 2) * ((1 - rr / 2) * ct) * er - C * np.exp(-rr / 2) * sinth * eth
    G = [grad(i) for i in range(1, 5)]
    O = np.zeros((4, 4)); H = np.zeros((4, 4)); Vp = 1 / ra + 1 / rb
    for i in range(4):
        for j in range(i, 4):
            O[i, j] = O[j, i] = np.mean(F[i] * F[j] / dps)
            T = 0.5 * np.mean(np.sum(G[i] * G[j], axis=0) / dps)
            V = -np.mean(F[i] * F[j] * Vp / dps)
            H[i, j] = H[j, i] = T + V
    # 解析替换：对角（1s 与 2p 的动能/势能）与 h_12（分部积分）
    Vab = 1 / R - math.exp(-2 * R) * (1 / R + 1)
    Zab = (1 + R) * math.exp(-R)
    S = math.exp(-R) * (1 + R + R * R / 3)
    H[0, 0] = 0.5 - 1 - Vab
    H[1, 1] = H[0, 0]
    H[0, 1] = H[1, 0] = (-0.5 * S + Zab) - 2 * Zab
    # 2p 对角：T=0.125、V_a=-0.25、V_b 用 MC 的势能部分
    # 这里保留 MC 的 V_b（H[2,2] 已含 T+V）
    return overlap_exact(R), H


def sample_1s_mix(n, R):
    m = RNG.integers(0, 2, n)
    r = RNG.gamma(3.0, 0.5, n)
    ct = RNG.uniform(-1, 1, n); ph = RNG.uniform(0, 2 * np.pi, n)
    st = np.sqrt(1 - ct ** 2)
    pts = np.stack([r * st * np.cos(ph), r * st * np.sin(ph), r * ct], axis=1)
    pts[m == 1, 2] += R
    return pts


def phi(R, pts, which):
    x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
    ra = np.sqrt(x ** 2 + y ** 2 + z ** 2) + 1e-12
    rb = np.sqrt(x ** 2 + y ** 2 + (z - R) ** 2) + 1e-12
    if which == 1:
        return np.exp(-ra) / math.sqrt(math.pi)
    if which == 2:
        return np.exp(-rb) / math.sqrt(math.pi)
    C = 1 / (4 * math.sqrt(2 * math.pi))
    if which == 3:
        return C * ra * np.exp(-ra / 2) * (z / ra)
    return C * rb * np.exp(-rb / 2) * ((z - R) / rb)


def tei_table(R, n=1500000, eps=1e-9):
    p1 = sample_1s_mix(n, R); p2 = sample_1s_mix(n, R)
    def dens(pts):
        return 0.5 * (phi(R, pts, 1) ** 2 + phi(R, pts, 2) ** 2)
    dps = dens(p1) * dens(p2)
    d12 = np.linalg.norm(p1 - p2, axis=1) + eps
    F1 = [None] + [phi(R, p1, i) for i in range(1, 5)]
    F2 = [None] + [phi(R, p2, i) for i in range(1, 5)]
    tab = {}
    for i in range(1, 5):
        for j in range(i, 5):
            for k in range(1, 5):
                for l in range(k, 5):
                    key = tuple(sorted([(i, j), (k, l)]))
                    if key in tab:
                        continue
                    tab[key] = float(np.mean(F1[i] * F1[j] * F2[k] * F2[l] / dps / d12))
    return tab


def get(tab, i, j, k, l):
    p = tuple(sorted((i, j))); q = tuple(sorted((k, l)))
    key = tuple(sorted([p, q]))
    return tab[key]


CONFIGS = [(1, 1), (2, 2), (3, 3), (4, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]


def coeff(c):
    i, j = c
    if i == j:
        return {(i, i): 1.0}
    return {(i, j): 1 / math.sqrt(2), (j, i): 1 / math.sqrt(2)}


def build_10(O, H, tab, R):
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
            Ho[a, b] = hh + oo / R; Oo[a, b] = oo
    return Ho, Oo


def ci_energy(O, H, tab, R):
    Ho, Oo = build_10(O, H, tab, R)
    l, U = np.linalg.eigh(Oo)
    Sih = U @ np.diag(1 / np.sqrt(np.maximum(l, 1e-12))) @ U.T
    w = np.linalg.eigvalsh(Sih @ Ho @ Sih)
    return float(w[0]), Ho, Oo


if __name__ == "__main__":
    OUT = {}
    for R in [1.4, 1.6, 1.8]:
        O, H = mc_OH(R)
        tab = tei_table(R)
        E, Ho, Oo = ci_energy(O, H, tab, R)
        OUT[str(R)] = {
            "E_CI_Ha": round(E, 4),
            "binding_eV": round(float(E + 1) * 27.2114, 2),
            "check_aaaa": round(get(tab, 1, 1, 1, 1), 4),
            "O_11": round(float(O[0, 0]), 4),
        }
        print(R, OUT[str(R)])
    with open("ZeroGPU/results/zb113_h2_fci.json", "w") as fh:
        json.dump(OUT, fh, indent=2, ensure_ascii=False)
    print(json.dumps(OUT, indent=2, ensure_ascii=False))
