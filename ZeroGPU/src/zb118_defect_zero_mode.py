#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
zb118_defect_zero_mode.py
Zb118 的机器核验：舞台上的两带引擎在质量变号缺陷下的谱。

口径（写死，避免判据方向搞反）：
  PASS = 零模能量被指标钉在 0（与缺陷深度 m0、速度 v 无关），且谱尺度由 m0 定
  FAIL = 零模能量随 m0 漂移（那才是"缺陷给出质量"）

模型：H = -i v tau_z d_x + m(x) tau_x（Zb024 的 Clifford 表示、Zb005 的锚 v）。
格点：a=1，周期链（另设开链做第二边界条件）；naive 中心差分。

判据组：
  G1 均匀谱闭式 ±sqrt(v^2 sin^2(aq) + m0^2)：最低正能级 = m0、跨零间隙 = 2 m0
  G2 缺陷零模：12 组 (m0, v) 的 min|E| 全在机器精度；峰位落在壁处
  G3 谱尺度：首个体态随 m0 走（m0 a / v <= 0.5 范围内与 m0 相符）
  G4 通量型扭结：单键 pi 相位 = 环通量 pi，min|E| = sqrt(m0^2 + v^2 sin^2(pi/N))，无零模
  G5 负对照与共格性：无缺陷 0 零模；N mod 4 != 0 时零模被推离 0（离散化，判据不用）
  G6 连续闭式：psi0 = sqrt(m0/2v)(1,-i) e^{-m0|x|/v}，H psi0 = 0 的残差按 dx^2 收敛

用法：python3 ZeroGPU/src/zb118_defect_zero_mode.py
输出：ZeroGPU/results/zb118_defect_zero_mode.json
"""
import json
import os

import numpy as np

TAU_X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
TAU_Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)


def build(N, a, v, mass, phase=None, periodic=True):
    """H = sum_i m_i tau_x + sum_i (-i v / 2a) tau_z (|i+1><i| - |i-1><i|)。"""
    H = np.zeros((2 * N, 2 * N), dtype=complex)
    for i in range(N):
        H[2 * i:2 * i + 2, 2 * i:2 * i + 2] += mass[i] * TAU_X
    rng = range(N) if periodic else range(N - 1)
    for i in rng:
        j = (i + 1) % N
        s = 1.0 if phase is None else phase[i]
        amp = -1j * v / (2.0 * a) * s
        H[2 * j:2 * j + 2, 2 * i:2 * i + 2] += amp * TAU_Z
        H[2 * i:2 * i + 2, 2 * j:2 * j + 2] += np.conj(amp) * TAU_Z
    assert np.max(np.abs(H - H.conj().T)) < 1e-12, "H 非厄米"
    return H


def two_wall(N, a, m0, xi):
    x = np.arange(N) * a - (N * a) / 2.0
    L4 = (N * a) / 4.0
    return m0 * np.tanh((x - L4) / xi) * np.tanh((x + L4) / xi), x


def main():
    a, N, xi = 1.0, 800, 1.5     # N 必须是 4 的倍数：变号点与格点共格
    out = {
        "model": "H = -i v tau_z d_x + m(x) tau_x；格点 a=1",
        "criteria": "G1..G6；判据只用零模的存在性与能量，不用格点上的计数（计数含离散化简并）",
        "cases": {},
    }

    # G1 均匀谱
    g1 = []
    for m0 in (0.25, 0.5, 1.0):
        v = 1.0
        w = np.linalg.eigvalsh(build(N, a, v, m0 * np.ones(N)))
        q = 2 * np.pi * np.arange(N) / (N * a)
        closed = np.sort(np.concatenate([np.sqrt(v**2 * np.sin(q * a)**2 + m0**2),
                                        -np.sqrt(v**2 * np.sin(q * a)**2 + m0**2)]))
        g1.append({
            "m0": m0, "v": v,
            "min_abs_E": float(np.min(np.abs(w))),
            "n_zero(1e-8)": int(np.sum(np.abs(w) < 1e-8)),
            "gap_across_zero": float(2 * np.min(np.abs(w))),
            "closed_form_max_error": float(np.max(np.abs(np.sort(w) - closed))),
        })
    out["cases"]["G1_uniform"] = g1

    # G2 缺陷零模 + G3 谱尺度
    g2, g3 = [], []
    for m0 in (0.1, 0.25, 0.5, 1.0):
        for v in (0.5, 1.0, 2.0):
            mass, x = two_wall(N, a, m0, xi)
            w, V = np.linalg.eigh(build(N, a, v, mass))
            iz = int(np.argmin(np.abs(w)))
            dens = np.abs(V[0::2, iz]) ** 2 + np.abs(V[1::2, iz]) ** 2
            g2.append({"m0": m0, "v": v,
                       "min_abs_E": float(np.abs(w[iz])),
                       "n_zero(1e-8)": int(np.sum(np.abs(w) < 1e-8)),
                       "peak_abs_x": float(abs(x[int(np.argmax(dens))])),
                       "wall_abs_x": float(N * a / 4)})
            pos = w[w > 1e-8]
            g3.append({"m0": m0, "v": v, "m0a_over_v": m0 * a / v,
                       "first_bulk_level": float(pos[0])})
    e = np.array([abs(r["min_abs_E"]) for r in g2])
    out["cases"]["G2_wall_zero_mode"] = g2
    out["cases"]["G2_summary"] = {
        "n_runs": int(e.size),
        "max_abs_Emin": float(e.max()),
        "all_below_1e-13": bool(np.all(e < 1e-13)),
        "all_peaks_at_wall": all(abs(r["peak_abs_x"] - r["wall_abs_x"]) <= 1.5 for r in g2),
    }
    out["cases"]["G3_spectrum_scale"] = g3

    # 第二边界条件：开链单壁
    g2b = []
    for m0 in (0.1, 0.5, 1.0):
        x = np.arange(N) * a - (N * a) / 2.0
        w = np.linalg.eigvalsh(build(N, a, 1.0, m0 * np.tanh(x / xi), periodic=False))
        g2b.append({"m0": m0, "min_abs_E": float(np.min(np.abs(w))),
                    "n_zero(1e-8)": int(np.sum(np.abs(w) < 1e-8))})
    out["cases"]["G2b_open_boundary"] = g2b

    # G4 通量型扭结：单键 pi 相位
    m0, v = 0.5, 1.0
    ph = np.ones(N)
    ph[N // 4] = -1.0
    wf = np.linalg.eigvalsh(build(N, a, v, m0 * np.ones(N), phase=ph))
    pred = float(np.sqrt(m0**2 + v**2 * np.sin(np.pi / N) ** 2))
    out["cases"]["G4_flux"] = {
        "min_abs_E": float(np.min(np.abs(wf))),
        "n_zero(1e-8)": int(np.sum(np.abs(wf) < 1e-8)),
        "predicted_sqrt_m0sq_plus_v2sin2_piN": pred,
        "abs_diff": float(abs(np.min(np.abs(wf)) - pred)),
    }

    # G5 负对照与共格性
    g5 = []
    for Nn in (799, 800, 801, 802):
        x = np.arange(Nn) * a - (Nn * a) / 2.0
        L4 = (Nn * a) / 4.0
        mass = 0.5 * np.tanh((x - L4) / xi) * np.tanh((x + L4) / xi)
        w = np.linalg.eigvalsh(build(Nn, a, 1.0, mass))
        g5.append({"N": Nn, "N_mod_4": Nn % 4,
                   "min_abs_E": float(np.min(np.abs(w))),
                   "n_zero(1e-8)": int(np.sum(np.abs(w) < 1e-8))})
    out["cases"]["G5_commensuration"] = g5

    # G6 连续闭式残差
    g6 = []
    prev = None
    for dx in (0.02, 0.01, 0.005):
        L = 4.0
        xs = np.arange(-L, L + dx / 2, dx)
        m0, v = 0.5, 1.0
        f = np.exp(-m0 * np.abs(xs) / v)
        psi = np.stack([f, -1j * f], axis=0)
        df = np.zeros_like(f)
        df[1:-1] = (f[2:] - f[:-2]) / (2 * dx)
        dpsi = np.stack([df, -1j * df], axis=0)
        t1 = -1j * v * np.einsum("ab,bn->an", TAU_Z, dpsi)
        t2 = m0 * np.sign(xs)[None, :] * np.einsum("ab,bn->an", TAU_X, psi)
        res = np.max(np.abs(t1 + t2), axis=0)
        mask = np.abs(xs) > 3 * dx
        mask[:3] = False
        mask[-3:] = False
        r = float(np.max(res[mask]))
        order = None if prev is None else float(np.log2(prev / r))
        prev = r
        g6.append({"dx": dx, "max_residual": r, "convergence_order": order})
    out["cases"]["G6_continuum_residual"] = g6

    # G7 次隙束缚态：tanh 扭结的闭式与格点收敛
    def subgap(a2, N2, v2, m0, xi_phys):
        x2 = np.arange(N2) * a2 - (N2 * a2) / 2.0
        mass2 = m0 * np.tanh(x2 / xi_phys)
        w2 = np.linalg.eigvalsh(build(N2, a2, v2, mass2, periodic=False))
        sub = w2[(w2 > 1e-7) & (w2 < m0 - 1e-9)]
        return sub, m0 * xi_phys / v2

    def closed(lam):
        out = []
        n = 1
        while n < lam - 1e-12:
            out.append(float(np.sqrt(max(0.0, 1.0 - (1.0 - n / lam) ** 2))))
            n += 1
        n = 0
        while n + 1 < lam - 1e-12:
            out.append(float(np.sqrt(max(0.0, 1.0 - (1.0 - (n + 1) / lam) ** 2))))
            n += 1
        return sorted(set(round(o, 6) for o in out))

    g7 = []
    for lam_target, cases in (
        (1.5, [(1.0, 800, 1.5), (0.5, 1200, 1.5), (0.25, 1200, 1.5)]),
        (3.0, [(1.0, 800, 3.0), (0.5, 1200, 3.0)]),
        (0.75, [(1.0, 800, 0.75)]),
    ):
        for a2, N2, xi_phys in cases:
            sub, lam = subgap(a2, N2, 1.0, 1.0, xi_phys)
            g7.append({
                "lambda": lam, "a": a2, "N": N2, "xi_phys": xi_phys,
                "n_subgap": int(sub.size),
                "levels_over_m0": [float(t) for t in np.round(sub / 1.0, 6)],
                "closed_form": closed(lam),
            })
    out["cases"]["G7_subgap"] = g7

    # G7c 最低两个非零层的比值上界（纯代数，核对）
    lam_grid = np.concatenate([np.linspace(2.0 + 1e-6, 10.0, 4000), np.logspace(1, 7, 4000)])
    ratio12 = np.sqrt((4 * lam_grid - 4) / (2 * lam_grid - 1))   # E_2 / E_1
    out["cases"]["G7c_first_gap"] = {
        "E2_over_E1_min": float(ratio12.min()),
        "E2_over_E1_max": float(ratio12.max()),
        "limit_lambda_to_2": float(np.sqrt(4.0 / 3.0)),
        "limit_lambda_inf": float(np.sqrt(2.0)),
    }

    # 密度判据：把轻子二层比当塔内的 n 之比（低 n 区 E~sqrt(2n/lambda)）
    ratio_mu = 206.7683
    n_needed = ratio_mu ** 2
    out["cases"]["G7b_density"] = {
        "target_ratio": ratio_mu,
        "n_needed": n_needed,
        "nearest_integer": int(round(n_needed)),
        "sqrt_of_nearest": float(np.sqrt(round(n_needed))),
        "relative_gap": float(abs(np.sqrt(round(n_needed)) - ratio_mu) / ratio_mu),
        "lambda_must_exceed": float(round(n_needed)),
    }

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "..", "results", "zb118_defect_zero_mode.json")
    path = os.path.abspath(path)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)

    print("G1 均匀谱:")
    for r in g1:
        print(f"  m0={r['m0']}: min|E|={r['min_abs_E']:.4f} 零模={r['n_zero(1e-8)']} "
              f"跨零间隙={r['gap_across_zero']:.4f} 闭式误差={r['closed_form_max_error']:.2e}")
    print("G2/G3 缺陷零模与谱尺度:")
    for r, s in zip(g2, g3):
        print(f"  m0={r['m0']:.2f} v={r['v']:.1f}: |E|min={r['min_abs_E']:.2e} "
              f"零模={r['n_zero(1e-8)']} 峰位={r['peak_abs_x']:.0f}/{r['wall_abs_x']:.0f} "
              f"首个体态={s['first_bulk_level']:.4f} (m0a/v={s['m0a_over_v']:.2f})")
    print("  汇总:", out["cases"]["G2_summary"])
    print("G2b 开链:", out["cases"]["G2b_open_boundary"])
    print("G4 通量:", out["cases"]["G4_flux"])
    print("G5 共格性:")
    for r in g5:
        print(f"  N={r['N']} mod4={r['N_mod_4']}: |E|min={r['min_abs_E']:.2e} 零模={r['n_zero(1e-8)']}")
    print("G6 连续残差:")
    for r in g6:
        print(f"  dx={r['dx']}: {r['max_residual']:.2e} 阶={r['convergence_order']}")
    print("G7 次隙谱（闭式 vs 格点）:")
    for r in g7:
        print(f"  lambda={r['lambda']:.2f} a={r['a']} N={r['N']}: n={r['n_subgap']} "
              f"读数={r['levels_over_m0'][:4]} 闭式={r['closed_form']}")
    print("G7b 密度:", out["cases"]["G7b_density"])
    print("written:", path)


if __name__ == "__main__":
    main()
