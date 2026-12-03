#!/usr/bin/env python3
"""时空塔 · 五步骨架的可算版本.

步骤：
  1. 粗粒化映射：路径图配对 (2i,2i+1)->i，粗导纳由归一化低端谱匹配定出（Zb046 §4）。
  2. 迭代，记录 CV_n；检查平台是否存在、是否依赖初值族。
  3. 质量-空间字典：a_n=2^n a_0，A_n^2 = hbar c * 434.7536 / a_n = A_0^2/2^n，m_n ∝ A_n^2。
  4. 信息损失：粗粒化 Jacobian 的秩与核维数；每个配对格丢 1 bit。
  5. 层间常数比：a_{n+1}/a_n=2，A_{n+1}^2/A_n^2=1/2，m_{n+1}/m_n=1/2（纯数）。

输出：ZeroGPU/results/zb099_mass_spacetime_tower.json
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import least_squares

A2_CONST = 434.7536  # hbar c * 434.7536 = a A^2（Zb039 定理 6.3）


def path_L(c: np.ndarray) -> np.ndarray:
    n = len(c) + 1
    L = np.zeros((n, n))
    for i, ci in enumerate(c):
        L[i, i] += ci
        L[i + 1, i + 1] += ci
        L[i, i + 1] -= ci
        L[i + 1, i] -= ci
    return L


def spec_jac(c: np.ndarray, m: int):
    """归一化低端谱 s（长度 m）及其对 c 的 Jacobian（m × len(c)）。"""
    n = len(c) + 1
    w, V = eigh(path_L(c))
    lam = w[1:1 + m]
    vec = V[:, 1:1 + m]
    S = lam.sum()
    s = lam / S
    A = vec[:-1, :] - vec[1:, :]
    dlam = A ** 2                      # (n-1, m)
    dS = dlam.sum(axis=1)              # (n-1,)
    J = dlam.T / S - (lam[:, None] * dS[None, :]) / S ** 2
    return s, J


def coarse(c: np.ndarray, m: int, reg: float = 1e-9):
    """配对粗粒化：解 c' 使归一化低端谱匹配。返回 (c', 残差)。"""
    target, _ = spec_jac(c, m)
    a = c[0::2][:m]
    b = c[1::2][:m]
    c0 = a * b / (a + b)
    c0 = c0 / c0.mean()

    def fun(x):
        s, _ = spec_jac(x, m)
        return np.concatenate([s - target, reg * (x / c0 - 1.0)])

    def jac(x):
        _, J = spec_jac(x, m)
        return np.vstack([J, reg * np.eye(m) / c0])

    r = least_squares(fun, c0, jac=jac, bounds=(1e-8, np.inf),
                      xtol=1e-14, ftol=1e-14, gtol=1e-14,
                      max_nfev=3000, tr_solver="lsmr")
    return r.x, float(np.max(np.abs(spec_jac(r.x, m)[0] - target)))


def tower(c: np.ndarray, levels: int = 5):
    rows = []
    cur = c.copy()
    for lev in range(levels):
        m = len(cur) // 2
        if m < 2:
            break
        cp, res = coarse(cur, m)
        rows.append({
            "level": lev,
            "N_fine": len(cur) + 1,
            "N_coarse": len(cp) + 1,
            "CV": float(cp.std() / cp.mean()),
            "residual": res,
        })
        cur = cp
    return rows


def mass_tower(levels: int, a0: float = 1.0):
    rows = []
    for n in range(levels):
        a = a0 * 2.0 ** n
        A2 = A2_CONST / a
        rows.append({
            "level": n,
            "a_over_a0": a / a0,
            "A2_over_A20": A2 / (A2_CONST / a0),
            "m_over_m0_same_shape": (A2 / (A2_CONST / a0)),  # m ∝ A²（形状不变）
            "ratio_a": 2.0 if n > 0 else None,
            "ratio_A2": 0.5 if n > 0 else None,
        })
    return rows


def kernel_dim(N: int = 128):
    """细图低端谱映射的秩与核维数：N-1 个细边 -> N/2-1 个粗边。"""
    i = np.arange(N - 1)
    c = 1.0 + 0.3 * np.cos(2 * np.pi * i / (N - 1))
    m = N // 2 - 1
    _, J = spec_jac(c, m)
    sv = np.linalg.svd(J, compute_uv=False)
    tol = 1e-10 * sv[0]
    rank = int(np.sum(sv > tol))
    return {
        "N": N,
        "fine_edges": N - 1,
        "coarse_edges": m,
        "jacobian_shape": list(J.shape),
        "rank": rank,
        "kernel_dim": (N - 1) - rank,
        "N_over_2": N // 2,
        "singular_values": [float(x) for x in sv],
        "singular_values_top3": [float(x) for x in sv[:3]],
        "singular_values_bottom3": [float(x) for x in sv[-3:]],
        "info_loss_bits_per_level": (N // 2) * 1.0,  # 每个配对格 1 bit
        "note": "rank=m-1 由标度不变性（c'→αc' 不改变归一化谱）给出；核 = N/2 个高端模 + 1 个整体标度。",
    }


def main() -> None:
    N = 128
    i = np.arange(N - 1)
    out = {"N": N, "families": {}, "mass_tower": mass_tower(5), "kernel": kernel_dim(N)}

    for amp in (0.4, 1.5):
        c = np.exp(amp * np.cos(2 * np.pi * i / (N - 1)))
        rows = tower(c)
        out["families"][f"exp({amp}*cos)"] = {
            "initial_CV": float(c.std() / c.mean()),
            "rows": rows,
        }
        print(f"族 exp({amp}*cos)：初始 CV={c.std()/c.mean():.4f}")
        for r in rows:
            print(f"  level {r['level']}: N {r['N_fine']}->{r['N_coarse']}  "
                  f"CV {r['CV']:.4f}  residual {r['residual']:.2e}")

    print("\n质量-空间塔（a_n=2^n a_0，A_n^2=A_0^2/2^n）：")
    for r in out["mass_tower"]:
        print(f"  n={r['level']}  a/a0={r['a_over_a0']:.4f}  "
              f"A2/A20={r['A2_over_A20']:.6f}  m/m0={r['m_over_m0_same_shape']:.6f}")

    k = out["kernel"]
    print(f"\n核维数：N={k['N']}，细边 {k['fine_edges']}，粗边 {k['coarse_edges']}，"
          f"rank={k['rank']}，kernel={k['kernel_dim']}（N/2={k['N_over_2']}）")

    root = Path(__file__).resolve().parents[2]
    (root / "ZeroGPU" / "results" / "zb099_mass_spacetime_tower.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
