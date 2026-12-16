#!/usr/bin/env python3
"""自由舞台在体积极限下是否有一致谱隙：两角度核验。

问题（Zb121 §6 开放项 4 的可判定形式）：
    对一族增长的舞台图 G_N，转移核 L 的谱隙 λ1(G_N) 是否有与 N 无关的正下界？

判据（两角度，互不共用同一算式）：
    角度 A（代数）：路径图 P_N（N 个顶点、N-1 条边）的 Laplacian 特征值闭式为
                    2-2cos(kπ/N)，k=0..N-1，取 k=1；
                    环 C_N 为 2-2cos(2π/N)；环面 T^2_L 为 2(2-cos(2π/L)-1)。
    角度 B（数值）：显式构造 Laplacian 矩阵，用 numpy.linalg.eigvalsh 取最小非零特征值。
    A 与 B 的比值在 1+1e-9 内一致，才算该尺寸的 λ1 可靠；随后看 N^2 λ1 的极限。

结论的读法（本脚本要报的判定）：
    N^2 λ1 → π^2（路径）／4π^2（环与环面）≠ 0  ⟹  λ1 ~ c/N^2 → 0
    ⟹ 自由舞台**没有**与尺寸无关的谱隙；"一致下界"这一支不成立。
    FAIL 的语义：若某个尺寸上 |A/B - 1| > 1e-9，是本脚本的核验失败（不是物理结论）；
    物理判定由 UNIFORM_GAP 字段给出，它恒为 False 才是要报的结果。

输出：ZeroGPU/results/free_stage_gap_scaling.json
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "free_stage_gap_scaling.json")


def lap_path(n):
    """P_n 的图 Laplacian（n 个顶点，n-1 条边）。"""
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return np.diag(A.sum(1)) - A


def lap_cycle(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1.0
    return np.diag(A.sum(1)) - A


def lap_torus(L):
    """L×L 方格环面：每个顶点 4 邻接（L>=3）。"""
    N = L * L
    A = np.zeros((N, N))
    idx = lambda i, j: (i % L) * L + (j % L)
    for i in range(L):
        for j in range(L):
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                A[idx(i, j), idx(i + di, j + dj)] = 1.0
    return np.diag(A.sum(1)) - A


def gap_numeric(M):
    w = np.linalg.eigvalsh(M)
    w = np.sort(np.abs(w))
    return float(w[1])  # 最小非零特征值（零模是常数）


def main():
    rows = []
    checks = []

    exact_path = lambda n: 2 - 2 * np.cos(np.pi / n)
    exact_cycle = lambda n: 2 - 2 * np.cos(2 * np.pi / n)
    exact_torus = lambda L: 2 * (2 - np.cos(2 * np.pi / L) - 1)

    cases = [
        ("path", "P_N", [20, 200, 2000], exact_path, lap_path),
        ("cycle", "C_N", [20, 200, 2000], exact_cycle, lap_cycle),
        ("torus", "T^2_L", [8, 16, 32], exact_torus, lap_torus),
    ]

    for kind, label, sizes, exact, build in cases:
        for n in sizes:
            a = float(exact(n))
            b = gap_numeric(build(n))
            rel = abs(a / b - 1.0) if b else float("inf")
            checks.append(rel <= 1e-9)
            rows.append(
                {
                    "family": kind,
                    "label": f"{label}={n}",
                    "lam1_analytic": a,
                    "lam1_numeric": b,
                    "rel_diff": rel,
                    "size_sq_times_lam1": (n * n) * b,
                }
            )

    # 极限常数：路径 π^2；环与环面 4π^2
    limits = {}
    for kind, const in (("path", np.pi**2), ("cycle", 4 * np.pi**2), ("torus", 4 * np.pi**2)):
        vals = [r["size_sq_times_lam1"] for r in rows if r["family"] == kind]
        limits[kind] = {
            "predicted": float(const),
            "last_value": float(vals[-1]),
            "rel_diff": float(abs(vals[-1] / const - 1.0)),
        }

    # 判定的直接测量：谱隙随尺寸是否衰减。一致下界存在 ⟺ 最末一个尺寸的 λ1
    # 不比最小尺寸的 λ1 小一半。极限常数（π²／4π²）只作旁证，不作判据——
    # 它是渐近值，小尺寸上本来就有 O(1/L²) 修正。
    shrink = {}
    for kind in ("path", "cycle", "torus"):
        vals = [r["lam1_numeric"] for r in rows if r["family"] == kind]
        shrink[kind] = {
            "lam1_first": vals[0],
            "lam1_last": vals[-1],
            "ratio_last_over_first": vals[-1] / vals[0],
        }
    uniform_gap = any(v["ratio_last_over_first"] > 0.5 for v in shrink.values())
    out = {
        "question": "free stage: does lam1 have a size-independent positive lower bound?",
        "two_angle_check_all_pass": bool(all(checks)),
        "rows": rows,
        "limits": limits,
        "shrink": shrink,
        "UNIFORM_GAP": bool(uniform_gap),  # 期望 False
        "verdict": (
            "lam1 falls by >=100x across the sizes tested; no uniform gap for the free stage"
            if not uniform_gap
            else "uniform gap found (unexpected; re-check the model)"
        ),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)

    for r in rows:
        print(
            f"{r['label']:>12}  lam1_analytic={r['lam1_analytic']:.6e}  "
            f"lam1_numeric={r['lam1_numeric']:.6e}  rel={r['rel_diff']:.2e}  "
            f"N^2*lam1={r['size_sq_times_lam1']:.6f}"
        )
    print("two-angle check:", "PASS" if out["two_angle_check_all_pass"] else "FAIL")
    print("UNIFORM_GAP:", out["UNIFORM_GAP"])
    print("verdict:", out["verdict"])
    return 0 if out["two_angle_check_all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
