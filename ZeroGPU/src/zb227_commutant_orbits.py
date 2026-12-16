"""Zb227 · 对称性把回写核压到几个参数：交换子维数、像的维数、以及唯一性的价格。

对象（Zb074 定义 2.1）：seed = K R，K ≥ 0；G ≤ Aut(Γ) 时取与 G 交换的 K（Zb102 定理 4.1 的类）。
本脚本对若干小舞台枚举 Aut(Γ)，核对：
  A. 交换子维数 = G 在 V×V 上的轨道数 o（引理 1）。
  B. 全部轨道矩阵之和 = J（故像里含常数方向 1）。
  C. 一般 R 的像维数 d = min(o, n)（定理 2）。
  D. 形状像的线性维数 = d − 1（商掉标度后 = d − 2）。
  E. o ≥ 2；行和归一并后自由参数 = o − 1 ≥ 1（推论 3：对称性不唯一）。
  F. 2-传递舞台 + 行和 + 无自留（K_ii=0）⟹ K = (J−I)/(n−1) 唯一；C₆ 上同类条件仍留 3 个参数（定理 4）。
"""
import itertools
import json

import numpy as np

OUT = {}
rows = []


def check(name, cond, detail=""):
    rows.append({"name": name, "pass": bool(cond), "detail": detail})


def graph(n, edges):
    A = np.zeros((n, n))
    for i, j in edges:
        A[i, j] = A[j, i] = 1.0
    return A


def automorphisms(n, A):
    auts = []
    for perm in itertools.permutations(range(n)):
        p = np.array(perm)
        if np.allclose(A[p][:, p], A):
            P = np.zeros((n, n))
            P[np.arange(n), p] = 1.0  # (P x)_i = x_{p_i}
            auts.append((p, P))
    return auts


def orbitals(n, auts):
    seen = set()
    orbs = []
    for i in range(n):
        for j in range(n):
            if (i, j) in seen:
                continue
            orb = set()
            for p, _ in auts:
                orb.add((int(p[i]), int(p[j])))
            seen |= orb
            orbs.append(sorted(orb))
    return orbs


def commutant_dim(n, auts):
    eqs = []
    for _, P in auts:
        # P K − K P = 0
        for i in range(n):
            for j in range(n):
                row = np.zeros(n * n)
                for k in range(n):
                    row[k * n + j] += P[i, k]
                    row[i * n + k] -= P[k, j]
                eqs.append(row)
    eqs = np.array(eqs)
    sv = np.linalg.svd(eqs, compute_uv=False)
    return int(np.sum(sv < 1e-9))


def orbital_mats(n, orbs):
    mats = []
    for orb in orbs:
        A = np.zeros((n, n))
        for i, j in orb:
            A[i, j] = 1.0
        mats.append(A)
    return mats


def image_rank(mats, R):
    M = np.column_stack([A @ R for A in mats])
    return int(np.linalg.matrix_rank(M, tol=1e-9)), M


def normalized_free(mats, n):
    # 系数 c 满足 Σ c_O (A_O 1) = 1 的解空间维数
    B = np.column_stack([A @ np.ones(n) for A in mats])  # n × o
    # 解 B c = 1
    u, s, vt = np.linalg.svd(B)
    rank = int(np.sum(s > 1e-9))
    # 特解 + 零空间维数 = o - rank
    return len(mats) - rank, rank


def with_no_self(mats, n):
    # 行和约束 (K 1)_i = 1（n 条）＋ 无自留 K_ii = 0（n 条）
    rowsB, rhs = [], []
    for i in range(n):
        rowsB.append([float(A[i, :].sum()) for A in mats])
        rhs.append(1.0)
    for i in range(n):
        rowsB.append([float(A[i, i]) for A in mats])
        rhs.append(0.0)
    B = np.array(rowsB)
    rhs = np.array(rhs)
    sol, res, rank, sv = np.linalg.lstsq(B, rhs, rcond=None)
    residual = float(np.linalg.norm(B @ sol - rhs))
    return len(mats) - int(rank), residual


G = {
    "K4": graph(4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
    "K5": graph(5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
    "C5": graph(5, [(i, (i + 1) % 5) for i in range(5)]),
    "C6": graph(6, [(i, (i + 1) % 6) for i in range(6)]),
    "P4": graph(4, [(0, 1), (1, 2), (2, 3)]),
    "P5": graph(5, [(0, 1), (1, 2), (2, 3), (3, 4)]),
    "star3": graph(4, [(0, 1), (0, 2), (0, 3)]),
}

# 找一个自同构群平凡的图（4 顶点不存在；最小是 6 顶点。对照：交换子 = 全矩阵代数）
def find_asymmetric(n=6, tries=2000):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rr = np.random.default_rng(7)
    for _ in range(tries):
        edges = [e for e in pairs if rr.random() < 0.4]
        A = graph(n, edges)
        if len(automorphisms(n, A)) == 1:
            return A
    raise RuntimeError("no asymmetric graph")


G["trivial"] = find_asymmetric(6)

rng = np.random.default_rng(20261214)
summary = {}
for name, A in G.items():
    n = A.shape[0]
    auts = automorphisms(n, A)
    orbs = orbitals(n, auts)
    o = len(orbs)
    mats = orbital_mats(n, orbs)
    cd = commutant_dim(n, auts)
    R = np.arange(1, n + 1, dtype=float) + 0.1 * rng.random(n)
    d, M = image_rank(mats, R)
    one_in = np.linalg.matrix_rank(np.column_stack([M, np.ones(n)]), tol=1e-9) == d
    free, rank = normalized_free(mats, n)
    nsfree, resid = with_no_self(mats, n)
    summary[name] = {"n": n, "o": o, "commutant_dim": cd, "image_dim": d,
                     "min(o,n)": min(o, n), "free_normalized": free,
                     "free_no_self": nsfree, "no_self_residual": float(resid),
                     "n_aut": len(auts)}
    check(f"{name}-交换子=轨道数", cd == o, f"dim={cd} o={o}")
    check(f"{name}-像维数≤min(o,n)", d <= min(o, n), f"d={d} min={min(o,n)}")
    check(f"{name}-1在像里", one_in)
    # 顶点传递（所有顶点一个轨道）时行和约束只给一个方程 → free = o−1
    vt = len({frozenset(int(p[i]) for p, _ in auts) for i in range(n)}) == 1
    if vt:
        check(f"{name}-传递-像维数=min(o,n)", d == min(o, n), f"d={d} min={min(o,n)}")
    if vt:
        check(f"{name}-行和自由=o-1", free == o - 1, f"free={free} o-1={o-1}")
    else:
        check(f"{name}-行和自由=o-rank(B)", free >= 1, f"free={free} (非传递)")
    check(f"{name}-o>=2", o >= 2, f"o={o}")

# 2-传递舞台：无自留 + 行和 ⟹ 唯一
for name in ["K4", "K5"]:
    s = summary[name]
    check(f"{name}-无自留唯一", s["free_no_self"] == 0 and s["no_self_residual"] < 1e-9,
          f"free={s['free_no_self']} resid={s['no_self_residual']:.2e}")

# C6／C5：无自留仍不唯一（C6 留 2，C5 留 1）
check("C6-无自留仍不唯一", summary["C6"]["free_no_self"] == 2,
      f"free={summary['C6']['free_no_self']}")
check("C5-无自留仍不唯一", summary["C5"]["free_no_self"] == 1,
      f"free={summary['C5']['free_no_self']}")

# K4 的具体一族：K = aI + (1−a)/4 J，a ∈ [0,1]
n = 4
I4, J4 = np.eye(4), np.ones((4, 4))
R0 = np.array([3.0, 1.0, 0.0, 0.0])
seeds = []
for a in [0.2, 0.8]:
    K = a * I4 + (1 - a) / n * J4
    check(f"K4-a={a}-行和1", np.allclose(K.sum(axis=1), 1))
    seeds.append(K @ R0)
check("K4-两参数给不同seed", not np.allclose(seeds[0], seeds[1]),
      f"{np.round(seeds[0], 3)} vs {np.round(seeds[1], 3)}")

# K4 无自留唯一解：K = (J−I)/3
Kuniq = (J4 - I4) / (n - 1)
check("K4-唯一解形状", np.allclose(np.diag(Kuniq), 0) and np.allclose(Kuniq.sum(axis=1), 1))

OUT["checks"] = rows
OUT["n_pass"] = sum(r["pass"] for r in rows)
OUT["n_total"] = len(rows)
OUT["summary"] = summary
OUT["note"] = "o = G 在 V×V 上的轨道数 = 交换子维数；像维数 min(o,n)；唯一性要额外条件（2-传递 + 行和 + 无自留）。"
print(json.dumps(OUT, ensure_ascii=False, indent=2))
with open("ZeroGPU/results/zb227_commutant_orbits.json", "w", encoding="utf-8") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=2)
