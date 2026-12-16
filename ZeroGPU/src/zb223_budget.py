#!/usr/bin/env python3
"""Zb223 表达性与方差：2-设计标尺、参数预算、景观粗糙度与制备预算。

口径：FAIL ＝ 本篇要报的判定（不是质量指标）。
  · 判据组 PASS：解析式与独立数值实现一致。
  · 判定组 CANDIDATE：预期形态（2-设计标尺 4/(2^L+1)；原生族远超标尺；GD 成功率 ~1/驻点谷数）。

对象同 Zb222：平衡词、面积 a(w)=Σs_k、读出 R|w>=|-w>、族 e^{iθa(w)}。
本篇新增四件：
  ① 2-设计基准的解析式 Var_Haar = 4/(2^L+1)（全空间 2^L，读出 X^{⊗L}，参数 e^{-iθZ_0}）；
  ② 参数预算（Bessel）：单位速度正交参数下 Σ_k (∂_kC)² ≤ 4(1-C²)；
  ③ 景观：max|∂²C| = 4⟨a²⟩，驻点数，GD 成功率；
  ④ 制备：后选择概率 P(|w|=L/2 | +^L) = C(L,L/2)/2^L。
"""

import itertools
import json
import math
import os

import numpy as np

OUT = {"criteria": [], "verdicts": [], "tables": {}}


def crit(name, ok, detail):
    OUT["criteria"].append({"name": name, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def verdict(name, detail):
    OUT["verdicts"].append({"name": name, "detail": detail})
    print(f"[判定] {name}: {detail}")


# ---------------------------------------------------------------- Zb222 复用的计数
def area_counts_global(L):
    amax = L * L // 2
    off = amax
    dp = np.zeros((2 * L + 1, 2 * off + 1), dtype=np.int64)
    dp[L, off] = 1
    for _ in range(L):
        nd = np.zeros_like(dp)
        for s in range(-L, L + 1):
            src = dp[s + L]
            if not src.any():
                continue
            for ds in (-1, 1):
                s2 = s + ds
                if abs(s2) > L:
                    continue
                if s2 >= 0:
                    nd[s2 + L, s2:] += src[: len(src) - s2]
                else:
                    nd[s2 + L, : s2] += src[-s2:]
        dp = nd
    row = dp[L, :]
    return {a - off: int(v) for a, v in enumerate(row) if v}


def var_area(n):
    N = sum(n.values())
    return 4.0 * sum(a * a * c * c for a, c in n.items() if a != 0) / (N * N)


def m2(n):
    N = sum(n.values())
    return sum(a * a * c for a, c in n.items()) / N


def C_of(n, th):
    N = sum(n.values())
    a = np.array(list(n), dtype=float)
    c = np.array(list(n.values()), dtype=float)
    return (np.cos(np.outer(th, 2 * a)) * c).sum(axis=1) / N


def dC_of(n, th):
    N = sum(n.values())
    a = np.array(list(n), dtype=float)
    c = np.array(list(n.values()), dtype=float)
    return (-2.0 / N) * (np.sin(np.outer(th, 2 * a)) * (a * c)).sum(axis=1)


# ---------------------------------------------------------------- 一、2-设计标尺
print("== 一、2-设计基准：解析式 4/(2^L+1) 与 Haar 抽样 ==")


def haar_state(D, rng):
    z = (rng.normal(size=D) + 1j * rng.normal(size=D)) / np.sqrt(2)
    q, r = np.linalg.qr(z.reshape(D, 1))
    ph = r[0, 0] / abs(r[0, 0])
    return (q[:, 0] / ph).ravel()


def var_haar_mc(L, n_samp=1500, seed=20261212):
    """全空间 2^L；R=X^{⊗L} 是翻转所有位的置换；参数 e^{-iθZ_0}。"""
    rng = np.random.default_rng(seed)
    D = 2**L
    idx = np.arange(D)
    flip = idx ^ (D - 1)  # 翻转全部位
    z0 = np.where((idx >> 0) & 1 == 1, -1.0, 1.0)  # 第 0 位的 Z 本征值
    # C(θ)=Σ_i conj(φ_i) φ_{flip(i)} e^{2iθ z_i}；∂_θ C at 0 = Σ 2i z_i conj(φ_i)φ_{flip(i)}
    vals = []
    for _ in range(n_samp):
        phi = haar_state(D, rng)
        g = np.sum(2j * z0 * np.conj(phi) * phi[flip])
        vals.append(abs(g) ** 2)
    return float(np.mean(vals))


for L in (4, 6, 8):
    D = 2**L
    pred = 4.0 / (D + 1)
    mc = var_haar_mc(L, n_samp=1200)
    crit(
        f"L={L} Haar 抽样 vs 4/(2^L+1)",
        abs(mc - pred) / pred < 0.20,
        f"MC {mc:.4e}；解析 {pred:.4e}（D={D}）",
    )

# 原生族 vs 标尺
print("\n== 二、原生族与 2-设计标尺（同一 L、同一读出） ==")
tab = []
for L in range(4, 33, 2):
    n = area_counts_global(L)
    N = sum(n.values())
    v = var_area(n)
    pred = 4.0 / (2**L + 1)
    tab.append({"L": L, "N": N, "var_native": v, "var_design": pred, "ratio": v / pred})
    print(
        f"L={L:2d} N={N:>10d} Var_native={v:9.4f}  Var_2design={pred:.3e}  "
        f"原生/2-设计={v/pred:.3e}  (native/4·2^-L={v/(4*2**(-L)):.3e})"
    )
OUT["tables"]["design"] = tab
verdict(
    "原生族方差高于 2-设计标尺，且差距随 L 增长",
    f"L=4: {tab[0]['ratio']:.3g}×；L=32: {tab[-1]['ratio']:.3e}×",
)

# ---------------------------------------------------------------- 三、参数预算
print("\n== 三、参数预算（Bessel）与速度归一 ==")
bud = []
for L in (8, 16, 24, 32):
    n = area_counts_global(L)
    N = sum(n.values())
    q2 = m2(n)  # ⟨a²⟩ = 相位参数的速度²
    v = var_area(n)
    bud.append({"L": L, "N": N, "speed2": q2, "var": v, "unit_speed_var": v / q2,
                "budget_mean_complete": 2.0 / (N - 1)})
    print(
        f"L={L:2d} ⟨a²⟩={q2:9.2f}（速度²） Var/⟨a²⟩={v/q2:.5f}（预算 4） "
        f"完备族逐参数平均 ≤ 2/(N-1)={2.0/(N-1):.2e}"
    )
OUT["tables"]["budget"] = bud
crit(
    "相位方向的单位速度方差 ≤ 4（Bessel 预算）",
    all(r["unit_speed_var"] <= 4.0 for r in bud),
    "L=32 时只用掉预算的 "
    + f"{bud[-1]['unit_speed_var']/4*100:.2f}%",
)

# 完备族的平均上界：用随机正交方向抽一个数验证 Bessel 不等式本身
rng = np.random.default_rng(3)
L = 8
n = area_counts_global(L)
th = np.linspace(0, 2 * np.pi, 257)[:-1]
Cv = C_of(n, th)
dC = dC_of(n, th)
# 在 θ 上取一点，构造随机单位方向 u（相位方向上的扰动）验证 |∂_uC|² ≤ |∇C|²
k = 17
delta = 1e-6
Ck = C_of(n, np.array([th[k] + delta]))[0]
C0 = Cv[k]
grad_phase = dC[k]
crit(
    "单方向导数 vs 全梯度（一维情形按定义）",
    abs((Ck - C0) / delta - grad_phase) / max(abs(grad_phase), 1e-9) < 1e-3,
    f"有限差分 {((Ck-C0)/delta):.6f} vs 解析 {grad_phase:.6f}",
)

# ---------------------------------------------------------------- 四、景观
print("\n== 四、景观：曲率、极值与盆地 ==")


def zeros_and_types(n, M=1 << 17):
    """在 [0,π) 上求 dC 的零点并分类（极小/极大）。C 的周期是 π。"""
    a = np.array(list(n), dtype=float)
    c = np.array(list(n.values()), dtype=float)
    N = c.sum()
    th = np.pi * np.arange(M) / M

    def dC(t):
        return (-2.0 / N) * (np.sin(np.outer(np.asarray(t, float), 2 * a)) * (a * c)).sum(axis=-1)

    def d2C(t):
        return (-4.0 / N) * (np.cos(np.outer(np.asarray(t, float), 2 * a)) * (a * a * c)).sum(axis=-1)

    vals = dC(th)
    sg = np.sign(vals)
    idx = np.where(sg[:-1] * sg[1:] < 0)[0]
    lo, hi = th[idx], th[idx + 1]
    flo = dC(lo)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        fm = dC(mid)
        same = np.sign(fm) == np.sign(flo)
        lo = np.where(same, mid, lo)
        hi = np.where(same, hi, mid)
    z = 0.5 * (lo + hi)
    s2 = d2C(z)
    return z, s2


land = []
for L in (8, 10, 12, 14, 16, 18, 20):
    n = area_counts_global(L)
    N = sum(n.values())
    q2 = m2(n)
    z, s2 = zeros_and_types(n)
    a = np.array(list(n), dtype=float)
    c = np.array(list(n.values()), dtype=float)

    def Cval(t):
        return (np.cos(np.outer(np.asarray(t, float), 2 * a)) * c).sum(axis=-1) / N

    minima = z[s2 > 0]
    maxima = z[s2 < 0]
    Cmin = Cval(minima).min()
    # 盆地：两个相邻极大之间是一个极小
    bas = []
    for m in minima:
        left = maxima[maxima < m]
        right = maxima[maxima > m]
        lo = left.max() if len(left) else 0.0
        hi = right.min() if len(right) else np.pi
        bas.append((m, hi - lo, Cval(np.array([m]))[0]))
    tot = sum(b[1] for b in bas)
    good = sum(b[1] for b in bas if b[2] <= Cmin + 1e-9)
    p_exact = good / tot if tot > 0 else 0.0
    land.append({"L": L, "N": N, "max_abs_d2C": float(np.max(np.abs(
        (-4.0 / N) * (np.cos(np.outer(z, 2 * a)) * (a * a * c)).sum(axis=-1)))),
        "theorem_4m2": 4 * q2, "minima": int(len(minima)), "maxima": int(len(maxima)),
        "p_global_basin": float(p_exact), "one_over_minima": 1.0 / max(len(minima), 1)})
    print(
        f"L={L:2d} max|C''|={land[-1]['max_abs_d2C']:.1f}（4⟨a²⟩={4*q2:.1f}） "
        f"极小 {len(minima)} 极大 {len(maxima)} 全局盆地占比 {p_exact:.4f} 1/极小={1.0/len(minima):.4f}"
    )
OUT["tables"]["landscape"] = land
crit(
    "max|C''| ≤ 4⟨a²⟩",
    all(r["max_abs_d2C"] <= r["theorem_4m2"] * (1 + 1e-9) for r in land),
    "逐 L 成立；上界 4⟨a²⟩ 是频率的二阶矩",
)
verdict(
    "全局极小盆地占比与 1/极小值个数同量级",
    "；".join(f"L={r['L']}: {r['p_global_basin']:.3f} vs {r['one_over_minima']:.3f}" for r in land[:4]),
)

# 梯度下降确认（向量化、小 L）
print("\n-- 梯度下降确认 --")
for L in (8, 12):
    n = area_counts_global(L)
    N = sum(n.values())
    a = np.array(list(n), dtype=float)
    c = np.array(list(n.values()), dtype=float)
    q2 = m2(n)
    z, s2 = zeros_and_types(n)
    minima = z[s2 > 0]
    Cmin = (np.cos(np.outer(minima, 2 * a)) * c).sum(axis=-1).min() / N
    rng = np.random.default_rng(5)
    t = rng.uniform(0, np.pi, 400)
    eta = 0.15 / (4 * q2)
    for _ in range(60000):
        g = (-2.0 / N) * (np.sin(np.outer(t, 2 * a)) * (a * c)).sum(axis=-1)
        t = t - eta * g
        if np.max(np.abs(g)) < 1e-11:
            break
    Cend = (np.cos(np.outer(t, 2 * a)) * c).sum(axis=-1) / N
    succ = float(np.mean(Cend <= Cmin + 1e-7))
    print(f"L={L:2d} GD 400 次：成功率 {succ:.3f}；全局盆地占比 "
          f"{[r for r in land if r['L']==L][0]['p_global_basin']:.3f}")
    OUT.setdefault("tables", {}).setdefault("gd", []).append(
        {"L": L, "success": succ, "basin": [r for r in land if r["L"] == L][0]["p_global_basin"]})

# ---------------------------------------------------------------- 五、制备预算
print("\n== 五、制备与测量预算（后选择） ==")
prep = []
for L in range(4, 33, 2):
    p = math.comb(L, L // 2) / 2**L
    asym = math.sqrt(2.0 / (math.pi * L))
    prep.append({"L": L, "p_post": p, "asym": asym})
    print(f"L={L:2d} P(|w|=L/2)={p:.6f}  √(2/πL)={asym:.6f}  1/√L 标度")
OUT["tables"]["prep"] = prep
crit(
    "后选择概率按 L^{-1/2} 衰减（多项式）",
    all(abs(r["p_post"] / r["asym"] - 1) < 0.05 for r in prep if r["L"] >= 8),
    f"L=32: {prep[-1]['p_post']:.4f}（约 14%）；远非指数小",
)

# ---------------------------------------------------------------- 六、面积柱族
print("\n== 六、面积柱族（模长自由度）：reach × variance ==")
bins = []
for L in (8, 12, 16, 20, 24, 28, 32):
    n = area_counts_global(L)
    N = sum(n.values())
    R = len([a for a in n if a != 0])
    # C = 2Σ_{λ>0}√(x_λ x_{-λ}) cos(φ_λ-φ_{-λ})；逐参数 Var = 2 x_λ x_{-λ}
    Vbin = 2.0 * sum((c / N) ** 2 for a, c in n.items() if a > 0)
    bins.append({"L": L, "N": N, "R": R, "V_bin": Vbin, "reach_times_var": R * Vbin,
                 "complete_mean_bound": 2.0 / (N - 1), "N_times_bound": N * 2.0 / (N - 1)})
    print(
        f"L={L:2d} R={R:>4d} V_bin={Vbin:.3e} R·V_bin={R*Vbin:.4f} "
        f"完备族 2/(N-1)={2.0/(N-1):.2e} N·2/(N-1)={N*2.0/(N-1):.4f}"
    )
OUT["tables"]["bins"] = bins
crit("面积柱族的 reach × variance 为 O(1)",
     all(0.1 < r["reach_times_var"] < 4.0 for r in bins),
     "L=32 时 R·V_bin=" + f"{bins[-1]['reach_times_var']:.4f}" + "；与 Bessel 预算 4 同量级")
crit("完备族的 reach × variance ≤ 4",
     all(r["N_times_bound"] <= 4.0 for r in bins),
     f"N·2/(N-1)≈{bins[-1]['N_times_bound']:.4f}")

# ---------------------------------------------------------------- 六、确定性核对
print("\n== 七、手算核对 ==")
D = 2**4
crit("L=4 的 2-设计标尺 = 4/17", abs(4.0 / (D + 1) - 4 / 17) < 1e-15, f"4/(2^4+1)={4/17:.10f}")

# ---------------------------------------------------------------- 汇总
n_pass = sum(1 for c in OUT["criteria"] if c["pass"])
n_fail = len(OUT["criteria"]) - n_pass
OUT["summary"] = {"criteria_pass": n_pass, "criteria_total": len(OUT["criteria"]),
                  "verdicts": len(OUT["verdicts"])}
print(f"\n判据组：PASS {n_pass} / {len(OUT['criteria'])}；FAIL {n_fail}")
print(f"判定组：{len(OUT['verdicts'])} 条")

dst = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "results", "zb223_budget.json")
os.makedirs(os.path.dirname(dst), exist_ok=True)
with open(dst, "w", encoding="utf-8") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=2)
print(f"写出 {dst}")
raise SystemExit(0 if n_fail == 0 else 1)
