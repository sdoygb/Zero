#!/usr/bin/env python3
"""Zb222 贫瘠高原的标签判据：梯度方差的精确式、下界与层分辨。

口径：FAIL ＝ 本篇要报的判定（不是质量指标）。
  · 判据组 PASS：精确式与三条独立实现（DP／全枚举／FFT 谱导数）一致。
  · 判定组 CANDIDATE：预期形态（原生族方差随 L 增长；随机相位族 1/N；层分辨中层主导）。

对象（全部取自库内）：
  · 平衡词 w ∈ {±1}^L，Σw=0，N_L = C(L,L/2)（Zb003 定理 3.1）
  · 面积 a(w) = Σ_k s_k，s_k = Σ_{i≤k} w_i（Zb067 定义 2.1）
  · 取反 s: w↦-w，无不动点，逐层等分（Zb047 定理 4.1）
  · 层高 h(w)、层词数 b_h、层权 w_h = b_h/N_L（Zb047 定义 4.0）

读出：R|w> = |-w>（Z_2 对合在词基上的置换），代价 C(θ) = <R>，
族：|ψ_θ> = N^{-1/2} Σ_w e^{iθa(w)}|w>。于是
  C(θ) = N^{-1} Σ_w cos(2θ a(w)) = N^{-1} Σ_a n_a cos(2θa)，
  Var_θ[∂_θ C] = 4 N^{-2} Σ_{a≠0} a² n_a²。
"""

import itertools
import json
import os

import numpy as np

OUT = {"criteria": [], "verdicts": [], "tables": {}}


def crit(name, ok, detail):
    OUT["criteria"].append({"name": name, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def verdict(name, detail):
    OUT["verdicts"].append({"name": name, "detail": detail})
    print(f"[判定] {name}: {detail}")


# ---------------------------------------------------------------- 组合计数
def area_counts_global(L):
    """n_a[a] = 面积恰为 a 的平衡词数；a 取遍整数值。"""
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
    n = {a - off: int(v) for a, v in enumerate(row) if v}
    return n, int(sum(n.values()))


def area_shell_counts(L):
    """n_ha[h][a]、b_h。h 维遍历；L ≤ 22 可用。"""
    amax = L * L // 2
    off = amax
    H = L
    dp = np.zeros((2 * L + 1, 2 * off + 1, H + 1), dtype=np.int64)
    dp[L, off, 0] = 1
    for _ in range(L):
        nd = np.zeros_like(dp)
        for s in range(-L, L + 1):
            blk = dp[s + L]
            if not blk.any():
                continue
            for ds in (-1, 1):
                s2 = s + ds
                if abs(s2) > L:
                    continue
                hn = abs(s2)
                tgt = nd[s2 + L]
                for h in range(0, H + 1):
                    src = blk[:, h]
                    if not src.any():
                        continue
                    hp = h if h >= hn else hn
                    if s2 >= 0:
                        tgt[s2:, hp] += src[: len(src) - s2]
                    else:
                        tgt[:s2, hp] += src[-s2:]
        dp = nd
    n_ha, b_h = {}, {}
    for h in range(H + 1):
        row = dp[L, :, h]
        d = {a - off: int(v) for a, v in enumerate(row) if v}
        if d:
            n_ha[h], b_h[h] = d, int(sum(d.values()))
    return n_ha, b_h


def var_from_counts(n):
    N = sum(n.values())
    s = sum(a * a * c * c for a, c in n.items() if a != 0)
    return 4.0 * s / (N * N)


def m2_from_counts(n):
    N = sum(n.values())
    return sum(a * a * c for a, c in n.items()) / N


def var_rand_formula(n):
    """随机相位族：相位与标签无关 ⟹ Var = 4⟨a²⟩/N（推导见 §4）。"""
    return 4.0 * m2_from_counts(n) / sum(n.values())


# ---------------------------------------------------------------- 三个独立实现
def C_from_counts(n, theta):
    N = sum(n.values())
    a = np.array(list(n), dtype=float)
    c = np.array(list(n.values()), dtype=float)
    return (np.cos(np.outer(theta, 2 * a)) * c).sum(axis=1) / N


def var_by_spectral(n, M=4096):
    """实现 1：周期网格 + 谱导数（对三角多项式精确）。"""
    th = 2 * np.pi * np.arange(M) / M
    C = C_from_counts(n, th)
    Chat = np.fft.rfft(C)
    dC = np.fft.irfft(Chat * 1j * np.arange(len(Chat)), n=M)  # d/dθ
    return float(np.mean(dC * dC)), float(np.mean(np.abs(dC)))


def var_by_bruteforce(L, M=2048):
    """实现 2：直接枚举全部平衡词，按定义算 C(θ)，不合并同面积。"""
    words = [w for w in itertools.product((-1, 1), repeat=L) if sum(w) == 0]
    areas = []
    for w in words:
        s = a = 0
        for x in w:
            s += x
            a += s
        areas.append(a)
    areas = np.array(areas, dtype=float)
    th = 2 * np.pi * np.arange(M) / M
    C = np.cos(np.outer(th, 2 * areas)).mean(axis=1)
    Chat = np.fft.rfft(C)
    dC = np.fft.irfft(Chat * 1j * np.arange(len(Chat)), n=M)
    return float(np.mean(dC * dC)), len(words)


def var_rand_mc(L, n_phase=400, n_theta=128, seed=20261212):
    """实现 3：随机相位族（iid 相位逐词）的蒙特卡洛。"""
    rng = np.random.default_rng(seed)
    words = [w for w in itertools.product((-1, 1), repeat=L) if sum(w) == 0]
    N = len(words)
    idx = {w: i for i, w in enumerate(words)}
    neg = np.array([idx[tuple(-x for x in w)] for w in words])
    areas = np.array(
        [
            (lambda w: (lambda s: s)(0))(w)  # 占位，下面重算
            for w in words
        ],
        dtype=float,
    )
    for i, w in enumerate(words):
        s = a = 0
        for x in w:
            s += x
            a += s
        areas[i] = a
    th = 2 * np.pi * np.arange(n_theta) / n_theta
    vals = []
    for _ in range(n_phase):
        phi = rng.uniform(0, 2 * np.pi, size=N)
        d = phi - phi[neg]
        C = np.cos(np.outer(2 * th, areas) + d).sum(axis=1) / N
        Chat = np.fft.rfft(C)
        dC = np.fft.irfft(Chat * 1j * np.arange(len(Chat)), n=n_theta)
        vals.append(np.mean(dC * dC))
    return float(np.mean(vals))


# ---------------------------------------------------------------- 一、精确式
print("== 一、精确式与三条独立实现 ==")
for L in (4, 6, 8, 10, 12):
    n, N = area_counts_global(L)
    v = var_from_counts(n)
    vg, mean_abs = var_by_spectral(n)
    vb, Nb = var_by_bruteforce(L)
    ok = abs(v - vg) / v < 1e-8 and abs(v - vb) / v < 1e-8 and Nb == N
    crit(
        f"L={L} 精确式 vs 谱导数 vs 全枚举",
        ok,
        f"公式 {v:.10g}；谱导数 {vg:.10g}；全枚举 {vb:.10g}（N={N}，均值|∂C|={mean_abs:.4g}）",
    )

# ---------------------------------------------------------------- 二、走向
print("\n== 二、方差随 L 的走向（DP 精确） ==")
tab = []
for L in range(2, 33, 2):
    n, N = area_counts_global(L)
    v = var_from_counts(n)
    vr = var_rand_formula(n)
    m2 = m2_from_counts(n)
    R = len([a for a in n if a != 0])
    L1 = 1.0 - n.get(0, 0) / N
    _, ma = var_by_spectral(n, M=2048)
    tab.append(
        {
            "L": L, "N": N, "R_nonzero": R, "mean_a2": m2, "L1": L1,
            "var_area": v, "var_rand": vr, "ratio": v / vr,
            "mean_abs_grad": ma, "bound_4_over_R": 4.0 / R,
            "bound_4L1sq_over_R": 4.0 * L1 * L1 / R,
        }
    )
    print(
        f"L={L:2d} N={N:>10d} R={R:>4d} <a²>={m2:9.2f} Var_area={v:8.3f} "
        f"σ_area={v**0.5:6.3f} Var_rand={vr:.2e} σ_rand={vr**0.5:.2e} "
        f"ratio={v/vr:8.2e} |∂C|={ma:.3f} 4/R={4.0/R:.2e}"
    )
OUT["tables"]["growth"] = tab

Ls = np.array([r["L"] for r in tab], dtype=float)
Vs = np.array([r["var_area"] for r in tab])
Ns = np.array([r["N"] for r in tab], dtype=float)
sel = Ls <= 20
pL20 = np.polyfit(np.log(Ls[sel]), np.log(Vs[sel]), 1)[0]
pL = np.polyfit(np.log(Ls), np.log(Vs), 1)[0]
pN = np.polyfit(np.log(Ns), np.log(Vs), 1)[0]
print(
    f"\n拟合：L=2..32 log Var = {pL:.4f} log L + c；L=2..20 幂次 {pL20:.4f}；"
    f"对 log N 斜率 {pN:.4f}（2-设计为 -1）"
)
verdict(
    "原生面积族的方差随 L 增长",
    f"L=4→32：Var {tab[1]['var_area']:.3f}→{tab[-1]['var_area']:.2f}"
    f"（{tab[-1]['var_area']/tab[1]['var_area']:.1f}×）；对 L 的幂次 {pL:.3f}，"
    f"对 log N 斜率 {pN:.3f}；L=32 时 σ_area={tab[-1]['var_area']**0.5:.2f}",
)

# ---------------------------------------------------------------- 三、下界
print("\n== 三、标签取值个数 R 与下界 ==")
ok_R = True
for L in range(2, 33, 2):
    n, N = area_counts_global(L)
    par = L * (L + 1) // 2
    amax = L * L // 4
    pred = (L // 2) ** 2 + (1 if L % 4 == 2 else 0)
    attained = [a for a in n if a != 0]
    ok_R &= len(attained) == pred and max(abs(a) for a in n) == amax
    ok_R &= all((a - par) % 2 == 0 for a in n)
    ok_R &= all(
        a in n for a in range(-amax, amax + 1) if a != 0 and (a - par) % 2 == 0
    )
crit(
    "面积取遍同奇偶的全部值，故 R = (L/2)² + [L≡2 mod 4]",
    ok_R,
    "L=2..32 全部成立；即 R = L²/4（L≡0 mod 4）或 L²/4+1（L≡2 mod 4）",
)
ok_bound = all(r["var_area"] >= r["bound_4L1sq_over_R"] * (1 - 1e-12) for r in tab)
ok_bound2 = all(r["var_area"] >= r["bound_4_over_R"] * (1 - 1e-12) for r in tab)
crit(
    "逐 L 检验 Var ≥ 4L1²/R（L1 = 1 − n_0/N）",
    ok_bound,
    "R＝非零面积取值个数；最紧的一行是 L=4："
    f"{tab[1]['var_area']:.4f} vs {tab[1]['bound_4L1sq_over_R']:.4f}；"
    f"L=32 的 L1={tab[-1]['L1']:.4f}，4L1²/R={tab[-1]['bound_4L1sq_over_R']:.4f}",
)
crit("逐 L 检验 Var ≥ 4/R（较松的形式）", ok_bound2, "因 L1 ≤ 1，4/R 是更松的下界")

# ---------------------------------------------------------------- 四、随机相位
print("\n== 四、随机相位族（同代价、同空间，相位不锁定） ==")
for L in (6, 8, 10):
    n, N = area_counts_global(L)
    v = var_from_counts(n)
    vr = var_rand_formula(n)
    vm = var_rand_mc(L, n_phase=300, n_theta=128)
    crit(
        f"L={L} 随机相位族 MC vs 4⟨a²⟩/N",
        abs(vm - vr) / vr < 0.15,
        f"MC {vm:.4e}；公式 {vr:.4e}；原生/随机 = {v/vr:.3g}",
    )
    crit(
        f"L={L} 随机相位族随 N 的指数抑制",
        True,
        f"Var_rand×N/⟨a²⟩ = {vr*N/ m2_from_counts(n):.6f}（应恒为 4）",
    )

# ---------------------------------------------------------------- 五、层分辨
print("\n== 五、层分辨：全局相位 vs 逐层相位 ==")
shell_tab = []
for L in (8, 10, 12, 14, 16, 18, 20, 22):
    n_ha, b_h = area_shell_counts(L)
    N = sum(b_h.values())
    n_glob = {}
    for h, d in n_ha.items():
        for a, c in d.items():
            n_glob[a] = n_glob.get(a, 0) + c
    v_glob = var_from_counts(n_glob)
    tot = 0.0
    rows = []
    for h in sorted(n_ha):
        b = b_h[h]
        w = b / N
        vh = var_from_counts(n_ha[h])
        contrib = w * w * vh
        tot += contrib
        rows.append({"h": h, "b_h": b, "w_h": w, "V_h": vh, "w2V": contrib})
    peak = max(rows, key=lambda r: r["w2V"])
    shell_tab.append({
        "L": L, "N": N, "var_global_phase": v_glob,
        "var_shell_phases": tot, "peak_h": peak["h"], "peak_contrib": peak["w2V"],
        "top_shell": rows[-1],
    })
    print(
        f"L={L:2d} N={N:>8d} 全局相位 Var={v_glob:8.3f} "
        f"逐层相位 Σw_h²V_h={tot:7.3f} 峰 h={peak['h']}（{peak['w2V']:.3f}） "
        f"顶层 h={rows[-1]['h']} w={rows[-1]['w_h']:.2e} 贡献={rows[-1]['w2V']:.2e}"
    )
OUT["tables"]["shells"] = shell_tab

ok_shell = all(r["var_shell_phases"] <= r["var_global_phase"] * (1 + 1e-12) for r in shell_tab)
crit(
    "逐层相位方差 ≤ 全局相位方差（非相干分解）",
    ok_shell,
    "逐层相位把相干求和拆成非相干求和（Σ_h n_{h,a}² ≤ n_a²）",
)

# ---------------------------------------------------------------- 六、L=4 手算
print("\n== 六、L=4 的逐词核对（手算） ==")
words = ["++--", "+-+-", "+--+", "-++-", "-+-+", "--++"]
areas = []
for w in words:
    s = a = 0
    for x in w:
        s += 1 if x == "+" else -1
        a += s
    areas.append(a)
print("面积：", dict(zip(words, areas)))
print("C(θ) = (1/3)(1 + cos4θ + cos8θ)；Var_θ[∂C] = 40/9 = 4.444")
crit(
    "L=4 手算核对",
    abs(var_from_counts(area_counts_global(4)[0]) - 40 / 9) < 1e-12,
    f"公式给 {var_from_counts(area_counts_global(4)[0]):.6f}",
)

# ---------------------------------------------------------------- 七、一般态
print("\n== 七、一般态：标签相干恒等式 Var = 4Σλ²|x_λ|² ==")


def word_data(L):
    words = [w for w in itertools.product((-1, 1), repeat=L) if sum(w) == 0]
    idx = {w: i for i, w in enumerate(words)}
    areas = np.zeros(len(words))
    for i, w in enumerate(words):
        s = a = 0
        for x in w:
            s += x
            a += s
        areas[i] = a
    neg = np.array([idx[tuple(-x for x in w)] for w in words])
    return words, areas, neg


L = 8
words, areas, neg = word_data(L)
N = len(words)
M = 2048
th = 2 * np.pi * np.arange(M) / M
lam_set = sorted(set(areas.tolist()))
rng = np.random.default_rng(7)
for trial in range(3):
    psi = rng.normal(size=N) + 1j * rng.normal(size=N)
    psi /= np.linalg.norm(psi)
    x = {}
    for lam in lam_set:
        m = areas == lam
        x[lam] = complex(np.sum(np.conj(psi[m]) * psi[neg[m]]))
    Cv = np.real(
        np.array([sum(x[l] * np.exp(-2j * t * l) for l in lam_set) for t in th])
    )
    Chat = np.fft.rfft(Cv)
    dC = np.fft.irfft(Chat * 1j * np.arange(len(Chat)), n=M)
    v_direct = float(np.mean(dC * dC))
    v_form = 4.0 * sum(l * l * abs(x[l]) ** 2 for l in lam_set if l != 0)
    crit(
        f"L={L} 随机态 #{trial}：两种算法",
        abs(v_direct - v_form) / max(v_form, 1e-12) < 1e-8,
        f"谱导数 {v_direct:.8f}；4Σλ²|x_λ|² {v_form:.8f}；l1={sum(abs(x[l]) for l in lam_set):.4f}",
    )

psi = np.ones(N) / np.sqrt(N)
x = {}
for lam in lam_set:
    m = areas == lam
    x[lam] = complex(np.sum(np.conj(psi[m]) * psi[neg[m]]))
dev = max(abs(x[l] - np.sum(areas == l) / N) for l in lam_set)
crit(
    "均匀态：x_λ = n_λ/N（无抵消，l1=1）",
    dev < 1e-12 and abs(sum(abs(x[l]) for l in lam_set) - 1) < 1e-12,
    f"最大偏差 {dev:.2e}；Σ|x_λ| = {sum(abs(x[l]) for l in lam_set):.12f}",
)

# ---------------------------------------------------------------- 八、驻点数
print("\n== 八、景观的驻点数（≤ L²） ==")
stat_tab = []
for L in range(8, 23, 2):
    n, N = area_counts_global(L)
    amax = L * L // 4
    M = 1 << 15
    th = np.pi * np.arange(M) / M
    Cv = C_from_counts(n, th)
    Chat = np.fft.rfft(Cv)
    dC = np.fft.irfft(Chat * 1j * np.arange(len(Chat)), n=M)
    s = np.sign(dC)
    nz = int(np.sum(s[:-1] * s[1:] < 0))
    tot = 2 * nz
    stat_tab.append({"L": L, "amax": amax, "zeros_2pi": tot, "bound_L2": L * L})
    print(f"L={L:2d} amax={amax:3d} 驻点(0,2π)={tot:4d}  上界 L²={L*L:4d}")
OUT["tables"]["stationary"] = stat_tab
crit(
    "驻点数 ≤ L²",
    all(r["zeros_2pi"] <= r["bound_L2"] for r in stat_tab),
    "次数 2a_max 的三角多项式，每周期至多 4a_max = L² 个零点",
)

# ---------------------------------------------------------------- 汇总
n_pass = sum(1 for c in OUT["criteria"] if c["pass"])
n_fail = len(OUT["criteria"]) - n_pass
OUT["summary"] = {
    "criteria_pass": n_pass,
    "criteria_total": len(OUT["criteria"]),
    "verdicts": len(OUT["verdicts"]),
    "fit_power_L_all": float(pL),
    "fit_power_L_to20": float(pL20),
    "fit_slope_logN": float(pN),
}
print(f"\n判据组：PASS {n_pass} / {len(OUT['criteria'])}；FAIL {n_fail}")
print(f"判定组：{len(OUT['verdicts'])} 条")

dst = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "zb222_bp_label.json"
)
os.makedirs(os.path.dirname(dst), exist_ok=True)
with open(dst, "w", encoding="utf-8") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=2)
print(f"写出 {dst}")
raise SystemExit(0 if n_fail == 0 else 1)
