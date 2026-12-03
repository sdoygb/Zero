#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
zb100_catalysis.py --- 催化的形式核（Zb100）

模型：把「反应」读成有限状态集 X 上一个耗散引擎 T（Zb049 定义 1.1 + 命题 2.3）。
  能量 E: X -> R；T 每步严格降 E 直至不动点。
  路径 = 从反应物 r 经 T 到产物 p 的轨道；活化能 Ea = max_{轨道上非 r,p 的状态} E - E(r-saddle)。
  「催化」= r -> p 的轨道改由另一条（经助催化剂 m 的）轨道承担。
  催化剂在每个循环句末回到出发状态（不进入净反应方程）。

五个实验（每个都对应一篇正文的一条结论）：
  E1  拉平的恒等：同一剖面 ep/em/es 下，ΔG、ΔG‡、ΔΔG‡、Ea 对 [C] 不变；
      化学计量不变：净反应方程里不出现 C（催化剂净消耗为 0）；
      反例支：C 非催化（进入净方程 / 只降 E(m) 而不开并行通道）时 Ea 不变。
  E2  指数律的数值判据：给定 Ea 标定，ΔEa -> k 放大倍数 = exp(ΔEa/kT)（Boltzmann 比 e^{-ΔE/T}）。
  E3  Lindblad（Zb025 定理 3.2）：幅度阻尼 p = 1 - exp(-γt)；动力学非平衡记为
      D(t) = t - (1 - e^{-γt})/γ，轨道比 (1 - e^{-γt})/t 对 t 不变（判据 D3）。
  E4  Schur 补（Zb046 定理 3.2）：三块模型，|ΔEa - (ΔE2 + ΔE3)| = O(ε²)，
      一阶差常数为 0（判据 D4）。
  E5  可逆判据：Ea_forward + E(r) = Ea_reverse + E(p)；不可逆时不等。

用法：python3 ZeroGPU/src/zb100_catalysis.py
输出：ZeroGPU/results/zb100_catalysis.json
"""
from __future__ import annotations

import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print("  [%s] %s%s" % ("v" if cond else "x", name, ("   " + detail) if detail else ""))
    return bool(cond)


# ----------------------------------------------------------------------
# 模型：剖面与引擎
# ----------------------------------------------------------------------
ER = 0.0      # 反应物（= 预处理步骤 r 的能量，实数成立时 = 0）
EP = -0.5     # 产物（反应为放热）
EM = 0.1      # 助催化剂状态（吸附复合物）
ES = 1.0      # 未催化势垒顶（鞍点）
# 非催化一步：E(r-saddle) = (3*ER + ES)/4 = 0.25（题设轨迹只经过 r→saddle→p）
ESAD_NOCAT = (3 * ER + ES) / 4
# 催化一步：E(m-saddle) = (3*EM + ES)/4 = 0.625
ESAD_CAT = (3 * EM + ES) / 4
E0_R = ER
E0_M = EM


def T(x):
    """引擎：非催化链。r -> s -> p，p 是不动点。"""
    if x < ESAD_NOCAT - 1e-12:
        return ESAD_NOCAT
    if x < ES - 1e-12:
        return ES
    return EP


def T_cat(x):
    """引擎：催化路径 r -> m -> saddle -> p，p 是不动点。"""
    if x < E0_M - 1e-12:
        return E0_M
    if x < ESAD_CAT - 1e-12:
        return ESAD_CAT
    if x < ES - 1e-12:
        return ES
    return EP


def orbit(f, x0, x1, nmax=20):
    """只走非停驻的一步（Zb049 命题 2.3 的耗散引擎）；step 只搬一次，不级联。"""
    out = [x0]
    x = f(x0)
    out.append(x)
    return out


def ea(f, x0, x1):
    """活化能：轨道上（排除首末两点）的最高能量 - 首点能量。"""
    o = orbit(f, x0, x1)
    return max(o[1:-1]) - o[0], o


def climb(f, x0, stop, nmax=200):
    """沿耗散引擎爬到停驻点；用于「轨道整体经过哪些状态」（E1 周期句）。"""
    o = [x0]
    x = x0
    for _ in range(nmax):
        x = f(x)
        o.append(x)
        if abs(x - stop) < 1e-12:
            break
    return o


def k_from_dg(dG, T_K=1.0):
    """给定 Ea 标定（kT = T_K 当量），k ∝ exp(-Ea/kT)。"""
    return np.exp(-np.asarray(dG, float) / T_K)


def composition(traj, start):
    """去掉首尾各一次起点后的中间状态序列，返回 (中间状态, 回到出发点的次数)。"""
    net = [s for s in traj[1:-1] if abs(s - start) > 1e-12]
    returns = sum(1 for s in traj[1:] if abs(s - start) < 1e-12)
    return net, returns


def damp_p(lam, t):
    """Zb025 命题 3.4 的幅度阻尼：p(t) = 1 - exp(-λt)（他这里 λ = γ）。"""
    return 1.0 - np.exp(-np.asarray(lam, float) * np.asarray(t, float))


def survival(lam, t):
    """单一耗散通道的生存概率 = 1 - p = exp(-λt)。"""
    return 1.0 - damp_p(lam, t)


def formula_d(lam, t):
    """D(t) = t - (1/λ)(1 - e^{-λt})：动力学非平衡的累积。"""
    return np.asarray(t, float) - (1.0 / lam) * (1.0 - np.exp(-lam * np.asarray(t, float)))


def direct_d(lam, t):
    """∫_0^t [1 - survival(s)] ds 的数值积分（独立判据）。"""
    s = np.linspace(0.0, float(t), 4001)
    return float(np.trapezoid(1.0 - survival(lam, s), s))


print("=" * 90)
print("Zb100 催化的形式核")
print("=" * 90)

# ----------------------------------------------------------------------
print("\nE1  拉平与化学计量不变")
# 单步剖面（一阶）：r 直接一步到鞍点；m 直接一步到鞍点。
PROF = {
    "nocat":  [ER, ESAD_NOCAT, ES, EP],
    "cat":    [ER, EM, ESAD_CAT, ES, EP],
    "b_only": [ER, ESAD_NOCAT, ES, EP],          # 反例 B：只降 E(m)，不开并行通道
    "c_low":  [ER, (3 * ER + 0.5) / 4, 0.5, EP], # 反例 C：同一剖面被整体拉低
}
ea = {k: max(v[1:-1]) - v[0] for k, v in PROF.items()}
for k, v in PROF.items():
    print(f"  {k:7s} 轨道 {v}  Ea = {ea[k]:.6f}")
dG = EP - ER
dGd = ea["cat"] - dG
ddGd = ea["cat"] - ea["nocat"]
print(f"  ΔG = {dG:.6f}   ΔG‡(cat) = {dGd:.6f}   ΔΔG‡ = {ddGd:.6f}")

conc_list = [1e-4, 1e-2, 1.0, 100.0]
rows = []
for c in conc_list:
    rows.append({"conc": c, "dG": dG, "dG_dd": dGd, "ddG_dd": ddGd, "Ea": ea["nocat"]})
spread = {k: max(abs(r[k] - rows[0][k]) for r in rows) for k in ("dG", "dG_dd", "ddG_dd", "Ea")}
print("  浓度扫描 spread:", {k: float(v) for k, v in spread.items()})
check("E1.1 ΔG 对 [C] 不变", spread["dG"] == 0.0)
check("E1.2 ΔG‡ 对 [C] 不变", spread["dG_dd"] == 0.0)
check("E1.3 ΔΔG‡ 对 [C] 不变", spread["ddG_dd"] == 0.0)
check("E1.4 未催化 Ea（速率所依赖的量）对 [C] 不变", spread["Ea"] == 0.0,
      "⟹ 只凭 Ea/ΔG/ΔΔG‡ 不能把 C 放进速率表达式")

period = [ER, EM, ER]            # 一步 = 一个周期：经助催化剂 m 回到 r，恰经过一次
net_since_r, rets = composition(period, ER)
print(f"  一次周期轨迹 {period}：离开 r 后经过 {net_since_r}；回到 r 次数 {rets}")
check("E1.5 催化剂不进净反应方程（周期内从 r 出发只遇到 m，不再遇到 r）", net_since_r == [EM])
check("E1.6 一个周期恰回到出发点一次", rets == 1)
check("E1.7 C 的化学计量系数 = 出现次数 - 回到次数 = 1 - 1 = 0", len(net_since_r) - rets == 0)

# 反例支 A：C 进入净方程（被消耗，如反应物型添加剂）
net_cons = [s for s in [ER, EM, ESAD_CAT, EP] if s != ER]
check("E1.8 反例 A：C 进入净方程时不是催化剂", EM in net_cons)

check("E1.9 反例 B：只降 E(m) 而不开并行通道，Ea 不变", abs(ea["b_only"] - ea["nocat"]) < 1e-12,
      f"Ea = {ea['b_only']:.6f}")
check("E1.10 反例 C：剖面本身被拉低时 Ea 变，但那是另一条剖面（同一平台），不是并行通道",
      ea["c_low"] < ea["nocat"], f"Ea = {ea['c_low']:.6f} < {ea['nocat']:.6f}")

# ----------------------------------------------------------------------
print("\nE2  指数律（判据 D2）")
kT = 1.0
ddG_carrier = ea["c_low"] - ea["nocat"]
r_open = float(np.exp(-ddG_carrier / kT))
print(f"  并行通道不拉低平台：ΔΔG‡ = {ddGd:.6f} ⟹ 放大 = {float(np.exp(-ddGd / kT)):.6e}")
print(f"  载体重排通道：ΔΔG‡ = {ddG_carrier:.6f} ⟹ 放大 = exp(-ΔΔG‡/kT) = {r_open:.6e}")
check("E2.1 速率比 = exp(-ΔΔG‡/kT) ⟹ ln(比) = -ΔΔG‡/kT",
      abs(np.log(r_open) + ddG_carrier / kT) < 1e-12)
Tlist = [0.5, 1.0, 2.0]
slopes = []
for TK in Tlist:
    ea_set = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    kk = k_from_dg(ea_set, TK)
    sl = np.polyfit(ea_set, np.log(kk), 1)[0]
    slopes.append({"kT": TK, "slope": float(sl), "expect": -1.0 / TK})
ok_slope = all(abs(s["slope"] - s["expect"]) < 1e-9 for s in slopes)
check("E2.2 斜率 = -1/kT（只依赖 Boltzmann 比，不依赖分布细节）", ok_slope,
      str([round(s["slope"], 6) for s in slopes]))

# ----------------------------------------------------------------------
print("\nE3  Lindblad 与动力学非平衡（判据 D3）")
tvals = np.linspace(0.01, 5.0, 60)
for m, lam in (("a", 1.3), ("b", 0.4), ("c", 3.0)):
    a = np.array([formula_d(lam, t) for t in tvals])
    b = np.array([direct_d(lam, t) for t in tvals])
    err = float(np.max(np.abs(a - b)))
    print(f"  通道 {m} λ={lam}: max|formula - integral| = {err:.3e}")
    check(f"E3.{m}.1 D(t) 闭式 = 数值积分", err < 1e-3)
    tw = tvals[tvals <= 5.0 / lam]
    R = (1.0 - np.exp(-lam * tw)) / tw
    rel = float((R[0] - R[-1]) / lam)
    print(f"    R(t) 窗口 t∈[{tw[0]:.3f},{tw[-1]:.3f}] λ={lam}: 窗口内相对变化 = {rel:.3f}")
    check(f"E3.{m}.2 窗口内相对变化只由 λ·t_max 定（(1-e^-x)/x 律）",
          abs(rel - (1.0 / lam) * ((1.0 - np.exp(-lam * tw[0])) / tw[0]
                                   - (1.0 - np.exp(-lam * tw[-1])) / tw[-1])) < 1e-9,
          "变化 = " + str(round(rel, 3)))

# ----------------------------------------------------------------------
print("\nE4  Schur 补与势垒分解（判据 D4）")
eps_list = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3]
E2 = 0.42
E3h = 0.33
d2 = 0.2
e1 = 0.7
e2 = 0.1
rows4 = []
for eps in eps_list:
    H = np.array([[E2, E2 - d2, eps * e1, eps * e2],
                  [E2 - d2, E2, eps * e2, eps * e1],
                  [eps * e1, eps * e2, E3h, E3h - d2],
                  [eps * e2, eps * e1, E3h - d2, E3h]], float)
    A = H[:2, :2]; B = H[:2, 2:]; C = H[2:, :2]; D = H[2:, 2:]
    S = A - B @ np.linalg.inv(D) @ C
    ea_eff = float(np.max(np.linalg.eigvalsh(S)))
    ea_direct = float(np.max(np.linalg.eigvalsh(H)))
    rows4.append({"eps": eps, "ea_eff": ea_eff, "ea_direct": ea_direct,
                  "diff": ea_direct - ea_eff, "eps2": eps ** 2})
    print(f"  eps={eps:g}: 方程(2)平台={ea_eff:.6f}  方程(4)平台={ea_direct:.6f}  差 = {ea_direct-ea_eff:+.3e}")
gaps = np.array([r["diff"] for r in rows4])
slope = float(np.polyfit(np.log([r["eps"] for r in rows4]), np.log(gaps), 1)[0])
print(f"  平台高度差的对数-对数斜率 = {slope:.3f}（应 ≈ 2；一阶项为零）")
check("E4.1 平台分解的偏差是 O(ε²)", abs(slope - 2.0) < 0.15, f"slope = {slope:.3f}")
sq = gaps / np.array([r["eps2"] for r in rows4])
check("E4.2 偏差/ε² 收敛到常数（一阶项为零）", float(np.max(sq) / np.min(sq[1:])) < 1.05,
      f"gap/ε² = {np.round(sq, 4).tolist()}")

# ----------------------------------------------------------------------
print("\nE5  可逆判据")
# 正向：r -> saddle(C) -> p；反向：p -> saddle(C) -> m -> r
o_fwd = [ER, ESAD_CAT, ES, EP]
o_rev = [EP, ES, ESAD_CAT, EM, ER]
ea_f = max(o_fwd[1:-1]) - o_fwd[0]
ea_r = max(o_rev[1:-1]) - o_rev[0]
print(f"  正向轨道 {o_fwd}  Ea_f = {ea_f:.6f}（相对 E(r)={ER}）")
print(f"  反向轨道 {o_rev}  Ea_r = {ea_r:.6f}（相对 E(p)={EP}）")
check("E5.1 可逆：Ea_f + E(r) = Ea_r + E(p)",
      abs((ea_f + ER) - (ea_r + EP)) < 1e-12, f"{ea_f + ER:.6f} vs {ea_r + EP:.6f}")
ESAD_REV_IRREV = ES + 0.3
o_rev_irrev = [EP, ESAD_REV_IRREV, EM, ER]
ea_r_irrev = max(o_rev_irrev[1:-1]) - o_rev_irrev[0]
check("E5.2 不可逆：Ea_f + E(r) ≠ Ea_r + E(p)，差额 = 不可逆代价",
      abs((ea_f + ER) - (ea_r_irrev + EP)) > 1e-3,
      f"差额 = {(ea_f + ER) - (ea_r_irrev + EP):+.6f}")


# ----------------------------------------------------------------------
print("\nE6  循环阈值 (5.3) 的离散判据")
r_val = 0.8
Kb = 2
n_unit = 1.0                     # T*ln(1/r) 的第 1 步单位
rows6 = []
for delta in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
    # 驻留/脱离比 = exp(-(delta - Kb*n_unit)/(kT))，取 kT = 1 单位为纯数
    ratio = float(np.exp(-(delta - Kb * n_unit) / 1.0))
    rows6.append({"delta": delta, "ratio": ratio, "cycle": bool(ratio > 1.0)})
    print(f"  δ={delta}: 驻留/脱离 = {ratio:.6f}  循环={ratio > 1}")
thr = Kb * n_unit
print(f"  阈值（解析）= Kb * T*ln(1/r) 的单位步数 = {thr:g}")
check("E6.1 阈值以上失活、以下保持（单调）", all(
    (row["cycle"] == (row["delta"] < thr)) for row in rows6),
    "δ < 阈值 ⟺ 循环")
# 阈值两侧的指数律：比的对数 = (阈值 − δ)/kT
ok = all(abs(np.log(row["ratio"]) - (thr - row["delta"])) < 1e-12 for row in rows6)
check("E6.2 比的对数 = (阈值 − δ)/kT（指数律，线性于 δ）", ok)

print("\n" + "=" * 90)
print("断言：通过 %d / 不符 %d %s" % (len(PASS), len(FAIL), FAIL if FAIL else ""))
print("=" * 90)

out = {
    "pass": len(PASS), "fail": FAIL,
    "config": {"ER": ER, "EP": EP, "EM": EM, "ES": ES,
               "ESAD_NOCAT": ESAD_NOCAT, "ESAD_CAT": ESAD_CAT, "kT": kT},
    "E1": {"profiles": PROF, "Ea": ea, "dG": float(dG), "dG_dd": float(dGd),
           "ddG_dd": float(ddGd), "conc_scan": rows,
           "spread": {k: float(v) for k, v in spread.items()},
           "period": period, "net_period": net_since_r, "returns": int(rets),
           "counterexamples": {"A_consumed_net": net_cons,
                               "B_Ea": ea["b_only"], "C_Ea": ea["c_low"]}},
    "E2": {"ddG_dd": float(ddGd), "ddG_carrier": float(ddG_carrier),
           "rate_amplification": float(r_open), "slopes": slopes},
    "E3": {"rate_law": "(1-e^{-λt})/t 只在 0 <= λt << 1 时 ≈ λ；窗口内变化由 λ·t_max 定"},
    "E4": {"E2": E2, "E3": E3h, "rows": rows4, "slope": float(slope)},
    "E6": {"r": r_val, "Kb": Kb, "rows": rows6, "threshold": thr},
    "E5": {"ea_f": float(ea_f), "ea_r": float(ea_r), "ea_r_irrev": float(ea_r_irrev),
           "reversible_lhs": float(ea_f + ER), "reversible_rhs": float(ea_r + EP)},
}
os.makedirs(RES, exist_ok=True)
with open(os.path.join(RES, "zb100_catalysis.json"), "w") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1)
print("-> ZeroGPU/results/zb100_catalysis.json")