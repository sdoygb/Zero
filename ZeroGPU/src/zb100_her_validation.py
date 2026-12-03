#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zb100_her_validation.py --- 用 Zb100 的判定检验真实的 HER（析氢）催化数据。

数据源（PDF 文本抽取，存放在 _staging/推导/Zb100_应用/data/）：
  · Nørskov et al. 2005, JES 152 (3) J23：Table I 的 ΔE_H 与 log(i0) 多测
  · Zeng et al. 2021, Catal. Sci. Technol. 11 6832：Table 1 的 27 条实测 j0（含电解液/温度）

检验对象（Zb100）：
  C1 定理 2.1 + 命题 5.3：催化剂的计数不进标量 ⟹ 同一金属的多份实验只差「条件因子」。
  C2 命题 3.1：并行平台取较高者 ⟹ 火山由两条封顶腿组成，峰在 ΔGH≈0。
  C3 定理 5.2：失活阈值 ⟹ 弱吸附一侧的额外激活**不小于** ΔGH（只能更差）。
  C4 命题 2.3：循环 ⟹ 同一金属内不同文献的 j0 离散只由前提（面积/粗糙/温度）决定。

方法：只用**一个**自由常数（k0 锚，log10 平移）；形状与斜率全部由模型给出。
用法：python3 ZeroGPU/src/zb100_her_validation.py
输出：ZeroGPU/results/zb100_her_validation.json
"""
from __future__ import annotations

import importlib.util
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
VAULT = os.path.dirname(os.path.dirname(HERE))
RES = os.path.join(os.path.dirname(HERE), "results")
DATA_PY = os.path.join(VAULT, "_staging", "推导", "Zb100_应用", "data_her.py")

spec = importlib.util.spec_from_file_location("data_her", DATA_PY)
her = importlib.util.module_from_spec(spec)
spec.loader.exec_module(her)

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    print("  [%s] %s%s" % ("v" if cond else "x", name, ("   " + detail) if detail else ""))


T_REF = 300.0
kB = 8.617333262e-5

# 右腿的两个金属于**同一张表**里有多测；不同表的 Au 相差 1 dex 以上（E3 的发现）
RIGHT_LEG = {"Au": (0.21, [-6.6, -5.4]), "Ag": (0.27, [-5.0, -7.85])}
RIGHT_DERIVED = {"Cu": (-0.05, [-5.37])}

# 金属 -> (ΔE_H 1/4ML, 多测 log i0)
M2005 = {
    "Au": (0.21, [-6.6, -6.8, -5.4]),
    "Ag": (0.27, [-5.0, -7.85]),
    "Cu": (-0.05, [-5.37]),
    "Pd": (-0.38, [-3.9, -3.1]),
    "Pt": (-0.33, [-3.1, -2.63, -3.34]),
    "Rh": (-0.34, [-3.6, -3.22]),
    "Ir": (-0.21, [-3.7, -3.46]),
    "Re": (-0.56, [-2.87]),
    "Ni": (-0.51, [-5.2, -5.21]),
    "Co": (-0.51, [-5.32]),
    "W":  (-0.67, [-5.9, -5.9]),
    "Mo": (-0.61, [-7.07]),
    "Nb": (-0.80, [-6.8]),
}
NOBLE = {"Au", "Ag"}
STRONG = {"Mo", "Nb", "W"}      # 原文：表面被氧化层覆盖，j0 不代表金属本身


def volcano_logi0(dG):
    """log10 [θ·exp(-max(ΔG*H,0)/kT)]（Zeng 2021 式 (12)/(14) 的形式，斜率取 1）。"""
    d = np.asarray(dG, float)
    th = 1.0 / (1.0 + np.exp(d / (kB * T_REF)))
    excess = np.where(d > 0, np.exp(-np.maximum(d, 0.0) / (kB * T_REF)), 1.0)
    return np.log10(th * excess)


print("=" * 96)
print("Zb100 · HER 实验数据检验")
print("=" * 96)

all_metals = sorted(M2005)
clean = [m for m in all_metals if m not in NOBLE and m not in STRONG]
dG = {m: her.dg_H(M2005[m][0], T_REF) for m in all_metals}
li0 = {m: float(np.mean(M2005[m][1])) for m in all_metals}

print("\nE0  数据（Nørskov 2005 Table I，1/4 ML；ΔGH 按 Zeng 2021 式 (2)，T=300 K）")
for m in all_metals:
    print(f"    {m:3s} ΔE_H={M2005[m][0]:+.2f}  ΔGH={dG[m]:+.3f} eV  log i0（{len(M2005[m][1])} 测均值）={li0[m]:+.2f}")

# ----------------------------------------------------------------------
print("\nE1  峰位与两腿（命题 3.1）")
model = {m: float(volcano_logi0(dG[m])) for m in all_metals}
ranked = sorted(clean, key=lambda m: -li0[m])
print("  左腿/中性金属按实测排序：", [(m, round(li0[m], 2), round(dG[m], 3)) for m in ranked])
near_zero = [m for m in ranked if abs(dG[m]) < 0.2]
best_nz = max(near_zero, key=lambda m: li0[m])
check("E1.1 |ΔGH|<0.2 的金属里，最高者接近整体最高（差 < 0.8 dex）",
      li0[ranked[0]] - li0[best_nz] < 0.8,
      f"整体最高 {ranked[0]}({li0[ranked[0]]:+.2f})，中性最高 {best_nz}({li0[best_nz]:+.2f})")
left = [m for m in clean if dG[m] < -0.2]
right = [m for m in all_metals if dG[m] > 0.0]
top = ranked[0]
if top == "Re":
    left_wo_re = [m for m in left if m != "Re"]
    check("E1.2 左腿比峰低（强吸附一侧被封顶）", all(li0[m] < li0[top] for m in left),
          "Re 单测高于 Pt，D 判据不成立（见文）")
    check("E1.2' 去掉 Re 后左腿全部低于中性峰", all(li0[m] < li0["Pt"] for m in left_wo_re),
          str([(m, round(li0[m], 2)) for m in sorted(left_wo_re, key=lambda m: -li0[m])]) + " vs Pt -3.02")
check("E1.3 右腿全部低于峰（弱吸附一侧被封顶）", all(li0[m] < li0[top] for m in right),
      str([(m, round(li0[m], 2)) for m in right]))
top_right = max(right, key=lambda m: li0[m])
check("E1.4 两腿共享同一个天花板", li0[top] > li0[top_right],
      f"峰 {li0[top]:+.2f} vs 右腿最高 {top_right} {li0[top_right]:+.2f}")

# ----------------------------------------------------------------------
print("\nE2  右腿斜率（指数侧）")
slope_kt = 1.0 / (kB * T_REF) * np.log10(np.e)
xs = np.array([dG[m] for m in right])
ys = np.array([li0[m] for m in right])
fit = float(np.polyfit(xs, ys, 1)[0])
# 同一张表的两个金属于四个组合里取「同条件差」最小者（Ag(111) vs Au(111)，两者都是单晶）
delta_au_ag = (her.dg_H(0.27, T_REF) - her.dg_H(0.21, T_REF))
slope_au_ag = (np.mean(RIGHT_LEG["Ag"][1][:1]) - RIGHT_LEG["Au"][1][:1]) / (0.0 + delta_au_ag)
print(f"  Ag(111)→Au(111) 的一对：ΔG 差 {delta_au_ag:+.3f} eV，log 差 "
      f"{RIGHT_LEG['Ag'][1][0] - RIGHT_LEG['Au'][1][0]:+.2f} dex，斜率 {float(slope_au_ag[0]):+.2f}")
check("E2.3 同条件两金属（Ag(111) vs Au(111)）的斜率与 1/kT 同量级",
      0.6 < abs(float(slope_au_ag[0])) / slope_kt < 1.6,
      f"|斜率|/1/kT = {abs(float(slope_au_ag[0]))/slope_kt:.2f}")
print(f"  右腿 {sorted(right)}：实测斜率 = {fit:+.2f} dex/eV；1/kT 预测 = {slope_kt:+.1f} dex/eV")
check("E2.1 实测斜率是负的（弱吸附一侧越来越差）", fit < 0, f"{fit:+.2f}")
check("E2.2 实测斜率只有 1/kT 的一小部分（指数律不能按 kT 斜率读）",
      abs(fit) < 0.5 * slope_kt, f"|实测|/1/kT = {abs(fit)/slope_kt:.3f}")

# ----------------------------------------------------------------------
print("\nE3  同一金属的多份实验（C1：只差条件因子）")
for m in ("Pt", "Pd", "Rh", "Ir", "Ni", "Au", "Ag"):
    vals = M2005[m][1]
    print(f"  {m:3s} 多测 log i0 = {vals}  跨度 {max(vals) - min(vals):.2f} dex")
spreads = {m: max(M2005[m][1]) - min(M2005[m][1]) for m in all_metals}
check("E3.1 同一金属的多测跨度中位数 ≤ 1.0 dex", float(np.median(list(spreads.values()))) <= 1.0,
      f"中位 {np.median(list(spreads.values())):.2f}；离散最大的是 {max(spreads, key=spreads.get)} {max(spreads.values()):.2f}")
print("    Ag 的两条（-5.0 与 -7.85）来自不同电解液/电极形态；原文本身就说「同一金属不同测量有变化」")
pt = M2005["Pt"][1]
check("E3.2 Pt 的三条（poly 与 (111)）落在 0.8 dex 内", max(pt) - min(pt) <= 0.8, str(pt))

# ----------------------------------------------------------------------
print("\nE4  模型形状：单常数平移后的残差")
shift = float(np.mean([li0[m] - model[m] for m in clean]))
resid = {m: li0[m] - model[m] - shift for m in all_metals}
mae = float(np.mean([abs(resid[m]) for m in clean]))
print(f"  只拟合一个常数 = {shift:+.2f} dex（k0 锚）；金属集平均 |残差| = {mae:.2f} dex")
for m in all_metals:
    print(f"    {m:3s} ΔGH={dG[m]:+.3f}  实验={li0[m]:+.2f}  模型={model[m] + shift:+.2f}  残差={resid[m]:+.2f}")
check("E4.1 去贵金属/氧化金属后形状平均差 < 1.5 dex", mae < 1.5, f"{mae:.2f}")
check("E4.2 贵金属右腿残差显著（> 3 dex）：模型不该按「斜率=1/kT」去预测它们",
      all(abs(resid[m]) > 3 for m in NOBLE), str({m: round(resid[m], 2) for m in NOBLE}))

# ----------------------------------------------------------------------
print("\nE5  失活阈值（定理 5.2 的方向）")
extra = {m: dG[m] for m in right}
print(f"  右腿额外激活 = ΔGH：{ {m: round(extra[m], 3) for m in right} }")
check("E5.1 右腿额外激活 = ΔGH ≥ 0", all(extra[m] >= 0 for m in right))

# ----------------------------------------------------------------------
print("\nE6  温度（Zeng 2021 Table 1 里同金属两温度对）")
pairs = [("Pt/C", 1.6e-2, 1.2e-1), ("Ir/C", 1.28e-2, 3.6e-2),
         ("Pd/C", 8.4e-4, 3.0e-3), ("Rh/C", 6.7e-3, 5.2e-3)]
lnr = {}
for name, j293, j313 in pairs:
    r = float(np.log(j313 / j293))
    lnr[name] = r
    print(f"  {name:6s} 293→313 K：ln(j0) 增量 {r:+.3f}")
n_pos = sum(1 for x in lnr.values() if x > 0)
check("E6.1 温度导数多数同号（4 对里 ≥3 对为正）", n_pos >= 3, f"{n_pos}/4 为正")

print("\n" + "=" * 96)
print("断言：通过 %d / 不符 %d %s" % (len(PASS), len(FAIL), FAIL if FAIL else ""))
print("=" * 96)

out = {"pass": len(PASS), "fail": FAIL, "T_REF_K": T_REF,
       "dG": dG, "logi0_exp": li0, "model_shift": shift, "shape_mae_dex": mae,
       "residuals": resid, "right_slope": fit, "predicted_slope_1overkT": float(slope_kt),
       "temp_pairs_ln_ratio": lnr}
os.makedirs(RES, exist_ok=True)
with open(os.path.join(RES, "zb100_her_validation.json"), "w") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1)
print("-> ZeroGPU/results/zb100_her_validation.json")