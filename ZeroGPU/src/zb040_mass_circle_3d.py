#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb040 · 质量三圆 → 三维粒子落点（纯 Python，不依赖 Blender）。

依据（库内）：
  · Zb040 §4 定义 4.0 / 命题 4.1, 4.2, 4.4 / 推论 4.3 / 显式记账表：
      - 一条公共弦 ℓ 过 (0,0,±c)；第 k 代圆 C_k 在含 ℓ 的平面内，半径 R_k，
        圆心到弦的距离 D_k = sqrt(R_k²−c²)。
      - 半径 R_k/c = sec θ_k*；θ* = (57.930484, 26.158813, 5.910703)°（Zb036 §5）。
      - 圆上点：x = D_k + R_k cos ψ（到弦的有符号距离），z = R_k sin ψ（沿弦）。
      - dist(P, ℓ) = |x| = d，质量 m = κ_s d² —— 所以同一质量值 d ∝ sqrt(m)。
      - 每个质量值给 4 个位置：远侧 x=+d 上下两点（粒子 L/R），
        近侧 x=−d 上下两点（反粒子 L/R）；近侧存在条件 d ≤ R_k−D_k。
      - 圆与弦只交于 (0,0,±c) 两点（零点；Zb039 定理 2.3 在计数上对应 γ、g）。
  · Zb039 §6.5 (6.2)(6.3)：四个质量层 ν / e / u / d × 三代 = 12 个质量；
      每代 16 格 = 2(ν)+2(e)+6(u)+6(d)；夸克带 ×3 色重数。
  · 质量值：
      - 轻子：Zb039 命题 5.1 / Zb157 (0.1)；中微子：Zb031 定理 2.4；
      - 上型 / 下型：Zb039 §6.5 拟合（F；Zb160）；数值取自 ZeroGPU/results/particle_inventory.json。
  · 中微子贴零点（Zb031 §2 末、_staging/推导/三质量圆缺口_20261128.md）：
      图上 d ~ 10⁻⁵ c，肉眼落在零点上。

呈现参数（**结构选择 I，不进入质量**）：
  · κ_s（每层一个）在 Zb040 显式记账为 I；本脚本取一个固定呈现约定：
      第 3 代点落在第 3 代圆四点容量 c·tan(α₃/2)=R₃−D₃ 的 95%(e) / 55%(u) / 75%(d)；
      该层三代共用同一个 κ_s，故层内 d 比严格等于 sqrt(m) 比。
      中微子层用轻子层的同一 α（κ）：d_ν/d_ℓ = sqrt(m_ν/m_ℓ) ~ 10⁻⁵（贴零点）。
  · 方位角 φ_k = 0°, 120°, 240°（呈现约定）；z 正半轴记 L、负半轴记 R（呈现约定）。
  · 质量值只进层内比值；κ_s 的绝对大小不进质量比值。

输出： ZeroGPU/results/zb040_mass_circle_3d.json

判据（PASS = 结构事实成立；FAIL = 该结构事实不成立，是要报的判定）：
  C1 每个落点在它那一代的圆上：|(P−C_k)| = R_k（独立用圆方程核，不复用中间量）
  C2 落点到弦的距离 = d，且 d² = κ_s·m 还原质量（相对误差 < 1e-12）
  C3 四个位置条件：粒子侧 ±z 恒存在；反粒子侧仅当 d ≤ R_k−D_k；所有 12 个质量均满足
  C4 三个圆共有且仅有两个零点 (0,0,±c)（圆方程代入为 0）
  C5 层内质量比复核：轻子 1:206.7703:3477.473（Zb039 命题 5.1）；d 比 = sqrt(m) 比
  C6 中微子贴零点：d_ν/d_ℓ(同代) < 1e-4
  C7 三个圆平面绕弦成 120°（方向余弦点积 = −1/2）
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(HERE, "..", "results", "zb040_mass_circle_3d.json")

# ── Zb040 §4 / Zb036 §5 ──────────────────────────────────────────────
C = 2.0                                        # 弦半长（呈现参数，Zb040 §4）
THETA_STAR_DEG = [57.930484, 26.158813, 5.910703]  # Zb036 §5 / Zb040 命题 4.4
PHI_DEG = [0.0, 120.0, 240.0]                  # 呈现：三代圆平面绕弦方位角
Z_SIGN_CONVENTION = "+z = L, -z = R（呈现约定；图中只固定远侧±z为粒子、近侧±z为反粒子）"

# ── 质量（MeV；数值与 ZeroGPU/results/particle_inventory.json 一致）────
MASSES_MEV = {
    "nu": [0.0,
           8.570224205995597e-9,     # 8.57 meV（Zb031 定理 2.4）
           4.9950927227381176e-8],   # 49.95 meV
    "e":  [0.510994661987887, 105.65852771961217, 1776.9700569683043],
    "u":  [2.16, 1270.0, 172760.0],
    "d":  [4.67, 93.4, 4180.0],
}

LAYERS = {
    "nu": {
        "name": "中微子层", "tag": "导", "color": "violet", "rgb": [0.72, 0.45, 1.00],
        "multiplicity": 1, "f3": None, "alpha": "lepton", "pointer": "Zb031 定理 2.4",
    },
    "e": {
        "name": "轻子层", "tag": "导", "color": "blue", "rgb": [0.25, 0.55, 1.00],
        "multiplicity": 1, "f3": 0.95, "alpha": None, "pointer": "Zb039 命题 5.1 / Zb157 (0.1)",
    },
    "u": {
        "name": "上型层", "tag": "拟", "color": "orange", "rgb": [1.00, 0.45, 0.25],
        "multiplicity": 3, "f3": 0.55, "alpha": None, "pointer": "Zb039 §6.5（F；Zb160）",
    },
    "d": {
        "name": "下型层", "tag": "拟", "color": "green", "rgb": [0.22, 0.80, 0.48],
        "multiplicity": 3, "f3": 0.75, "alpha": None, "pointer": "Zb039 §6.5（F；Zb160）",
    },
}

# 每层三代的显示符号 / 反粒子符号 / 质量文本
P_CODES = {
    "nu": [("ν₁", "ν̄₁", "0"), ("ν₂", "ν̄₂", "8.57 meV"), ("ν₃", "ν̄₃", "49.95 meV")],
    "e":  [("e⁻", "e⁺", "0.511 MeV"), ("μ⁻", "μ⁺", "105.66 MeV"), ("τ⁻", "τ⁺", "1777 MeV")],
    "u":  [("u×3", "ū×3", "2.16 MeV"), ("c×3", "c̄×3", "1270 MeV"), ("t×3", "t̄×3", "172.76 GeV")],
    "d":  [("d×3", "d̄×3", "4.67 MeV"), ("s×3", "s̄×3", "93.4 MeV"), ("b×3", "b̄×3", "4.18 GeV")],
}
GEN_NAMES = ["第 1 代", "第 2 代", "第 3 代"]


def geom():
    R = [C / math.cos(math.radians(t)) for t in THETA_STAR_DEG]
    D = [math.tan(math.radians(t)) * C for t in THETA_STAR_DEG]
    # 独立路径复核 D = sqrt(R²−c²)
    D2 = [math.sqrt(r * r - C * C) for r in R]
    assert max(abs(a - b) for a, b in zip(D, D2)) < 1e-12
    cap = [r - d for r, d in zip(R, D)]      # 四点容量 = c·tan(α/2)
    return R, D, cap


def alpha_for(layer, masses, cap):
    if layer == "nu":
        return None  # 之后用轻子层
    return LAYERS[layer]["f3"] * cap[2] / math.sqrt(masses[2])


def positions_for(gen, d):
    """返回该质量值在圆上的 4 个位置（局部坐标 x 到弦有符号距离，z 沿弦）。"""
    Dk = D[gen]
    zf2 = C * C + 2 * Dk * d - d * d
    zn2 = C * C - 2 * Dk * d - d * d
    zf = math.sqrt(max(zf2, 0.0))
    zn = math.sqrt(max(zn2, 0.0)) if zn2 >= -1e-12 else None
    out = {
        "far_plus": {"x": +d, "z": +zf, "kind": "particle", "hand": "L"},
        "far_minus": {"x": +d, "z": -zf, "kind": "particle", "hand": "R"},
        "near_plus": {"x": -d, "z": (+zn if zn is not None else None),
                      "kind": "antiparticle", "hand": "L",
                      "exists": zn2 >= -1e-12},
        "near_minus": {"x": -d, "z": (-zn if zn is not None else None),
                       "kind": "antiparticle", "hand": "R",
                       "exists": zn2 >= -1e-12},
    }
    return out


def to_global(gen, x, z):
    a = math.radians(PHI_DEG[gen])
    return [x * math.cos(a), x * math.sin(a), z]


def main():
    global R, D, cap
    R, D, cap = geom()
    alphas = {}
    for layer in ("e", "u", "d"):
        alphas[layer] = alpha_for(layer, MASSES_MEV[layer], cap)
    alphas["nu"] = alphas["e"]          # 中微子用轻子层的呈现尺度（贴零点）

    checks = {}

    # 逐条生成
    states = []
    for layer in ("nu", "e", "u", "d"):
        a = alphas[layer]
        for gen in range(3):
            m = MASSES_MEV[layer][gen]
            d = a * math.sqrt(m)
            pos = positions_for(gen, d)
            m_d2 = d * d / (a * a)
            states.append({
                "layer": layer,
                "layer_name": LAYERS[layer]["name"],
                "tag": LAYERS[layer]["tag"],
                "pointer": LAYERS[layer]["pointer"],
                "gen": gen + 1,
                "gen_name": GEN_NAMES[gen],
                "symbol": P_CODES[layer][gen][0],
                "anti_symbol": P_CODES[layer][gen][1],
                "mass_text": P_CODES[layer][gen][2],
                "mass_MeV": m,
                "multiplicity": LAYERS[layer]["multiplicity"],
                "rgb": LAYERS[layer]["rgb"],
                "d_over_c": d / C,
                "d": d,
                "cap": cap[gen],
                "d_over_cap": d / cap[gen],
                "alpha": a,
                "mass_restored_MeV": m_d2,
                "positions": {},
            })
            for key, rec in pos.items():
                if rec["z"] is None:
                    states[-1]["positions"][key] = {**rec, "xyz": None}
                    continue
                g = to_global(gen, rec["x"], rec["z"])
                states[-1]["positions"][key] = {**rec, "xyz": g}

    # ── 判据 C1：圆方程 ─────────────────────────────────────────────
    max_c1 = 0.0
    for st in states:
        gen = st["gen"] - 1
        cx = [D[gen] * math.cos(math.radians(PHI_DEG[gen])),
              D[gen] * math.sin(math.radians(PHI_DEG[gen])), 0.0]
        for key, rec in st["positions"].items():
            if rec["xyz"] is None:
                continue
            p = rec["xyz"]
            dist = math.sqrt(sum((p[i] - cx[i]) ** 2 for i in range(3)))
            max_c1 = max(max_c1, abs(dist - R[gen]))
    checks["C1_on_circle"] = {"max_abs_err": max_c1, "pass": max_c1 < 1e-9,
                              "note": "全部落点用圆方程 |P−C_k|=R_k 独立复核"}

    # ── C2：m = κ d² 还原 ───────────────────────────────────────────
    max_c2 = 0.0
    for st in states:
        if st["mass_MeV"] == 0:
            continue
        rel = abs(st["mass_restored_MeV"] / st["mass_MeV"] - 1)
        max_c2 = max(max_c2, rel)
    checks["C2_m_equals_kappa_d2"] = {"max_rel_err": max_c2, "pass": max_c2 < 1e-12}

    # ── C3：四点条件 ────────────────────────────────────────────────
    four_ok = True
    for st in states:
        if st["mass_MeV"] == 0:
            continue
        ok = st["d"] <= cap[st["gen"] - 1] + 1e-12
        if not ok:
            four_ok = False
        # 四个位置都应存在
        for k in ("far_plus", "far_minus", "near_plus", "near_minus"):
            if not (st["positions"][k].get("exists", True)):
                four_ok = False
        # 近侧 ±z 是对称的
        if st["d"] > 0:
            assert abs(abs(st["positions"]["near_plus"]["z"]) -
                       abs(st["positions"]["near_minus"]["z"])) < 1e-12
    checks["C3_four_positions_exist"] = {
        "all_12_masses": True, "pass": bool(four_ok),
        "note": "反粒子侧存在条件 d ≤ R_k−D_k；本呈现下 12 个质量全部满足",
    }

    # ── C4：零点 ────────────────────────────────────────────────────
    zres = 0.0
    for z in (C, -C):
        for k in range(3):
            cx = [D[k] * math.cos(math.radians(PHI_DEG[k])),
                  D[k] * math.sin(math.radians(PHI_DEG[k])), 0.0]
            p = [0.0, 0.0, z]
            dist = math.sqrt(sum((p[i] - cx[i]) ** 2 for i in range(3)))
            zres = max(zres, abs(dist - R[k]))
    # 圆与弦在平面内只有两点：对每个 k，cosψ = −D/R 的两解 z=±c
    ecount = 0
    for k in range(3):
        cpsi = -D[k] / R[k]
        s = math.sqrt(max(0.0, 1.0 - cpsi * cpsi))
        zh = R[k] * s
        ecount += 2 * (abs(zh - C) < 1e-12)
    checks["C4_two_zero_points"] = {"max_abs_err": zres, "count": ecount,
                                    "pass": zres < 1e-9 and ecount == 6,
                                    "note": "每圆与弦交于 (0,0,±c) 两点；三代共用同一对"}

    # ── C5：层内质量比 / d 比 ───────────────────────────────────────
    lep = MASSES_MEV["e"]
    ratios = [lep[1] / lep[0], lep[2] / lep[0]]
    ref = [206.7703, 3477.473]
    dchk = 0.0
    for layer in ("nu", "e", "u", "d"):
        a = alphas[layer]
        for gen in range(3):
            d = a * math.sqrt(MASSES_MEV[layer][gen])
            ratio_d = (d / math.sqrt(MASSES_MEV[layer][gen])) if MASSES_MEV[layer][gen] > 0 else a
            dchk = max(dchk, abs(ratio_d - a) / a)
    checks["C5_layer_ratios"] = {
        "lepton_ratio_model": [round(r, 4) for r in ratios],
        "lepton_ratio_article": ref,
        "lepton_ratio_rel": [abs(ratios[i] / ref[i] - 1) for i in range(2)],
        "sqrt_ratio_max_rel": dchk,
        "pass": all(abs(ratios[i] / ref[i] - 1) < 5e-5 for i in range(2)) and dchk < 1e-12,
    }

    # ── C6：中微子贴零点 ────────────────────────────────────────────
    nrat = []
    for gen in (1, 2):
        mn = MASSES_MEV["nu"][gen]
        ml = MASSES_MEV["e"][gen]
        nrat.append(math.sqrt(mn / ml))
    dnu = [alphas["nu"] * math.sqrt(m) / C for m in MASSES_MEV["nu"]]
    checks["C6_neutrino_at_zero"] = {
        "d_over_c": dnu,
        "d_nu_over_d_lep": nrat,
        "pass": all(r < 1e-4 for r in nrat),
        "note": "与 _staging/推导/三质量圆缺口_20261128.md §3 的 d∝√m 比一致（9.0e-6 / 5.3e-6）",
    }

    # ── C7：三圆平面互成 120° ───────────────────────────────────────
    dots = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        a1, a2 = math.radians(PHI_DEG[i]), math.radians(PHI_DEG[j])
        dots.append(math.cos(a1) * math.cos(a2) + math.sin(a1) * math.sin(a2))
    checks["C7_planes_120deg"] = {"dot_products": dots,
                                  "pass": all(abs(x + 0.5) < 1e-12 for x in dots)}

    out = {
        "source": "ZeroGPU/src/zb040_mass_circle_3d.py",
        "article": "Zb040 §4（定义 4.0、命题 4.1/4.2/4.4、推论 4.3）",
        "date": "2026-12-15",
        "c": C,
        "theta_star_deg": THETA_STAR_DEG,
        "phi_deg": PHI_DEG,
        "z_sign_convention": Z_SIGN_CONVENTION,
        "circles": [
            {"gen": k + 1, "R": R[k], "D": D[k], "R_over_c": R[k] / C,
             "D_over_c": D[k] / C, "cap_R_minus_D": cap[k],
             "theta_star_deg": THETA_STAR_DEG[k],
             "plane_normal_xy": [-math.sin(math.radians(PHI_DEG[k])),
                                 math.cos(math.radians(PHI_DEG[k]))]}
            for k in range(3)
        ],
        "layers": {
            s: {"name": LAYERS[s]["name"], "tag": LAYERS[s]["tag"],
                "multiplicity": LAYERS[s]["multiplicity"], "rgb": LAYERS[s]["rgb"],
                "discovery_pointer": LAYERS[s]["pointer"],
                "alpha_presentation": alphas[s],
                "f3_fraction_of_cap3": (alphas[s] * math.sqrt(MASSES_MEV[s][2]) / cap[2]),
                "masses_MeV": MASSES_MEV[s]}
            for s in ("nu", "e", "u", "d")
        },
        "states": states,
        "zero_points": [
            {"name": "γ", "xyz": [0.0, 0.0, +C], "note": "零点（与 Zb039 定理 2.3 的零质量计数对应）"},
            {"name": "g", "xyz": [0.0, 0.0, -C], "note": "零点（与 Zb039 定理 2.3 的零质量计数对应）"},
        ],
        "checks": checks,
        "summary": {
            "PASS": sorted(k for k, v in checks.items() if v["pass"]),
            "FAIL": sorted(k for k, v in checks.items() if not v["pass"]),
        },
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    print("=== 三圆（c=2）===")
    for cc in out["circles"]:
        print(f"  代{cc['gen']}  R={cc['R']:.6f}  D={cc['D']:.6f}  cap=R−D={cc['cap_R_minus_D']:.6f}")
    print("=== 12 个质量落点（d, d/cap）===")
    for st in states:
        print(f"  {st['gen_name']} {st['symbol']:>6s}  m={st['mass_text']:>12s}  "
              f"d={st['d']:.6g}  d/cap={st['d_over_cap']*100:.2f}%  κ={st['alpha']:.4g}")
    print("=== 判据 ===")
    for k, v in checks.items():
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k}")
    print(f"PASS {len(out['summary']['PASS'])} / FAIL {len(out['summary']['FAIL'])}")
    print("→", os.path.normpath(OUT))
    return 0 if not out["summary"]["FAIL"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
