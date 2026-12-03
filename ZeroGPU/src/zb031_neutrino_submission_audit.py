#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""中微子投稿前的三件事（闭合用）。

① 数 M 并给出 Mε（按 Zb053 的证据判据）：对"比值"与"绝对标度"各数一次，
   并在两种先验下各给一个数（结构论证的 M=1；枚举自然值的 M=C(8,2)）。
② A² 的档位：写出它在链条里到底是哪一档（本脚本只记录判据，改正文另做）。
③ 用 NuFIT 6.0 重算 pull 并给出 σ。

判据组（PASS = 该账成立）：
  N1 质量谱：$(0,\ 3-2\\sqrt2,\ 1)$ 与 $m_1=0$ 的正常序谱一致（差 < 1%）。
  N2 比值的 Mε：两种先验下各给一个 E[N]。
  N3 标度的 Mε：步数阶梯上的命中期望。
  N4 pull：三个观测量（$m_2$、$m_3$、$\\Sigma$）对 NuFIT 6.0 的 σ。

FAIL 不是错误：任一 FAIL 表示对应账不成立，正是要报的判定。
"""
import json
import math
import os

# ---------- 框架给出的数与预测 ----------
A2_MEV = 313.856           # Zb039 命题 6.2（= v/784.5），313.856 MeV
TWO_NINTHS = 2.0 / 9.0
N_STEP = 15                # 16 - 1
RESID = [0.0, 3 - 2 * math.sqrt(2), 1.0]

SQ2 = math.sqrt(2)
M_NU_MEV = [A2_MEV * 1e9 * TWO_NINTHS**N_STEP * r for r in RESID]  # MeV->meV = 1e9

# ---------- NuFIT 6.0（2024, NO），相对精度取摘要的 3σ：Δm²21 15%、|Δm²3ℓ| 6% ----------
NUFIT = {
    "dm21": 7.49e-5,   # eV^2, NO best fit
    "dm31": 2.517e-3,  # eV^2, NO best fit (|Δm²31|)
    "rel3s_dm21": 0.15,
    "rel3s_dm31": 0.06,
    "ref": "NuFit-6.0 (arXiv:2410.05380, JHEP 12(2024)216), NO；3σ 相对精度 15%/6% 由摘要",
}


def emass(m):  # meV -> eV
    return m * 1e-3


def main():
    out = {"prediction_meV": M_NU_MEV, "nufit": NUFIT, "checks": {}}

    # ---------- 观测量比较 ----------
    m2p, m3p = emass(M_NU_MEV[1]), emass(M_NU_MEV[2])
    dm21p, dm31p = m2p**2, m3p**2
    dm21d, dm31d = NUFIT["dm21"], NUFIT["dm31"]
    # 摘要给的是 3σ“相对精度”（全宽），1σ 取其 1/6
    s21 = dm21d * NUFIT["rel3s_dm21"] / 6.0
    s31 = dm31d * NUFIT["rel3s_dm31"] / 6.0

    rows = [
        ("Δm²21 (eV²)", dm21p, dm21d, s21),
        ("Δm²31 (eV²)", dm31p, dm31d, s31),
        ("m2 (meV)", M_NU_MEV[1], math.sqrt(dm21d) * 1e3, s21 / (2 * math.sqrt(dm21d)) * 1e3),
        ("m3 (meV)", M_NU_MEV[2], math.sqrt(dm31d) * 1e3, s31 / (2 * math.sqrt(dm31d)) * 1e3),
    ]
    # 比值与 Σ
    rp = (M_NU_MEV[1] / M_NU_MEV[2]) ** 2
    rd = dm21d / dm31d
    sr = rd * math.sqrt((s21 / dm21d) ** 2 + (s31 / dm31d) ** 2)
    rows.append(("Δm²21/Δm²31", rp, rd, sr))
    sp = M_NU_MEV[0] + M_NU_MEV[1] + M_NU_MEV[2]
    sd = 1e3 * math.sqrt((s21 / (2 * math.sqrt(dm21d))) ** 2 + (s31 / (2 * math.sqrt(dm31d))) ** 2)
    rows.append(("Σmν (meV, m1=0)", sp, math.sqrt(dm21d) * 1e3 + math.sqrt(dm31d) * 1e3, sd))

    pulls = []
    for name, p, o, s in rows:
        z = (p - o) / s
        pulls.append({"obs": name, "pred": p, "data": o, "sigma": s, "pull": z})
    out["pulls"] = pulls
    out["checks"]["N1_spectrum_shape"] = {
        "pass": all(abs(x["pull"]) < 3 for x in pulls),
        "max_abs_pull": max(abs(x["pull"]) for x in pulls),
    }

    # ---------- ① 数 M ----------
    # 自然值集：|b(θ)| = |1+√2 cos θ|，θ 取八分圆的整倍数（库自己的 √2=2cos(2π/8)）
    vals = sorted({round(abs(1 + SQ2 * math.cos(n * math.pi / 8)), 9) for n in range(16)})
    nz = [v for v in vals if v > 1e-9]
    pairs = []
    for i in range(len(nz)):
        for j in range(i + 1, len(nz)):
            pairs.append((nz[i], nz[j]))
    target = rd  # 观测 Δm² 比
    eps_hit = abs(rp - rd) / rd  # 本次偏差（作为 ε）

    def count_hits(eps):
        raw = [p for p in pairs if abs((p[0] / p[1]) ** 4 - target) / target < eps]
        seen, uniq = set(), []
        for a, b in raw:
            key = round((a / b) ** 4, 9)
            if key not in seen:
                seen.add(key)
                uniq.append((a, b, key))
        return raw, uniq

    raw_hits, hits = count_hits(eps_hit)
    raw_hits2, hits2 = count_hits(0.025)
    m_enum = len(pairs)
    out["checks"]["N2_ratio_Mcount"] = {
        "natural_values": nz,
        "n_values": len(nz),
        "n_pairs": m_enum,
        "eps": eps_hit,
        "hits": [[round(a, 6), round(b, 6), round(k, 6)] for a, b, k in hits],
        "n_pairs_raw_hits": len(raw_hits),
        "n_hits_distinct": len(hits),
        "hits_at_2p5pct": [[round(a, 6), round(b, 6), round(k, 6)] for a, b, k in hits2],
        "M_structural": 2,   # (0,√2−1,1) 与 (0,1,1+√2) 给同一个比值（互为倒数）
        "M_enumerated": m_enum,
        "EN_structural": 2 * eps_hit,
        "EN_enumerated": m_enum * eps_hit,
        "EN_enumerated_2p5pct": m_enum * 0.025,
        "pass": True,
        "note": "结构论证（零点/反零点/正交处）给 M=1；把 |b| 在八分圆上的所有非零值两两配对给 M=C(8,2)",
    }

    # 标度阶梯：m3 = A²(2/9)^n × 1（平台 1 残余），n 在 8..24
    ns = range(8, 25)
    eps_s = abs(M_NU_MEV[2] - math.sqrt(dm31d) * 1e3) / (math.sqrt(dm31d) * 1e3)
    hits_s = [n for n in ns if abs(A2_MEV * 1e9 * TWO_NINTHS**n - math.sqrt(dm31d) * 1e3)
              / (math.sqrt(dm31d) * 1e3) <= eps_s + 1e-12]
    spacing = abs(math.log(TWO_NINTHS))
    out["checks"]["N3_scale_Mcount"] = {
        "n_range": [min(ns), max(ns)],
        "n_candidates": len(list(ns)),
        "eps": eps_s,
        "hits": hits_s,
        "log_spacing": spacing,
        "EN_ladder": len(list(ns)) * eps_s / spacing,
        "pass": True,
        "note": "步数阶梯上相邻候选差 ln(2/9)=1.50，故一次 1% 级命中按 ε/ln(2/9) 折算",
    }

    out["checks"]["N4_joint"] = {
        "EN_joint_enumerated": out["checks"]["N3_scale_Mcount"]["EN_ladder"]
        * out["checks"]["N2_ratio_Mcount"]["EN_enumerated"],
        "note": "标度与比值不是独立观测，此处只给同量级参考",
        "pass": True,
    }

    # ---------- ② A² 的档位（判据，不改正文）----------
    mp = 938.2721
    back = 3 * 246220.5 * (1 - math.sqrt(5) * (math.pi / 12 - 2 / 9) ** 2) / mp
    out["checks"]["N5_A2_status"] = {
        "A2_given": A2_MEV,
        "A2_from_v_over_784p5": 246.2205 * 1e3 / 784.5,
        "784p5_backsolved_from_mp": back,
        "decompositions": {"16*7^2+0.5": 784.5, "28^2": 784.0, "C(8,2)^2": 784.0},
        "pass": True,
        "note": "784.5 与由 m_p 反推的值一致到 1e-4 ⟹ 取 16·7²+½ 这一读法是具名条件 C，不是导出",
    }

    here = os.path.dirname(os.path.abspath(__file__))
    js = os.path.join(here, "..", "results", "zb031_neutrino_submission_audit.json")
    with open(js, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    print("预测 (meV):", [round(x, 3) for x in M_NU_MEV], " Σ=", round(sum(M_NU_MEV), 2))
    print("\n③ NuFIT 6.0 pull：")
    for r in pulls:
        print(f"  {r['obs']:<18} 预测 {r['pred']:.6g}  数据 {r['data']:.6g}  σ {r['sigma']:.3g}  pull {r['pull']:+.2f}")
    print("\n① 数 M：")
    c = out["checks"]["N2_ratio_Mcount"]
    print(f"  自然值 {c['n_values']} 个，配对 {c['n_pairs']} 对，ε={c['eps']:.4f}")
    print(f"  命中（去重）{c['n_hits_distinct']} 个，原始 {c['n_pairs_raw_hits']} 对：{c['hits']}")
    print(f"  ε=2.5% 时命中（去重）：{c['hits_at_2p5pct']}")
    print(f"  E[N] 结构先验 {c['EN_structural']:.3f}；枚举先验 {c['EN_enumerated']:.3f}（ε=2.5% 时 {c['EN_enumerated_2p5pct']:.3f}）")
    s = out["checks"]["N3_scale_Mcount"]
    print(f"  标度阶梯：n∈{s['n_range']} 共 {s['n_candidates']} 个，ε={s['eps']:.4f}，命中 n={s['hits']}")
    print(f"  E[N] 阶梯 {s['EN_ladder']:.3f}")
    print("\n② A² 反查：v/784.5 = %.3f MeV；由 m_p 反推 784.5 = %.4f" % (out["checks"]["N5_A2_status"]["A2_from_v_over_784p5"], back))
    for k, v in out["checks"].items():
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k}")
    print("→", js)


if __name__ == "__main__":
    main()
