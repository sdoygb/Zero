#!/usr/bin/env python3
"""啃夸克层的四个数：A_s、θ_s0（上型／下型）。

背景（库内记账）：m_{s,k} = u_s A^2 M_s(θ_{s,0}+120°k)^2, M_s = 1 + A_s cos θ。
轻子层 A=√2、θ0=2π/3+2/9 由结构给；夸克两层的 (A_s, θ_s0) 是 Zb039 §6.5 表里的 F。
上型／下型各 3 个质量、3 个参数 ⟹ 拟合必过、无预言。本脚本要回答的是：
    拟合出来的这四个数，**能不能被结构确定**？

三问（分开报，不合成一个通过率）：
  Q1 这四个数现在**有多准**？—— 用 PDG 的误差带做 MC，看 A、θ 的 68%／95% 区间。
     若区间宽到几个百分点，任何"0.5% 级"的结构匹配都不可检验。
  Q2 **候选结构数**里有没有落在区间内的？—— 列库内已登记的代数数/角，算 z=(fit−cand)/σ。
  Q3 这种匹配**有信息吗**？—— 基数检验：在同样的质量箱里取随机质量、重做同样搜索，
     数"每次至少命中一个候选"的频率。频率高 ⟹ 匹配是候选表密度造成的，不是结构。

判据：Q1 的宽度是主判据；Q2 只报 z；Q3 给基数。本脚本不输出"找到了"这种结论，
      只在 Q3 基数 < 5% 且 Q2 有唯一 z<0.5 的候选时，才把那个候选写成"待检假设"。
"""
import json
import math
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "quark_layer_structure.json")

A2 = 246.2205 * 1000.0 / 784.5
RNG = random.Random(20261209)

# PDG(2022) MS-bar 质量与误差带（MeV）
MASSD = {
    "u": (2.16, 1.67, 2.65),      # 中心, 下, 上
    "d": (4.67, 4.50, 5.15),
    "s": (93.4, 90.0, 102.0),
    "c": (1270.0, 1250.0, 1290.0),
    "b": (4180.0, 4160.0, 4210.0),
    "t": (172760.0, 172460.0, 173060.0),
}

LAYERS = {"u": ["u", "c", "t"], "d": ["d", "s", "b"]}


def fit_layer(m):
    """解 (u_s, A_s, θ)：sqrt(m_k)=c(1+A cos(θ+120°k))，c=Σ√m/3。"""
    x = [math.sqrt(v) for v in m]
    c = sum(x) / 3
    y = [xi - c for xi in x]
    a = y[0]
    b = (y[2] - y[1]) / math.sqrt(3)
    amp = math.hypot(a, b)
    return {"u_s": c * c / A2, "A_s": amp / c, "theta_deg": math.degrees(math.atan2(b, a)) % 360.0}


def mc(layer, n=20000):
    """在误差带内均匀抽样，重拟合，给 A 与 θ 的分位。"""
    out = {"A_s": [], "theta_deg": [], "u_s": []}
    for _ in range(n):
        m = []
        for name in LAYERS[layer]:
            lo_c, lo, hi = MASSD[name]
            m.append(RNG.uniform(lo, hi))
        f = fit_layer(m)
        for k in out:
            out[k].append(f[k])
    q = {}
    for k, v in out.items():
        v.sort()
        q[k] = {"median": v[n // 2], "q16": v[int(0.16 * n)], "q84": v[int(0.84 * n)],
                "q025": v[int(0.025 * n)], "q975": v[int(0.975 * n)]}
    return q


def candidates_A():
    """库内／几何上已登记的振幅候选。"""
    c = {
        "√2 (轻子层)": math.sqrt(2),
        "√3": math.sqrt(3),
        "φ=(1+√5)/2": (1 + math.sqrt(5)) / 2,
        "3/2": 1.5, "5/3": 5 / 3, "7/4": 1.75, "2": 2.0,
        "2cos(π/5)": 2 * math.cos(math.pi / 5),
        "2cos(π/6)": 2 * math.cos(math.pi / 6),
        "2cos(π/7)": 2 * math.cos(math.pi / 7),
        "2cos(π/8)": 2 * math.cos(math.pi / 8),
        "2cos(π/9)": 2 * math.cos(math.pi / 9),
        "2/√3": 2 / math.sqrt(3),
        "√5": math.sqrt(5),
        "3−2√2": 3 - 2 * math.sqrt(2),
        "2+√3": 2 + math.sqrt(3),
        "4+3√2": 4 + 3 * math.sqrt(2),
    }
    return c


def candidates_theta():
    """相位（度）。2/9 rad = 12.7324°，是轻子层的偏移。"""
    d = 2 / 9 * 180 / math.pi
    c = {
        "120°+2/9": 120 + d,
        "120°+(2/9)/2": 120 + d / 2,
        "120°+(2/9)/3": 120 + d / 3,
        "120°+(2/9)/4": 120 + d / 4,
        "120°+2·(2/9)": 120 + 2 * d,
        "120°+3·(2/9)": 120 + 3 * d,
        "135°（零点）": 135.0,
        "120°+θ*₁": 120 + 57.930484,
        "120°+θ*₂": 120 + 26.158813,
        "120°+θ*₃": 120 + 5.910703,
        "120°+θ_κ": 120 + 2.2675,
        "120°−θ_κ": 120 - 2.2675,
        "180°": 180.0,
        "60°": 60.0,
    }
    return c


def fit_fixed_theta(m, theta_deg):
    """θ 固定时用最小二乘解 (c, A)，报三个质量的最大相对残差。
    含义：θ 的"结构值"若为真，每条层只剩 2 个参数对 3 个质量 ⟹ 有一个约束；
    但若结构值本来就取自拟合值附近，残差是二阶小量，不构成检验——这里只给数。"""
    x = [math.sqrt(v) for v in m]
    th = math.radians(theta_deg)
    base = [1.0] * 3
    cosv = [math.cos(th + 2 * math.pi * k / 3) for k in range(3)]
    # 解 min || x - c*base - d*cosv ||，其中 d = c*A
    M = [[sum(a * b for a, b in zip(base, base)), sum(a * b for a, b in zip(base, cosv))],
         [sum(a * b for a, b in zip(cosv, base)), sum(a * b for a, b in zip(cosv, cosv))]]
    rhs = [sum(a * b for a, b in zip(base, x)), sum(a * b for a, b in zip(cosv, x))]
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    c = (rhs[0] * M[1][1] - rhs[1] * M[0][1]) / det
    d = (M[0][0] * rhs[1] - M[1][0] * rhs[0]) / det
    model = [(c + d * cv) ** 2 for cv in cosv]
    return {"c": c, "A_s": d / c, "model_MeV": model,
            "residual_max_rel": max(abs(mm / m0 - 1) for mm, m0 in zip(model, m))}


def nearest(cands, val):
    best = min(cands.items(), key=lambda kv: abs(kv[1] - val))
    return best[0], best[1], abs(best[1] - val)


def base_rate_theta(cands, sigma_th, trials=5000, tol=1.0):
    """θ 的基数：不是扰动 PDG 质量（那还围着中心值转），而是**远箱随机质量**
    （log-uniform 1 MeV – 200 GeV）重拟合，数落在任一候选 tol·σ_θ 内的频率。"""
    hits = 0
    for _ in range(trials):
        m = [10 ** RNG.uniform(0, 5.3) for _ in range(3)]
        f = fit_layer(m)
        okT = any(abs(f["theta_deg"] - v) < tol * sigma_th for v in cands.values())
        hits += bool(okT)
    return hits / trials


def combo_scan(cands, tgt, rel=5e-3):
    """多重比较示范：候选两两做 +,−,×,÷，数有多少组合落在 tgt 的 rel 内。
    这不是发现，是量"随手造一个 0.5% 巧合有多便宜"。"""
    vals = list(cands.values())
    hits = []
    for i in range(len(vals)):
        for j in range(i + 1, len(vals)):
            a, b = vals[i], vals[j]
            for op, v in (("+", a + b), ("-", abs(a - b)), ("*", a * b), ("/", a / b if b else 0)):
                if v and abs(v / tgt - 1) < rel:
                    hits.append((cands and list(cands)[i], list(cands)[j], op, v))
    return len(hits), hits


def main():
    res = {"layers": {}, "checks": {}}
    for layer in ("u", "d"):
        central = [MASSD[n][0] for n in LAYERS[layer]]
        fit = fit_layer(central)
        q = mc(layer)
        sA = (q["A_s"]["q84"] - q["A_s"]["q16"]) / 2
        sTh = (q["theta_deg"]["q84"] - q["theta_deg"]["q16"]) / 2
        cA = candidates_A()
        cT = candidates_theta()
        th_struct = {"u": 120 + (2 / 9 * 180 / math.pi) / 3, "d": 120 + (2 / 9 * 180 / math.pi) / 2}[layer]
        fixed = fit_fixed_theta(central, th_struct)
        nA, vA, dA = nearest(cA, fit["A_s"])
        nT, vT, dT = nearest(cT, fit["theta_deg"])
        res["layers"][layer] = {
            "fit": fit, "mc": q, "sigma_A": sA, "sigma_theta": sTh,
            "nearest_A": {"name": nA, "value": vA, "gap": dA, "z": dA / sA},
            "nearest_theta": {"name": nT, "value": vT, "gap": dT, "z": dT / sTh},
            "n_candidates_A": len(cA), "n_candidates_theta": len(cT),
            "fixed_theta": {"theta_deg": th_struct, **fixed},
        }
        ncombo, hits = combo_scan(cA, fit["A_s"])
        res["checks"][layer] = {
            "base_rate_theta_1sigma_widebox": base_rate_theta(cT, sTh),
            "candidate_density_per_deg": len(cT) / 360.0,
            "combo_hits_within_0.5pct": ncombo,
            "combo_examples": hits[:5],
        }

    for layer, d in res["layers"].items():
        f = d["fit"]
        print(f"=== {layer} 型层 ===")
        print(f"  中心值：A_s={f['A_s']:.6f}  θ={f['theta_deg']:.4f}°  u_s={f['u_s']:.6f}")
        print(f"  MC 68%（PDG 误差带）：A_s∈[{d['mc']['A_s']['q16']:.4f},{d['mc']['A_s']['q84']:.4f}]  "
              f"θ∈[{d['mc']['theta_deg']['q16']:.3f},{d['mc']['theta_deg']['q84']:.3f}]°")
        print(f"  最近 A 候选：{d['nearest_A']['name']}={d['nearest_A']['value']:.4f}  "
              f"差={d['nearest_A']['gap']:.4f}（{d['nearest_A']['z']:.2f}σ）")
        print(f"  最近 θ 候选：{d['nearest_theta']['name']}={d['nearest_theta']['value']:.4f}°  "
              f"差={d['nearest_theta']['gap']:.4f}°（{d['nearest_theta']['z']:.2f}σ）")
        ck = res["checks"][layer]
        ft = d["fixed_theta"]
        print(f"  θ 固定到 {ft['theta_deg']:.4f}° 后重解 (c,A)：A_s={ft['A_s']:.6f}，"
              f"三个质量的最大残差 = {ft['residual_max_rel']:.2e}（二阶小 ⟹ 这不是检验）")
        print(f"  候选数：A {d['n_candidates_A']}、θ {d['n_candidates_theta']}（密度 "
              f"{ck['candidate_density_per_deg']*360:.0f}/圈）；远箱随机质量的 θ 命中率 = "
              f"{ck['base_rate_theta_1sigma_widebox']*100:.2f}%")
        print(f"  多重比较示范：A 用候选两两 +−×÷ 造巧合，0.5% 内命中 {ck['combo_hits_within_0.5pct']} 个")

    out = res
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    print(f"\n写入 {os.path.normpath(OUT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
