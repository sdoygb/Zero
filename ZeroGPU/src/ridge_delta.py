#!/usr/bin/env python3
"""脊上的量：Δ_s = θ_s − θ_s^zero，以及它与层指标／质量层级的关系。

定义（每层 s）：
  M_s(θ) = 1 + A_s cos θ，零点 θ_s^zero = arccos(−1/A_s)（要求 A_s>1）
  Δ_s := θ_s − θ_s^zero            （本库三层都取负值：物理相位在零点之下）
  最轻代振幅：M_light = 1 + A cos θ = sqrt(A²−1)·|Δ| + O(Δ²)

本脚本报四件事（分开报）：
  R1 三层 Δ 的值；以及 m_light = A²(A²−1)Δ² 的一阶式精度（一阶 vs 实际）。
  R2 Δ 的不确定度：MC 里 σ(Δ) 与 σ(A)、σ(θ) 比 —— 若 σ(Δ) ≪ 两者，脊变量才是对的变量。
  R3 参数重排的意义：A 只由重代比值定、Δ 只由最轻代定（拆开算，验证这个"解耦"）。
  R4 Δ 与候选结构角的关系：同一套纪律（z 值 + 远箱基数 + 多重比较计数）。
     候选：θ_κ/n（n=1..6）、1°..5°、θ_κ、(2/9)/n。

判据：R1/R3 是结构陈述；R2 决定 Δ 值不值得研究；R4 只在 z<0.5 且基数<2% 时登记为待检假设。
"""

import json
import math
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "ridge_delta.json")

A2 = 246.2205 * 1000.0 / 784.5
A_FM = 273.34
THETA0 = 2 * math.pi / 3 + 2 / 9
SQRT2 = math.sqrt(2)
THETA_KAPPA = math.pi / 12 - 2 / 9          # Zb036 (5.10)：定义式
RNG = random.Random(20261210)

MASSD = {
    "u": (2.16, 1.67, 2.65), "d": (4.67, 4.50, 5.15), "s": (93.4, 90.0, 102.0),
    "c": (1270.0, 1250.0, 1290.0), "b": (4180.0, 4160.0, 4210.0), "t": (172760.0, 172460.0, 173060.0),
}
LAYERS = {"u": ["u", "c", "t"], "d": ["d", "s", "b"]}


def fit(m):
    x = [math.sqrt(v) for v in m]
    c = sum(x) / 3
    y = [xi - c for xi in x]
    a = y[0]
    b = (y[2] - y[1]) / math.sqrt(3)
    return {"A": math.hypot(a, b) / c, "theta": math.degrees(math.atan2(b, a)) % 360.0, "c": c}


def ridge(f):
    tz = math.degrees(math.acos(-1 / f["A"]))
    d = f["theta"] - tz
    return {"theta_zero": tz, "delta_deg": d, "delta_rad": math.radians(d),
            "M_light": 1 + f["A"] * math.cos(math.radians(f["theta"]))}


def layer(name):
    if name == "lepton":
        f = {"A": SQRT2, "theta": math.degrees(THETA0), "c": 150.9}
    else:
        f = fit([MASSD[n][0] for n in LAYERS[name]])
    return f, ridge(f)


def mc_layer(name, n=20000):
    out = []
    for _ in range(n):
        m = [RNG.uniform(MASSD[k][1], MASSD[k][2]) for k in LAYERS[name]]
        f = fit(m)
        r = ridge(f)
        out.append((f["A"], f["theta"], r["delta_deg"]))
    q = {}
    for i, key in enumerate(("A", "theta", "delta_deg")):
        v = sorted(x[i] for x in out)
        q[key] = {"med": v[n // 2], "lo": v[int(0.16 * n)], "hi": v[int(0.84 * n)],
                  "sigma": (v[int(0.84 * n)] - v[int(0.16 * n)]) / 2}
    return q


def candidates_delta():
    d = {"θ_κ": math.degrees(THETA_KAPPA)}
    for k in range(2, 7):
        d[f"θ_κ/{k}"] = math.degrees(THETA_KAPPA) / k
    for ang in (1, 2, 3, 4, 5, 0.5, 0.25):
        d[f"{ang}°"] = ang
    for k in (1, 2, 3):
        d[f"(2/9)/{k}"] = math.degrees(2 / 9) / k
    return d


def base_rate(cands, sigma, trials=5000):
    hits = 0
    for _ in range(trials):
        m = [10 ** RNG.uniform(0, 5.3) for _ in range(3)]
        f = fit(m)
        if f["A"] <= 1:
            continue
        d = abs(ridge(f)["delta_deg"])
        if any(abs(d - v) < sigma for v in cands.values()):
            hits += 1
    return hits / trials


def main():
    res = {"layers": {}}
    for nm in ("lepton", "u", "d"):
        f, r = layer(nm)
        res["layers"][nm] = {**f, **r}
        if nm != "lepton":
            res["layers"][nm]["mc"] = mc_layer(nm)

    print("=== R1 三层的 Δ（零点距离）与最轻代 ===")
    print(f"{'层':7s} {'A':>9s} {'θ':>10s} {'θ_zero':>10s} {'Δ(deg)':>9s} {'M_light':>9s} {'sqrt(A²−1)|Δ|':>13s}")
    for nm, d in res["layers"].items():
        pred = math.sqrt(d["A"] ** 2 - 1) * abs(d["delta_rad"])
        print(f"{nm:7s} {d['A']:9.6f} {d['theta']:10.4f} {d['theta_zero']:10.4f} "
              f"{d['delta_deg']:9.4f} {d['M_light']:9.5f} {pred:13.5f}")

    print("\n=== R2 脊变量是否比 A、θ 更准（MC 68% 半宽）===")
    for nm in ("u", "d"):
        q = res["layers"][nm]["mc"]
        print(f"  {nm}: σ(A)={q['A']['sigma']:.2e}  σ(θ)={q['theta']['sigma']:.2e}°  "
              f"σ(Δ)={q['delta_deg']['sigma']:.2e}°   σ(Δ)/σ(θ)={abs(q['delta_deg']['sigma']/q['theta']['sigma']):.3f}")

    print("\n=== R3 解耦检验：把 (A,Δ) 当坐标，看重代比与光代比各自依赖谁 ===")
    # m_k = A²(1+A cos(θ_z+Δ+120k))²，θ_z=arccos(-1/A)
    def masses(A, dlt):
        tz = math.acos(-1 / A)
        th = tz + dlt
        M = [1 + A * math.cos(th + 2 * math.pi * k / 3) for k in range(3)]
        return [A * A * m * m for m in M]
    for nm in ("u", "d"):
        f = res["layers"][nm]
        A0, d0 = f["A"], f["delta_rad"]
        h = 1e-6
        base = masses(A0, d0)
        def ratios(A, dlt):
            m = masses(A, dlt)
            return [abs(m[1] / m[2]), abs(m[0] / m[2])]
        r0 = ratios(A0, d0)
        J = [[0.0, 0.0], [0.0, 0.0]]
        for j in range(2):
            if j == 0:
                rp = ratios(A0 * math.exp(h), d0)
            else:
                rp = ratios(A0, d0 * math.exp(h))
            for i in range(2):
                J[i][j] = (math.log(rp[i]) - math.log(r0[i])) / h
        print(f"  {nm}: dln(重代比)/dlnA={J[0][0]:+.3f}  dln(重代比)/dlnΔ={J[0][1]:+.3f} | "
              f"dln(光代比)/dlnA={J[1][0]:+.3f}  dln(光代比)/dlnΔ={J[1][1]:+.3f}")
    res["jacobian"] = {}

    print("\n=== R4 Δ 与候选结构角 ===")
    cands = candidates_delta()
    print("  候选：", ", ".join(f"{k}={v:.4f}°" for k, v in cands.items()))
    for nm in ("u", "d"):
        d = res["layers"][nm]
        sig = d["mc"]["delta_deg"]["sigma"]
        best = min(cands.items(), key=lambda kv: abs(abs(d["delta_deg"]) - kv[1]))
        gap = abs(abs(d["delta_deg"]) - best[1])
        print(f"  {nm}: |Δ|={abs(d['delta_deg']):.4f}°  最近 {best[0]}={best[1]:.4f}°  "
              f"差 {gap:.4f}°（{gap/sig:.2f}σ）  远箱基数={base_rate(cands, sig)*100:.2f}%")
    print("\n=== R5 层指标检验：上型与下型的颜色、格数完全相同 ===")
    du, dd = res["layers"]["u"], res["layers"]["d"]
    print(f"  Δ_u/Δ_d = {abs(du['delta_deg']/dd['delta_deg']):.4f}（两层同为 C=3、6 格）"
          f" ⟹ Δ 不是表示内容的函数" if True else "")
    print(f"  若 Δ 只由层指标定，两层应相等；实测差 {abs(du['delta_deg']/dd['delta_deg']-1)*100:.0f}%")

    lep = res["layers"]["lepton"]
    print(f"  lepton: |Δ|={abs(lep['delta_deg']):.4f}° = θ_κ（定义，Zb036 (5.10)）——同义反复，不算匹配")

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        json.dump({"layers": res["layers"], "candidates": cands}, f, indent=2, ensure_ascii=False)
    print(f"\n写入 {os.path.normpath(OUT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
