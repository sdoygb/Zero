#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把电子的三代（e、μ、τ）连成一个圆：三张账。

问题：Zb040 §4 的三代各占一个圆（共弦、过两零点）。能不能把 e、μ、τ 连成一个圆？

三组判据（PASS = 该结构事实成立）：
  C1 代 = 圆：过两零点的那族圆由「到弦的距离」单参数化 —— 每个点唯一认领一个 D，
     等价地 D=(x²+z²-c²)/(2x)；一代一个常数 D。故「三点一个圆」⟺「三代并成一代」。
  C2 三点在三个圆上（同一 κ、m=κd²）只有一种摆法：d_k ∝ √m_k，且必须
     d_k ≤ R_k - D_k（四点齐）。最紧的一代定出尺度上界 α ≤ 0.015293 c。
  C3 三点确实有外接圆（任何三点都有），但它的圆心、半径、到零点的间隙都不是结构数：
     它不属于那族圆，不继承「两零点 = 两类零质量位置」。

FAIL 不是错误：任一 FAIL 表示对应结构事实不成立，正是要报的判定。
"""
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams["font.sans-serif"] = ["PingFang HK", "Hiragino Sans GB", "Arial Unicode MS", "STHeiti"]
plt.rcParams["axes.unicode_minus"] = False

THETA_STAR = [57.930484, 26.158813, 5.910703]
MASS_RATIO = [1.0, 206.7703, 3477.4728]  # Zb039 命题 5.1
C = 1.0


def geom():
    th = [math.radians(t) for t in THETA_STAR]
    return [1 / math.cos(t) for t in th], [math.tan(t) for t in th]


def circum(p):
    (x1, y1), (x2, y2), (x3, y3) = p
    den = 2 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2))
    ux = ((x1**2 + y1**2) * (y2 - y3) + (x2**2 + y2**2) * (y3 - y1) + (x3**2 + y3**2) * (y1 - y2)) / den
    uy = ((x1**2 + y1**2) * (x3 - x2) + (x2**2 + y2**2) * (x1 - x3) + (x3**2 + y3**2) * (x2 - x1)) / den
    return (ux, uy), math.dist((ux, uy), (x1, y1))


def main():
    R, D = geom()
    sq = [math.sqrt(m) for m in MASS_RATIO]
    out = {"theta_star_deg": THETA_STAR, "mass_ratio": MASS_RATIO, "checks": {}, "circles": []}

    # ---- C2：三点同时落在各自圆上的尺度 —— 由 τ 的四点容量定上界 ----
    alpha = min((R[k] - D[k]) / sq[k] for k in range(3))
    pts = []
    for k in range(3):
        d = alpha * sq[k]
        z2 = C * C + 2 * D[k] * d - d * d
        pts.append((d, math.sqrt(max(z2, 0.0))))
        out["circles"].append(
            {
                "gen": k + 1,
                "theta_star_deg": THETA_STAR[k],
                "R_over_c": R[k],
                "D_over_c": D[k],
                "four_pos_cap": R[k] - D[k],
                "d_over_c": d,
                "point": [d, math.sqrt(max(z2, 0.0))],
                "on_circle": abs(math.dist((d, 0.0), (D[k], 0.0)) - R[k]) < 1e-12,
            }
        )
    out["alpha_max_over_c"] = alpha

    # ---- C1：D 由点唯一认领 ----
    rec = [((x**2 + z**2 - C * C) / (2 * x) if x else float("nan")) for x, z in pts]
    out["checks"]["C1_generation_is_circle"] = {
        "D_recovered": rec,
        "D_expected": D,
        "max_error": max(abs(rec[k] - D[k]) for k in range(3)),
        "pass": max(abs(rec[k] - D[k]) for k in range(3)) < 1e-12,
        "note": "同一圆上任一点的 D 相同；不同代的 D 不同 ⟹ 三点共圆 ⟺ 三代同代",
    }

    # ---- C2：核验四点容量与单调性 ----
    out["checks"]["C2_scale_bound"] = {
        "binding_gen": int(min(range(3), key=lambda k: (R[k] - D[k]) / sq[k])) + 1,
        "alpha_max": alpha,
        "pass": all(alpha * sq[k] <= R[k] - D[k] + 1e-15 for k in range(3)),
        "note": "三圆装真谱：电子必须离弦 ≤ 0.0153c，否则 τ 超出自己圆的四点容量",
    }

    # ---- C3：外接圆 ----
    cen_g, rad_g = circum(pts)
    gap = min(abs(math.dist(cen_g, (0, C)) - rad_g), abs(math.dist(cen_g, (0, -C)) - rad_g))
    out["checks"]["C3_circumcircle_has_no_structure"] = {
        "center": list(cen_g),
        "radius": rad_g,
        "gap_to_nearest_zero_over_c": gap,
        "pass": gap > 1e-6,
        "note": "外接圆存在，但不经过两零点 ⟹ 不属那族圆，不继承零点计数",
    }

    # ---- 相位圆 ----
    th0 = 2 * math.pi / 3 + 2 / 9
    ph = []
    for k in range(3):
        t = th0 + 2 * math.pi * k / 3
        b = 1 + math.sqrt(2) * math.cos(t)
        ph.append((b * math.cos(t), b * math.sin(t), b, math.degrees(t) % 360))
    cen_p, rad_p = circum([(p[0], p[1]) for p in ph])
    out["phase_points"] = [{"deg": p[3], "sqrt_m": p[2], "xy": [p[0], p[1]]} for p in ph]
    out["phase_circumcircle"] = {"center": list(cen_p), "radius": rad_p}
    out["checks"]["C4_phase_circle_is_the_one"] = {
        "spacing_deg": [abs((ph[(k + 1) % 3][3] - ph[k][3]) % 360) for k in range(3)],
        "pass": all(abs(abs((ph[(k + 1) % 3][3] - ph[k][3]) % 360) - 120) < 1e-9 for k in range(3)),
        "note": "相位圆上三代恰隔 120°；√m 是径向值，质量比=m 比",
    }

    # ---- 图 ----
    fig = plt.figure(figsize=(15.5, 5.2))

    # (a) 相位圆
    ax = fig.add_subplot(1, 3, 1)
    tt = [i * 2 * math.pi / 720 for i in range(721)]
    ax.plot([math.cos(t) for t in tt], [math.sin(t) for t in tt], color="0.55", lw=1.2, label="相位圆 $S^1$")
    for k, (x, y, b, dg) in enumerate(ph):
        ax.plot([0, x], [0, y], ls="--", color="C%d" % k, lw=1.1)
        ax.plot([x], [y], "o", color="C%d" % k, ms=9, zorder=5)
        lab = ["e", r"$\mu$", r"$\tau$"][k]
        ax.annotate(
            f"{lab}\n$\\sqrt{{m}}$={b:.3f}",
            (x, y),
            textcoords="offset points",
            xytext=(10 if x > 0 else -46, 6),
            fontsize=10,
            color="C%d" % k,
        )
    for zdeg in (135, 225):
        t = math.radians(zdeg)
        ax.plot([math.cos(t)], [math.sin(t)], "x", color="k", ms=11, mew=2.0, zorder=6)
        ax.annotate("零点", (math.cos(t), math.sin(t)), textcoords="offset points", xytext=(8, -14), fontsize=9)
    ax.set_aspect("equal")
    ax.set_xlim(-1.35, 1.35)
    ax.set_ylim(-1.35, 1.35)
    ax.axhline(0, color="0.85", lw=0.8)
    ax.axvline(0, color="0.85", lw=0.8)
    ax.set_title("(a) 一个圆：三代＝同一圆上的 $120^\\circ$ 三点\n（相位圆；半径用 $\\sqrt{m}$ 标在箭头外）", fontsize=11)
    ax.legend(loc="lower left", fontsize=8, frameon=False)

    # (b) √m 作径向
    ax = fig.add_subplot(1, 3, 2)
    tt = [i * 2 * math.pi / 1440 for i in range(1441)]
    xs = [(1 + math.sqrt(2) * math.cos(t)) * math.cos(t) for t in tt]
    ys = [(1 + math.sqrt(2) * math.cos(t)) * math.sin(t) for t in tt]
    ax.plot(xs, ys, color="0.55", lw=1.2, label="把 $\\sqrt{m}$ 画成到圆心的距离")
    ax.plot(
        [cen_p[0] + rad_p * math.cos(t) for t in tt],
        [cen_p[1] + rad_p * math.sin(t) for t in tt],
        ls=":", color="C4", lw=1.4, label="三点的外接圆",
    )
    ax.plot([cen_p[0]], [cen_p[1]], "+", color="C4", ms=12, mew=1.6)
    for k, (x, y, b, dg) in enumerate(ph):
        ax.plot([x], [y], "o", color="C%d" % k, ms=8, zorder=5)
    ax.plot([0], [0], "o", color="k", ms=4)
    ax.set_aspect("equal")
    ax.set_title(
        "(b) 换成 $\\sqrt{m}$ 作径向：三点仍在一条闭合曲线上\n"
        f"外接圆心 ({cen_p[0]:.3f},{cen_p[1]:.3f})、$R$={rad_p:.3f} —— 不是结构数",
        fontsize=11,
    )
    ax.legend(loc="upper left", fontsize=8, frameon=False)

    # (c) 几何三圆
    ax = fig.add_subplot(1, 3, 3)
    tag = ["①", "②", "③"]
    for k in range(3):
        ps = [math.radians(i) for i in range(361)]
        ax.plot(
            [D[k] + R[k] * math.cos(p) for p in ps],
            [R[k] * math.sin(p) for p in ps],
            color="C%d" % k,
            lw=1.6,
        )
    for k, (x, z) in enumerate(pts):
        ax.plot([x], [z], "o", color="C%d" % k, ms=10, zorder=6)
    ax.annotate("e（贴着零点 Y）", (pts[0][0], pts[0][1]), textcoords="offset points",
                xytext=(-112, 4), fontsize=9, color="C0")
    ax.annotate("$\\mu$", (pts[1][0], pts[1][1]), textcoords="offset points",
                xytext=(18, -32), fontsize=11, color="C1", fontweight="bold")
    ax.annotate("$\\tau$", (pts[2][0], pts[2][1]), textcoords="offset points",
                xytext=(14, 4), fontsize=11, color="C2", fontweight="bold")
    ax.plot(
        [cen_g[0] + rad_g * math.cos(t) for t in tt],
        [cen_g[1] + rad_g * math.sin(t) for t in tt],
        ls=":", color="0.3", lw=1.5,
    )
    ax.annotate("外接圆（虚线）", (cen_g[0], cen_g[1] - rad_g), textcoords="offset points",
                xytext=(-4, -16), fontsize=8.5, color="0.25")
    for z in (C, -C):
        ax.plot([0], [z], "o", color="k", ms=10, zorder=7)
    ax.annotate("零点 Y", (0, C), textcoords="offset points", xytext=(-12, -26), fontsize=9)
    ax.annotate("零点 g", (0, -C), textcoords="offset points", xytext=(-44, -14), fontsize=9)
    ax.text(
        0.62,
        -1.02,
        "$d_e$=0.0153$c$\n$d_{\\mu}$=0.2199$c$\n$d_{\\tau}$=0.9018$c$",
        fontsize=8.6,
        va="top",
        linespacing=1.5,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.85", lw=0.6),
    )
    ax.set_aspect("equal")
    ax.set_xlim(-0.5, 2.05)
    ax.set_ylim(-1.55, 1.55)
    ax.set_xlabel("到弦的距离 $d$（＝质量侧，$c$=1；圆的右段出框）")
    ax.set_title(
        "(c) 几何三圆（$R$=1.883/1.114/1.005，$D$=1.596/0.491/0.104）\n"
        "三点分属三圆；虚线外接圆不含零点（$d_k\\propto\\sqrt{m_k}$）",
        fontsize=11,
    )

    fig.suptitle("把 e、$\\mu$、$\\tau$ 连成一个圆：相位圆里已经是一个圆（且正好 $120^\\circ$）；几何三圆里合圆就等于并代", fontsize=12.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    here = os.path.dirname(os.path.abspath(__file__))
    png = os.path.join(here, "..", "..", "figures", "zb040_leptons_one_circle.png")
    fig.savefig(png, dpi=170)
    out["figure"] = os.path.normpath(png)

    js = os.path.join(here, "..", "results", "zb040_leptons_one_circle.json")
    with open(js, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    print("=== 三代点（c=1，α=%.6f）===" % alpha)
    for k, r in enumerate(out["circles"]):
        print(
            f"  第{r['gen']}代 θ*={r['theta_star_deg']:.3f}°  R={r['R_over_c']:.6f} D={r['D_over_c']:.6f} "
            f"四点容量={r['four_pos_cap']:.6f}  d={r['d_over_c']:.6f}  点=({r['point'][0]:.6f},{r['point'][1]:.6f})"
        )
    print("\n=== 判据 ===")
    for k, v in out["checks"].items():
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k}")
    print(f"\nD 复原误差 {out['checks']['C1_generation_is_circle']['max_error']:.1e}")
    print(f"外接圆 心={tuple(round(x,6) for x in cen_g)} R={rad_g:.6f} 离零点 {gap:.6f} c")
    print(f"→ {out['figure']}")
    print(f"→ {js}")


if __name__ == "__main__":
    main()
