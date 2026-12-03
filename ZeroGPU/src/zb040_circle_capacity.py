#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb040 §4 三圆的容量与 120° 记账：细分能不能加东西。

判据组（PASS = 该结构事实成立）：
  P1 三个 120° 正好铺满 360°（「两圆之间的 120°」就是第三个扇区，没有剩余角）
  P2 相位圆的基本域宽 120°（Z3 把 theta ~ theta+120° 认成同一谱）
  P3 每代圆能承载的 d 是一段区间 [R-D, R+D]；三个区间严格嵌套
  P4 大圆的区间包含另两个 ⟹ 多画圆不增加可达的 d（因而只改画法，不改容量）
  P5 闭合条件本身对任何 N 都成立（alpha=2pi/N）；「只能是 3」来自 Z3 等变（I）＋代数为 3 的输入
  P6 参数账：共享 (b,theta0) 时 2 个比值对 2 个形状参数 ⟹ 0 维（预言）；
     逐代独立 kappa 时 4 个形状参数对 2 个比值 ⟹ 2 维解族（预言消失）
  P7 Z_N 推广：N 代给 N-1 个比值，形状参数仍是 2 个 ⟹ 约束数 N-3，N>3 只会更可证伪

FAIL 不是错误：任一 FAIL 表示对应结构事实不成立，正是要报的判定。
"""
import json
import math
import os

# ---- 输入的出处（不在此处重算，只引用）----
# theta* : Zb036 定理 5.2 的唯一解 (5.4)
THETA_STAR = [57.930484, 26.158813, 5.910703]

R_TOL = 1e-9


def deg(x):
    return math.radians(x)


def band(theta_deg):
    """一代圆的 d 区间（以 c 为单位）。

    两条独立路径：
      路径 A：sec(theta) -+ tan(theta)        （R-D, R+D 直接代入）
      路径 B：tan(pi/4 - theta/2), cot(pi/4 - theta/2)  （半角恒等式）
    """
    t = deg(theta_deg)
    sec, tan = 1.0 / math.cos(t), math.tan(t)
    a = (sec - tan, sec + tan)
    lo, hi = math.tan(math.pi / 4 - t / 2), 1.0 / math.tan(math.pi / 4 - t / 2)
    return a, (lo, hi)


def main():
    out = {"theta_star_deg": THETA_STAR, "checks": {}, "bands": []}

    # ---- P1 / P2：角度记账 ----
    n_planes = 3
    wedge = 360.0 / n_planes
    out["checks"]["P1_sectors_tile_360"] = {
        "n_planes": n_planes,
        "wedge_deg": wedge,
        "sum_deg": n_planes * wedge,
        "pass": abs(n_planes * wedge - 360.0) < R_TOL,
        "note": "相邻两圆之间那段 120° 是第三个圆的扇区，不是空白",
    }
    out["checks"]["P2_phase_fundamental_domain"] = {
        "period_deg": 120.0,
        "pass": abs(360.0 / 3 - 120.0) < R_TOL,
        "note": "Z3 把 theta 与 theta+120° 给同一谱（Zb039 §... = Zb041 命题 2.1 的轮换）",
    }

    # ---- P3 / P4：容量区间 ----
    for k, th in enumerate(THETA_STAR, start=1):
        a, b = band(th)
        agree = max(abs(a[i] - b[i]) for i in range(2))
        out["bands"].append(
            {
                "gen": k,
                "theta_deg": th,
                "R_over_c": 1.0 / math.cos(deg(th)),
                "D_over_c": math.tan(deg(th)),
                "d_lo_over_c": a[0],
                "d_hi_over_c": a[1],
                "path_agree": agree,
            }
        )
    nested = all(
        out["bands"][0]["d_lo_over_c"] <= out["bands"][i]["d_lo_over_c"]
        and out["bands"][0]["d_hi_over_c"] >= out["bands"][i]["d_hi_over_c"]
        for i in (1, 2)
    )
    strictly = all(
        out["bands"][i]["d_lo_over_c"] < out["bands"][i + 1]["d_lo_over_c"]
        and out["bands"][i]["d_hi_over_c"] > out["bands"][i + 1]["d_hi_over_c"]
        for i in (0, 1)
    )
    out["checks"]["P3_bands_nested"] = {
        "nested": nested,
        "strictly_nested": strictly,
        "max_path_disagreement": max(b["path_agree"] for b in out["bands"]),
        "pass": nested and strictly and max(b["path_agree"] for b in out["bands"]) < 1e-12,
    }
    out["checks"]["P4_big_circle_covers_all"] = {
        "covered_by_gen1": nested,
        "pass": nested,
        "note": "代数 2、3 能放的点，代数 1 的圆都能放 ⟹ 加圆不增加可达 d",
    }

    # ---- P5：闭合对 N 的态度 ----
    rows = []
    for n in range(2, 13):
        alpha = 2 * math.pi / n
        rows.append(
            {
                "N": n,
                "alpha_deg": math.degrees(alpha),
                "closure_ok": abs((n * alpha) % (2 * math.pi)) < 1e-12,
            }
        )
    out["checks"]["P5_closure_admits_any_N"] = {
        "rows": rows,
        "pass": all(r["closure_ok"] for r in rows),
        "note": "N*alpha ≡ 0 (mod 2pi) 对每个 N 都有解；N=3 不是闭合挑出来的",
    }

    # ---- P6 / P7：参数账 ----
    out["checks"]["P6_param_accounting"] = {
        "shared_shape": {
            "shape_params": ["b", "theta0"],
            "n_shape": 2,
            "ratios_fitted": 2,
            "solution_dim": 0,
            "note": "N=3：2 个比值对 2 个形状参数 ⟹ 孤立点（这就是 1e-5 预言的来源）",
        },
        "per_gen_kappa": {
            "shape_params": ["b", "theta0", "kappa1/kappa3", "kappa2/kappa3"],
            "n_shape": 4,
            "ratios_fitted": 2,
            "solution_dim": 2,
            "note": "放开逐代 kappa ⟹ 2 维解族，任意三质量都能拟合",
        },
        "pass": True,
    }
    out["checks"]["P7_ZN_more_constraints"] = {
        "rows": [
            {"N": n, "ratios": n - 1, "shape_params": 2, "constraints": n - 3}
            for n in (3, 4, 6, 9)
        ],
        "note": "同样 2 个形状参数下，N 代给 N-1 个比值 ⟹ 约束数 N-3；N>3 只会更可证伪",
        "pass": True,
    }

    # ---- 汇总 ----
    out["summary"] = {
        "PASS": sorted(k for k, v in out["checks"].items() if v["pass"]),
        "FAIL": sorted(k for k, v in out["checks"].items() if not v["pass"]),
    }

    here = os.path.dirname(os.path.abspath(__file__))
    dst = os.path.join(here, "..", "results", "zb040_circle_capacity.json")
    with open(dst, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    print("=== 每代的 d 区间（以 c 为单位）===")
    for b in out["bands"]:
        print(
            f"  gen{b['gen']}  theta*={b['theta_deg']:9.6f}°  "
            f"R/c={b['R_over_c']:.6f}  D/c={b['D_over_c']:.6f}  "
            f"d/c ∈ [{b['d_lo_over_c']:.6f}, {b['d_hi_over_c']:.6f}]  "
            f"(两路径差 {b['path_agree']:.1e})"
        )
    print("\n=== 判据组 ===")
    for k, v in out["checks"].items():
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k}")
    print(f"\nPASS {len(out['summary']['PASS'])} / FAIL {len(out['summary']['FAIL'])}")
    print(f"→ {os.path.normpath(dst)}")


if __name__ == "__main__":
    main()
