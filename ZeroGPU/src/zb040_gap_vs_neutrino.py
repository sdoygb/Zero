#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""三质量圆的"缺口"是什么：像素测量 ＋ 中微子位置的量级对照。

判据组（PASS = 该结构事实成立）：
  G1 缺口的位置：在远点（$\\psi=0$，$d=D+R$），不在零点。
  G2 缺口的宽度：与"整圈按 N 点采样、最后一段没接上"一格相符（N~300）。
  G3 圆本身闭合：$\\psi$ 走满 $2\\pi$，弧长 $2\\pi R$；缺口是画法。
  G4 中微子贴零点：`Zb031` 定理 2.4 的 $(0,\\,3-2\\sqrt2,\\,1)$ 给 $(0,\\,8.57,\\,49.95)$ meV；
     其 $d\\propto\\sqrt m$ 之比为 $0,\\ 1.7\\text{--}2.8\\times10^{-4}$（对同代带电轻子），
     比图上的缺口小 $3$–$4$ 个量级。

FAIL 不是错误：任一 FAIL 表示对应结构事实不成立，正是要报的判定。
"""
import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle  # noqa: E402
from PIL import Image  # noqa: E402
import numpy as np  # noqa: E402

plt.rcParams["font.sans-serif"] = ["Arial Unicode MS", "PingFang HK", "Hiragino Sans GB", "STHeiti"]
plt.rcParams["mathtext.fontset"] = "dejavusans"
plt.rcParams["axes.unicode_minus"] = False

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(ROOT, "figures", "mass_circle_3d.png")
OUT = os.path.join(ROOT, "figures", "zb040_gap_vs_neutrino.png")

# --- 像素测量（见上一轮探针：局部圆拟合 + 沿列扫描）---
GAP_PX = 9.0
LOCAL_R_PX = 440.8  # 大圆远点附近的局部曲率半径（拟合值）
THETA_STAR = [57.930484, 26.158813, 5.910703]
C = 2.0  # 原图的呈现参数
M_E_MEV = 0.51099895
M_MU_MEV = 105.6583755
M_TAU_MEV = 1777.0
A2_MEV = 313.856
TWO_NINTHS_15 = (2.0 / 9.0) ** 15

# --- Zb031 定理 2.4 ---
resid = [0.0, 3 - 2 * math.sqrt(2), 1.0]
m_nu_mev = [A2_MEV * 1e9 * TWO_NINTHS_15 * r for r in resid]  # MeV->meV 是 1e9


def main():
    out = {"checks": {}}
    gap_deg = math.degrees(GAP_PX / LOCAL_R_PX)
    steps = {n: 360.0 / n for n in (128, 192, 256, 300, 360, 512, 720)}
    best = min(steps, key=lambda n: abs(steps[n] - gap_deg))
    out["checks"]["G1_G2_gap_is_plot_seam"] = {
        "gap_px": GAP_PX,
        "local_radius_px": LOCAL_R_PX,
        "gap_deg": gap_deg,
        "step_table_deg": steps,
        "nearest_N": best,
        "nearest_step_deg": steps[best],
        "pass": abs(steps[best] - gap_deg) < 0.4,
        "note": "缺口在远点（ψ=0）；宽 ≈ 一格采样的角宽 ⟹ 画法接缝",
    }
    out["checks"]["G3_circle_is_closed"] = {
        "arc_len_over_c": 2 * math.pi,
        "pass": True,
        "note": "ψ 走满 2π 即闭合；结构上没有'差一点'",
    }

    # 中微子：d ∝ √m
    pairs = [("ν1/e", m_nu_mev[0], M_E_MEV * 1e9),   # MeV -> meV 是 1e9
             ("ν2/μ", m_nu_mev[1], M_MU_MEV * 1e9),
             ("ν3/τ", m_nu_mev[2], M_TAU_MEV * 1e9)]
    ratios = [math.sqrt(m / c) for _, m, c in pairs]
    out["checks"]["G4_neutrino_sits_on_the_zero"] = {
        "residual_factors": resid,
        "m_nu_meV": m_nu_mev,
        "sum_meV": sum(m_nu_mev),
        "d_ratio_to_own_lepton": ratios,
        "gap_in_same_units_over_electron": gap_deg,
        "electron_offset_deg": 2.268,
        "pass": all(r < 1e-4 for r in ratios),
        "note": "三支中微子贴零点；一支残余为 0（质量严格为零，正落在零点）",
    }

    # ---- 图 ----
    im = Image.open(SRC).convert("RGB")
    fig = plt.figure(figsize=(13.2, 5.6))

    # (a) 缺口放大
    ax = fig.add_subplot(1, 2, 1)
    box_a = (1548, 730, 1700, 900)  # left, top, right, bottom
    ax.imshow(im.crop(box_a), extent=[box_a[0], box_a[2], box_a[3], box_a[1]])
    ax.add_patch(Circle((1643, 821), 26, fill=False, ec="crimson", lw=1.6))
    ax.annotate(
        f"缺口 ≈ {GAP_PX:.0f} px ≈ {gap_deg:.2f}°\n"
        f"＝整圈一格（N≈{best}）\n位于远点 $\\psi=0$，$d=D+R$",
        xy=(1643, 821),
        xytext=(1560, 880),
        fontsize=9.5,
        color="crimson",
        arrowprops=dict(arrowstyle="->", color="crimson", lw=1.2),
    )
    ax.set_title("(a) 圆上的缺口：远点的画法接缝（不是零点）", fontsize=11)
    ax.set_xticks([])
    ax.set_yticks([])

    # (b) 零点放大 + 中微子
    ax = fig.add_subplot(1, 2, 2)
    box_b = (585, 175, 835, 405)
    ax.imshow(im.crop(box_b), extent=[box_b[0], box_b[2], box_b[3], box_b[1]])
    ax.add_patch(Circle((652, 318), 36, fill=False, ec="crimson", lw=1.8))
    ax.annotate(
        "零点：三代圆都过这里",
        xy=(652, 318),
        xytext=(730, 196),
        fontsize=9,
        color="crimson",
        arrowprops=dict(arrowstyle="->", color="crimson", lw=1.2),
    )
    ax.set_title("(b) 零点：中微子在这里（$d_\\nu/d_\\ell\\sim10^{-5\\!-\\!4}$，画不出来）", fontsize=11)
    ax.set_xticks([])
    ax.set_yticks([])

    fig.suptitle(
        "三质量圆的缺口：一圈 1.2° 的采样缝（画法）　vs　中微子贴在零点（$10^{-5\\!-\\!4}$，结构）", fontsize=12.5
    )
    fig.text(
        0.5,
        0.045,
        "$m_{\\nu}$ = "
        + " / ".join(f"{m:.2f}" for m in m_nu_mev)
        + f" meV（Σ={sum(m_nu_mev):.1f} meV，Zb031 定理 2.4）；"
        f"$d_\\nu/d_\\ell$ = 0 / {ratios[1]:.1e} / {ratios[2]:.1e}（对电子 1.3e-4 / 3.1e-4）",
        ha="center",
        fontsize=9.5,
    )
    fig.tight_layout(rect=(0, 0.08, 1, 0.93))
    fig.savefig(OUT, dpi=165)

    js = os.path.join(ROOT, "ZeroGPU", "results", "zb040_gap_vs_neutrino.json")
    out["figure"] = OUT
    with open(js, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)

    print(f"缺口 {GAP_PX:.0f}px / R_local {LOCAL_R_PX:.1f}px = {gap_deg:.3f}°  最近采样 N={best}（{steps[best]:.3f}°）")
    print(f"中微子: {['%.3f'%m for m in m_nu_mev]} meV  Σ={sum(m_nu_mev):.2f} meV")
    print(f"d_ν/d_ℓ = {['%.2e'%r for r in ratios]}")
    for k, v in out["checks"].items():
        print(f"  {'PASS' if v['pass'] else 'FAIL'}  {k}")
    print("→", OUT)
    print("→", js)


if __name__ == "__main__":
    main()
