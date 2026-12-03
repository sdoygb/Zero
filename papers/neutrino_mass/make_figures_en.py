#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""论文图 1：Σmν 的位置（Markdown 版用，与 LaTeX 版 TikZ 图同构）。"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams["font.sans-serif"] = ["Arial Unicode MS", "PingFang HK", "Hiragino Sans GB", "STHeiti"]
plt.rcParams["axes.unicode_minus"] = False

here = os.path.dirname(os.path.abspath(__file__))
out = os.path.join(here, "figures", "sigma_position_en.png")
os.makedirs(os.path.dirname(out), exist_ok=True)

fig, ax = plt.subplots(figsize=(7.2, 1.9))

# 排除区
ax.axvspan(72, 130, color="0.85", lw=0)
ax.text(74, 0.30, "excluded", fontsize=8, color="0.25", va="bottom")

# 两个上界
ax.axvline(72, ls="--", color="0.35", lw=1.3, ymax=0.86)
ax.axvline(120, ls="--", color="0.35", lw=1.3, ymax=0.55)
ax.text(72, 0.88, "DESI 2024", fontsize=7.5, ha="center", color="0.25",
        bbox=dict(fc="white", ec="none", pad=1.2))
ax.text(120, 0.58, "Planck 2018", fontsize=7.5, ha="center", color="0.25",
        bbox=dict(fc="white", ec="none", pad=1.2))

# 预言
ax.axvline(58.5, color="crimson", lw=2.2)
ax.text(58.5 - 2.5, 1.06, "this work: 58.5 meV", color="crimson", fontsize=9, ha="right", va="bottom")

# 下一代灵敏度
ax.annotate("", xy=(36, 0.72), xytext=(18, 0.72),
            arrowprops=dict(arrowstyle="<->", color="0.25", lw=1.2))
ax.text(27, 0.78, "next generation", fontsize=7.5, ha="center", color="0.25")

ax.set_xlim(0, 132)
ax.set_ylim(0, 1.25)
ax.set_yticks([])
ax.set_xticks([0, 20, 40, 60, 80, 100, 120])
ax.set_xlabel(r"$\Sigma m_\nu$ (meV)", fontsize=9)
for s in ("left", "right", "top"):
    ax.spines[s].set_visible(False)
ax.tick_params(labelsize=8)

fig.tight_layout()
fig.savefig(out, dpi=200)
print("→", out)
