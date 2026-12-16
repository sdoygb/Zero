#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb040 · 环绕动画的标题/图例叠加层（1280×720 透明 PNG）。"""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT = Path("/Users/oygb/Downloads/Zero")
RESULTS = ROOT / "ZeroGPU" / "results"
F_CJK = "/System/Library/Fonts/Hiragino Sans GB.ttc"
F_SYM = "/System/Library/Fonts/Supplemental/Arial Unicode.ttf"
W, H = 1280, 720

im = Image.new("RGBA", (W, H), (0, 0, 0, 0))
d = ImageDraw.Draw(im)

# 顶部标题
d.text((36, 30), "ZERO · 质量三圆 · Blender", font=ImageFont.truetype(F_SYM, 17),
       fill=(112, 205, 255, 255))
d.text((34, 52), "质量三圆", font=ImageFont.truetype(F_CJK, 46, index=2), fill=(240, 245, 255, 255))
d.text((36, 110), "四层 ν / e / u / d × 三代 = 12 个质量；每质量 4 个位置（粒子/反粒子 × L/R）", font=ImageFont.truetype(F_SYM, 18),
       fill=(196, 218, 255, 255))

# 右上角公式
tx = W - 36
d.text((tx, 42), "m_s = κ_s d²  ⇒  d ∝ √m", font=ImageFont.truetype(F_SYM, 21),
       fill=(240, 245, 255, 255), anchor="ra")
d.text((tx, 72), "公共弦 ℓ 过 (0, 0, ±c)；R_k = c · sec θ_k*", font=ImageFont.truetype(F_SYM, 16),
       fill=(160, 178, 212, 255), anchor="ra")
d.text((tx, 96), "三圆绕弦成 120°；零点 γ / g 在弦两端", font=ImageFont.truetype(F_SYM, 16),
       fill=(160, 178, 212, 255), anchor="ra")
d.text((tx, 120), "全部粒子 = 实心小球：亮 = 粒子 · 暗 = 反粒子 · ±z = L/R", font=ImageFont.truetype(F_SYM, 16),
       fill=(160, 178, 212, 255), anchor="ra")
d.text((tx, 144), "ν_L 左手二重态内 · ν_R 第 16 格补位（无菌；Zb031）", font=ImageFont.truetype(F_SYM, 16),
       fill=(207, 160, 255, 255), anchor="ra")

# 底部图例条
d.rectangle((0, H - 58, W, H), fill=(4, 8, 18, 200))
d.line([(0, H - 58), (W, H - 58)], fill=(104, 124, 164, 110), width=1)
d.text((30, H - 40),
       "全部粒子 = 实心小球 · 亮 = 粒子 · 暗 = 反粒子 · +z = L 手 / −z = R 手 · 三颗 = 夸克 ×3 色 · 紫 = 中微子 ν_L/ν_R（贴零点，放大示意）",
       font=ImageFont.truetype(F_SYM, 15), fill=(176, 192, 220, 255))
d.text((W - 30, H - 40), "按 Zb040 §4 · 呈现尺度 κ_s 为结构选择 (I)", font=ImageFont.truetype(F_SYM, 15),
       fill=(120, 140, 176, 255), anchor="ra")

out = RESULTS / "zb040_anim_overlay.png"
im.save(out)
print("→", out)
