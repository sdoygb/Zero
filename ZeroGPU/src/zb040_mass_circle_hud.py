#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb040 · 质量三圆 Blender 渲染的 HUD 标注层（Pillow）— L/R 手与中微子版。

输入：
  ZeroGPU/results/zb040_mass_circle_3d.json
  ZeroGPU/results/zb040_proj_herocam.json
  ZeroGPU/results/zb040_proj_panel{k}_{L,R}.json
  ZeroGPU/results/zb040_mass_circle_hero_raw.png
  ZeroGPU/results/zb040_mass_circle_gen{k}_{L,R}_raw.png
输出：
  ZeroGPU/results/zb040_mass_circle_hero.png          （2560×1440）
  ZeroGPU/results/zb040_mass_circle_gen{k}_{L,R}.png  （1920×1080，6 张）

视觉编码（Zb040 推论 4.3 + 旧图题注）：
  · 远侧 +d、±z 两点 = 粒子 L / R；近侧 −d、±z 两点 = 反粒子 L / R
    （本图约定 +z 记 L、−z 记 R；符号命名是呈现约定）
  · L 手 = 圆珠 / 圆环；R 手 = 带环珠（圆珠 + 细圆环）/ 双环（两个同心圆环）
  · 夸克 ×3 色重数 = 三珠 / 三环
  · 中微子 ν_L / ν_R：贴零点（d~10⁻⁵ c），图上按放大示意画；见左栏/页脚说明
"""
import json
import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFilter, ImageFont

ROOT = Path("/Users/oygb/Downloads/Zero")
RESULTS = ROOT / "ZeroGPU" / "results"
GEOM = json.loads((RESULTS / "zb040_mass_circle_3d.json").read_text(encoding="utf-8"))

FONT_CJK = "/System/Library/Fonts/Hiragino Sans GB.ttc"
FONT_SYM = "/System/Library/Fonts/Supplemental/Arial Unicode.ttf"

C = GEOM["c"]
STATES = GEOM["states"]
CIRCLES = GEOM["circles"]

GEN_COL = {1: (92, 168, 255), 2: (196, 108, 255), 3: (52, 232, 204)}
LAYER_COL = {
    "nu": (207, 107, 255),
    "e":  (123, 194, 255),
    "u":  (255, 128, 64),
    "d":  (79, 232, 122),
}
WHITE = (240, 245, 255)
DIM = (160, 178, 212)
FAINT = (104, 124, 164)
CYAN = (112, 205, 255)
GOLD = (255, 214, 128)


def F(path, size, index=0):
    return ImageFont.truetype(path, size, index=index)


def tw(d, s, font):
    return d.textbbox((0, 0), s, font=font)[2]


def text(d, xy, s, font, fill=WHITE, anchor="la", stroke=0, stroke_fill=None):
    d.text(xy, s, font=font, fill=fill, anchor=anchor,
           stroke_width=stroke, stroke_fill=stroke_fill)


def rrect(d, box, fill=(10, 16, 34, 215), outline=(90, 140, 220, 120), radius=16, width=2):
    d.rounded_rectangle(box, radius=radius, fill=fill, outline=outline, width=width)


def glow_title(base, xy, s, font, fill=WHITE, glow=(80, 150, 255), radius=16):
    layer = Image.new("RGBA", base.size, (0, 0, 0, 0))
    d = ImageDraw.Draw(layer)
    d.text(xy, s, font=font, fill=(*glow, 170))
    base.alpha_composite(layer.filter(ImageFilter.GaussianBlur(radius)))
    ImageDraw.Draw(base).text(xy, s, font=font, fill=(*fill, 255))


def enhance_background(img):
    W, H = img.size
    base = img.convert("RGBA")
    glow = Image.new("RGB", (W, H), (0, 0, 0))
    px = glow.load()
    cx, cy = W * 0.50, H * 0.50
    R = max(W, H) * 0.62
    for y in range(0, H, 4):
        for x in range(0, W, 4):
            r = math.hypot((x - cx) / R, (y - cy) / R)
            v = max(0.0, 1.0 - r) ** 2
            c = (int(11 * v), int(22 * v), int(50 * v))
            for yy in range(y, min(y + 4, H)):
                for xx in range(x, min(x + 4, W)):
                    px[xx, yy] = c
    glow = glow.filter(ImageFilter.GaussianBlur(40))
    from PIL import ImageChops
    return ImageChops.screen(base.convert("RGB"), glow).convert("RGBA")


def leader(d, p_from, p_to, color, width=2, alpha=200):
    d.line([p_from, p_to], fill=(*color, alpha), width=width)
    x, y = p_to
    d.ellipse([x - 7, y - 7, x + 7, y + 7], outline=(*color, 230), width=2)


def dot(d, x, y, r, col, ring=False):
    if ring:
        d.ellipse([x - r, y - r, x + r, y + r], outline=(*col, 255), width=max(2, int(max(2, r * 0.42))))
    else:
        d.ellipse([x - r, y - r, x + r, y + r], fill=(*col, 255))


def diamond(d, x, y, r, col, ring=False):
    pts = [(x, y - r * 1.18), (x + r * 0.92, y), (x, y + r * 1.18), (x - r * 0.92, y)]
    if ring:
        d.polygon(pts, outline=(*col, 255), width=max(2, int(max(2, r * 0.42))))
    else:
        d.polygon(pts, fill=(*col, 255))


def diamond_ring(d, x, y, r, col):
    """方形环：用 4 段折线画空心菱环。"""
    pts = [(x, y - r * 1.25), (x + r, y), (x, y + r * 1.25), (x - r, y)]
    w = max(2, int(r * 0.42))
    for i in range(4):
        d.line([pts[i], pts[(i + 1) % 4]], fill=(*col, 255), width=w)


def triad(d, x, y, col, ring=False, r=3.2, spread=7):
    for ang in (90, 210, 330):
        a = math.radians(ang)
        dot(d, x + spread * math.cos(a), y - spread * math.sin(a), r, col, ring)


# ─────────────────────────────────────────────────────────────────────
#  主视觉（hero）
# ─────────────────────────────────────────────────────────────────────
def compose_hero():
    raw = Image.open(RESULTS / "zb040_mass_circle_hero_raw.png")
    W, H = raw.size
    base = enhance_background(raw)
    ov = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(ov)
    proj = json.loads((RESULTS / "zb040_proj_herocam.json").read_text(encoding="utf-8"))

    def P(name):
        p = proj["points"][name]
        return (p["x"] * W, (1 - p["y"]) * H)

    s = W / 2560.0

    def fs(n):
        return max(1, int(round(n * s)))

    # ── 左侧标题与公式 ──────────────────────────────
    x0 = int(74 * s)
    text(d, (x0, int(78 * s)), "ZERO · 质量几何 · Zb040 §4", F(FONT_SYM, fs(24)), CYAN)
    glow_title(base, (x0 - 4, int(112 * s)), "质量三圆", F(FONT_CJK, fs(122), 2))
    text(d, (x0, int(262 * s)), "三个圆上的全部费米子", F(FONT_CJK, fs(44)), (196, 218, 255))
    d.line([(x0, int(332 * s)), (int(586 * s), int(332 * s))], fill=(*CYAN, 160), width=max(2, fs(3)))

    fx = F(FONT_SYM, fs(29))
    for i, t in enumerate((
        "公共弦 ℓ 过 (0, 0, ±c)",
        "第 k 代圆： R_k = c · sec θ_k*",
        "圆上点到弦的距离 d： m_s = κ_s d²",
    )):
        text(d, (x0, int((366 + 54 * i) * s)), t, fx, WHITE)
    text(d, (x0, int(534 * s)), "同一层内： d ∝ √m", F(FONT_SYM, fs(38)), (140, 224, 255))

    fsm = F(FONT_SYM, fs(23))
    para = [
        "一条公共弦、两个零点；三代圆绕弦成 120°。",
        "每代一个圆，载四层：ν / e / u / d；",
        "每个质量值 4 个位置：远侧 ±z = 粒子，",
        "近侧 ±z = 反粒子；夸克 ×3 色重数。",
    ]
    for i, t in enumerate(para):
        text(d, (x0, int((612 + 38 * i) * s)), t, fsm, DIM)
    text(d, (x0, int(778 * s)), "m = κ_s d² 使质量只取决于到弦的距离 d；", fsm, DIM)
    text(d, (x0, int(814 * s)), "κ_s 是每层一个的呈现尺度（结构选择 I）。", fsm, DIM)

    # ── 左下：左右手与中微子（重点） ──────────────────
    bx1, by1, bx2, by2 = int(68 * s), int(858 * s), int(652 * s), int(1244 * s)
    rrect(d, (bx1, by1, bx2, by2), fill=(7, 12, 28, 214), outline=(*CYAN, 130), radius=int(18 * s))
    text(d, (bx1 + int(22 * s), by1 + int(16 * s)), "左右手 L / R 与中微子",
         F(FONT_CJK, fs(27), 2), CYAN)
    f1 = F(FONT_SYM, fs(18.5))
    yy = by1 + int(58 * s)
    left_lines = [
        ("±z 两位 = 左右手：+z 记 L，−z 记 R（呈现约定）", DIM),
        ("远侧 +d 粒子（L / R）；近侧 −d 反粒子（L / R）", DIM),
        ("全部粒子 = 实心小球：亮 = 粒子、暗 = 反粒子；L/R 看 ±z 位", DIM),
    ]
    for t, col in left_lines:
        text(d, (bx1 + int(22 * s), yy), t, f1, col)
        yy += int(30 * s)
    yy += int(6 * s)
    d.line([(bx1 + int(22 * s), yy), (bx2 - int(22 * s), yy)], fill=(*FAINT, 80), width=1)
    yy += int(10 * s)
    nu_lines = [
        ("ν_L：左手二重态 L = (ν_L, e_L) 内", (222, 200, 255)),
        ("ν_R：第 16 格补位 — 色单态、T₃=0、Q=0，无菌", (222, 200, 255)),
        ("　　（Zb031 定理 1.2/推论 1.3；Majorana / Dirac 属结构选择 I）", FAINT),
        ("ν_L–ν_R 相邻（Dirac 边），15 步相干相消（每步 2/9）：", (222, 200, 255)),
    ]
    for t, col in nu_lines:
        text(d, (bx1 + int(22 * s), yy), t, f1, col)
        yy += int(29 * s)
    text(d, (bx1 + int(22 * s), yy + int(2 * s)),
         "m_ν = A²(2/9)¹⁵(0, 3−2√2, 1) = (0, 8.57, 49.95) meV",
         F(FONT_SYM, fs(19)), WHITE)
    yy += int(34 * s)
    text(d, (bx1 + int(22 * s), yy), "三支中微子贴零点（d ~ 10⁻⁵ c，放大示意）；", f1, DIM)
    yy += int(28 * s)
    text(d, (bx1 + int(22 * s), yy), "代的区分来自 L–R 振荡平台，不是 120° 相位旋转。", f1, DIM)

    # 左下角出处
    fcite = F(FONT_SYM, fs(18))
    text(d, (x0, H - int(84 * s)), "Zb040 §4（定义 4.0；命题 4.1, 4.2, 4.4；推论 4.3）", fcite, FAINT)
    text(d, (x0, H - int(56 * s)), "Zb036 §5（θ*）· Zb039 §6.5（四层十六格）· Zb031 §1–§2（中微子）", fcite, FAINT)

    # ── 右侧信息面板 ────────────────────────────────
    px1, py1, px2, py2 = int(1842 * s), int(58 * s), int(2528 * s), int(1382 * s)
    rrect(d, (px1, py1, px2, py2), fill=(8, 13, 30, 214), outline=(88, 140, 220, 130), radius=int(22 * s))
    ix = px1 + int(30 * s)
    iw = px2 - px1 - int(60 * s)

    text(d, (ix, py1 + int(26 * s)), "四层 × 三代 = 12 个质量", F(FONT_CJK, fs(32), 2), WHITE)
    text(d, (ix, py1 + int(72 * s)), "每代 16 格 = 2ν + 2e + 6u + 6d；每质量 L/R 各一（Zb039 §6.5）",
         F(FONT_SYM, fs(16.5)), DIM)

    # 表格
    ty = py1 + int(116 * s)
    layer_w = int(150 * s)
    col_w = (iw - layer_w) // 3
    cols = [ix + layer_w + i * col_w for i in range(3)]
    f_head = F(FONT_SYM, fs(18))
    text(d, (ix, ty), "层", f_head, FAINT)
    for i in range(3):
        text(d, (cols[i], ty), f"第 {i+1} 代", f_head, FAINT)
    ty += int(30 * s)
    d.line([(ix, ty), (ix + iw, ty)], fill=(*FAINT, 120), width=1)

    layer_rows = [
        ("nu", "ν  中微子", "导"),
        ("e",  "e  轻子",   "导"),
        ("u",  "u  上型",   "拟"),
        ("d",  "d  下型",   "拟"),
    ]
    row_h = int(82 * s)
    fsym = F(FONT_SYM, fs(23))
    fmass = F(FONT_SYM, fs(18))
    fcap = F(FONT_SYM, fs(15))
    for ri, (layer, label, tag) in enumerate(layer_rows):
        ry = ty + ri * row_h
        col = LAYER_COL[layer]
        d.rounded_rectangle((ix, ry + int(8 * s), ix + int(5 * s), ry + row_h - int(14 * s)),
                            radius=2, fill=(*col, 230))
        text(d, (ix + int(16 * s), ry + int(6 * s)), label, F(FONT_CJK, fs(22), 2), col)
        badge_col = (60, 200, 170) if tag == "导" else (230, 170, 80)
        bw = int(30 * s)
        bx = ix + int(16 * s); by = ry + int(40 * s)
        d.rounded_rectangle((bx, by, bx + bw, by + int(22 * s)), radius=int(6 * s),
                            outline=(*badge_col, 200), width=1)
        text(d, (bx + bw // 2, by + int(11 * s)), tag, F(FONT_CJK, fs(14), 2), badge_col, anchor="mm")
        gens = sorted([st for st in STATES if st["layer"] == layer], key=lambda z: z["gen"])
        for ci, st in enumerate(gens):
            cx = cols[ci]
            cap = st["d_over_cap"] * 100
            text(d, (cx, ry - int(2 * s)), st["symbol"], fsym, col)
            w_sym = tw(d, st["symbol"], fsym)
            text(d, (cx + w_sym + int(8 * s), ry + int(4 * s)), st["mass_text"], fmass, WHITE)
            capt = "d/c ≈ 0（贴零点）" if cap <= 0.005 else f"d/cap = {cap:.1f}%"
            text(d, (cx, ry + int(30 * s)), capt, fcap, FAINT)
        if ri < 3:
            d.line([(ix, ry + row_h - int(3 * s)), (ix + iw, ry + row_h - int(3 * s))],
                   fill=(*FAINT, 60), width=1)
    ty = ty + 4 * row_h + int(8 * s)

    # ── 图例（形状编码 L/R） ──────────────────────────
    text(d, (ix, ty), "图例", F(FONT_CJK, fs(24), 2), WHITE)
    ty += int(34 * s)
    fl = F(FONT_SYM, fs(17.5))
    lh = int(37 * s)
    gx = ix + int(20 * s)

    def legend_icon(kind, yc, col):
        if kind == "L_pair":
            dot(d, gx - 9 * s, yc, 5.2 * s, col)
            dot(d, gx + 8 * s, yc, 5.0 * s, col, True)
        elif kind == "R_pair":
            # R 手：带环珠（圆珠 + 细圆环）与双环
            dot(d, gx - 10 * s, yc, 3.6 * s, col)
            d.ellipse([gx - 10 * s - 6.4 * s, yc - 6.4 * s, gx - 10 * s + 6.4 * s, yc + 6.4 * s],
                      outline=(*col, 255), width=max(1, int(1.4 * s)))
            d.ellipse([gx + 9 * s - 7.2 * s, yc - 7.2 * s, gx + 9 * s + 7.2 * s, yc + 7.2 * s],
                      outline=(*col, 255), width=max(1, int(1.4 * s)))
            d.ellipse([gx + 9 * s - 4.2 * s, yc - 4.2 * s, gx + 9 * s + 4.2 * s, yc + 4.2 * s],
                      outline=(*col, 255), width=max(1, int(1.4 * s)))
        elif kind == "ring":
            dot(d, gx, yc, 5.6 * s, col, True)
        elif kind == "triad":
            triad(d, gx, yc, col, False, 3.0 * s, 6.5 * s)
        elif kind == "dot":
            dot(d, gx, yc, 5 * s, col)
        elif kind == "dot_dim":
            dim = tuple(int(c * 0.55) for c in col)
            dot(d, gx, yc, 5 * s, dim)

    items = [
        ("粒子：亮实心小球（远侧 +d；L / R 同形）", "dot", LAYER_COL["e"]),
        ("反粒子：暗实心小球（近侧 −d；d ≤ R_k−D_k）", "dot_dim", LAYER_COL["e"]),
        ("夸克 ×3 色重数：三颗实心小球", "triad", LAYER_COL["u"]),
        ("零点：公共弦两端（γ / g 计数对应）", "dot", GOLD),
        ("中微子：ν_L / ν_R 贴零点（d ~ 10⁻⁵ c，放大示意）", "dot", LAYER_COL["nu"]),
    ]
    for label, kind, col in items:
        yc = ty + int(12 * s)
        legend_icon(kind, yc, col)
        text(d, (gx + int(28 * s), yc - int(11 * s)), label, fl, WHITE)
        ty += lh
    for i, (nm, col) in enumerate((("第 1 代圆", GEN_COL[1]), ("第 2 代圆", GEN_COL[2]), ("第 3 代圆", GEN_COL[3]))):
        cx = ix + i * int(176 * s)
        d.line([(cx, ty + int(9 * s)), (cx + int(24 * s), ty + int(9 * s))], fill=(*col, 255), width=max(2, int(4 * s)))
        text(d, (cx + int(32 * s), ty - int(3 * s)), nm, F(FONT_SYM, fs(17)), col)
    ty += int(40 * s)

    # ── 呈现参数 ────────────────────────────────────
    d.line([(ix, ty), (ix + iw, ty)], fill=(*FAINT, 70), width=1)
    ty += int(12 * s)
    text(d, (ix, ty), "呈现参数与约定", F(FONT_CJK, fs(23), 2), WHITE)
    ty += int(32 * s)
    fp = F(FONT_SYM, fs(16.5))
    for t in (
        "c = 2；方位角 φ = 0° / 120° / 240°（呈现约定）",
        "θ* = 57.930° / 26.159° / 5.911°（Zb036 §5）",
        "R/c = 1.8834 / 1.1141 / 1.0053",
        "D/c = 1.5960 / 0.4912 / 0.1035",
        "四点容量 (R−D)/c = 0.2874 / 0.6229 / 0.9018",
    ):
        text(d, (ix, ty), t, fp, DIM)
        ty += int(24 * s)
    ty += int(4 * s)
    for t in (
        "κ_s 取呈现值（I）：第 3 代点占第 3 代圆容量的",
        "95% / 55% / 75%（e / u / d），只为把各层分开；",
        "层内 d 比严格等于 √m 比，质量值的比例不变。",
    ):
        text(d, (ix, ty), t, fp, DIM)
        ty += int(24 * s)
    ty += int(6 * s)
    d.line([(ix, ty), (ix + iw, ty)], fill=(*FAINT, 70), width=1)
    ty += int(10 * s)
    text(d, (ix, ty), "质量档位", F(FONT_CJK, fs(21), 2), WHITE)
    ty += int(28 * s)
    fd = F(FONT_SYM, fs(16))
    for t in (
        "轻子 e：导（Zb039 命题 5.1 / Zb157）",
        "中微子 ν：导（Zb031 定理 2.4）；ν_R = 16 格补位",
        "u / d 型：拟 F（Zb160；3 参数对 3 质量）",
        "零点对应：Zb039 定理 2.3（计数对应）",
        "p · W · Z · H · n 不在三圆载体上（另有档位）",
    ):
        text(d, (ix, ty), t, fd, DIM)
        ty += int(23 * s)

    # ── 三维场景标注 ─────────────────────────────────
    flbl_h = F(FONT_CJK, fs(24), 2)
    flbl_s = F(FONT_SYM, fs(18))

    def callout(box, title, sub, col, target, anchor_from=None, sub2=None):
        x1, y1, x2, y2 = box
        rrect(d, box, fill=(8, 14, 30, 208), outline=(*col, 180), radius=int(14 * s))
        d.rounded_rectangle((x1, y1, x1 + int(5 * s), y2), radius=2, fill=(*col, 240))
        text(d, (x1 + int(16 * s), y1 + int(9 * s)), title, flbl_h, col)
        yy = y1 + int(44 * s)
        if sub:
            text(d, (x1 + int(16 * s), yy), sub, flbl_s, WHITE)
            yy += int(24 * s)
        if sub2:
            text(d, (x1 + int(16 * s), yy), sub2, F(FONT_SYM, fs(15)), DIM)
        if anchor_from is None:
            anchor_from = ((x1 + x2) // 2, (y1 + y2) // 2)
        leader(d, anchor_from, target, col, width=max(2, int(2 * s)))

    callout((int(746 * s), int(430 * s), int(1120 * s), int(568 * s)),
            "第 1 代圆", "R/c = 1.883 · 最大", GEN_COL[1],
            P("circle1_psi030"), anchor_from=(int(746 * s), int(500 * s)),
            sub2="轻质量落点挤在弦与零点旁")
    callout((int(1480 * s), int(548 * s), int(1790 * s), int(660 * s)),
            "第 2 代圆", "R/c = 1.114", GEN_COL[2],
            P("circle2_psi000"), anchor_from=(int(1790 * s), int(600 * s)), sub2="")
    callout((int(1510 * s), int(1006 * s), int(1838 * s), int(1136 * s)),
            "第 3 代圆", "R/c = 1.005", GEN_COL[3],
            P("circle3_psi210"), anchor_from=(int(1545 * s), int(1006 * s)), sub2="")
    zt = P("zero_top"); zb = P("zero_bot")
    callout((int(1036 * s), int(186 * s), int(1352 * s), int(310 * s)),
            "零点 γ · L 手侧", "公共弦端点（+z）", GOLD, zt,
            anchor_from=(int(1352 * s), int(250 * s)), sub2="ν_L 贴零点（放大示意）")
    callout((int(1056 * s), int(982 * s), int(1364 * s), int(1100 * s)),
            "零点 g · R 手侧", "公共弦端点（−z）", GOLD, zb,
            anchor_from=(int(1364 * s), int(1020 * s)), sub2="ν_R 贴零点（16 格补位）")
    cm = P("chord_mid")
    callout((int(1362 * s), int(676 * s), int(1484 * s), int(724 * s)),
            "公共弦", "", WHITE, cm, anchor_from=(int(1362 * s), int(700 * s)))

    out = Image.alpha_composite(base, ov).convert("RGB")
    out.save(RESULTS / "zb040_mass_circle_hero.png")
    print("→", RESULTS / "zb040_mass_circle_hero.png")


# ─────────────────────────────────────────────────────────────────────
#  分代细部（L / R 两套）
# ─────────────────────────────────────────────────────────────────────
BASE_P = {"nu": ["ν₁", "ν₂", "ν₃"], "e": ["e", "μ", "τ"], "u": ["u", "c", "t"], "d": ["d", "s", "b"]}
BASE_A = {"nu": ["ν̄₁", "ν̄₂", "ν̄₃"], "e": ["e⁺", "μ⁺", "τ⁺"], "u": ["ū", "c̄", "t̄"], "d": ["d̄", "s̄", "b̄"]}

# L 手标签盒左上角（1920×1080）；R 手 = 垂直镜像 y → H − y − 46
PANEL_LABELS_L = {
    1: {"nu": (1210, 176), "d": (1250, 262), "e": (1250, 350), "u": (1250, 438),
        "u_a": (548, 470), "e_a": (560, 600), "d_a": (536, 726), "nu_a": (920, 800)},
    2: {"nu": (1046, 168), "u": (1150, 292), "d": (1360, 224), "e": (1520, 322),
        "u_a": (548, 525), "d_a": (420, 624), "e_a": (286, 750), "nu_a": (840, 660)},
    3: {"nu": (700, 188), "u": (1030, 224), "d": (1520, 302), "e": (1520, 540),
        "u_a": (170, 400), "d_a": (92, 566), "e_a": (42, 800), "nu_a": (1040, 400)},
}
PANEL_ZERO_L = {1: (630, 410), 2: (690, 470), 3: (760, 470)}


def sym_for(layer, gen, hand, anti):
    base = (BASE_A if anti else BASE_P)[layer][gen - 1]
    s = f"{base}_{hand}"
    if layer in ("u", "d"):
        s += "×3"
    return s


def box_height_for(sym, mass, f_sym, f_mass):
    return 46


def compose_panel(k, hand):
    raw = Image.open(RESULTS / f"zb040_mass_circle_gen{k}_{hand}_raw.png")
    W, H = raw.size
    base = enhance_background(raw)
    ov = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    d = ImageDraw.Draw(ov)
    proj = json.loads((RESULTS / f"zb040_proj_panel{k}_{hand}.json").read_text(encoding="utf-8"))
    geo = CIRCLES[k - 1]

    def px_of(nx, ny):
        return (nx * W, (1 - ny) * H)

    # ── 标题区 ─────────────────────────────────────
    text(d, (56, 34), f"ZERO · 质量三圆 · 第 {k} 代 · {hand} 手", F(FONT_SYM, 21), CYAN)
    hand_txt = "L 手（+z 零点旁）" if hand == "L" else "R 手（-z 零点旁）"
    title = "第 %d 代圆 · %s" % (k, hand_txt)
    text(d, (54, 64), title, F(FONT_CJK, 44, 2), WHITE)
    sub = (f"θ* = {geo['theta_star_deg']:.3f}°   R/c = {geo['R_over_c']:.4f}   "
           f"D/c = {geo['D_over_c']:.4f}   四点容量 (R−D)/c = {geo['cap_R_minus_D']/C:.4f}")
    text(d, (58, 126), sub, F(FONT_SYM, 20), DIM)
    rrect(d, (W - 520, 22, W - 26, 196), fill=(4, 8, 20, 225),
          outline=(*FAINT, 70), radius=14, width=1)
    if hand == "L":
        tr = "L 手位（+z）：远侧粒子 L / 近侧反粒子 L 位"
    else:
        tr = "R 手位（−z）：远侧粒子 R / 近侧反粒子 R 位"
    text(d, (W - 56, 34), tr, F(FONT_SYM, 18), FAINT, anchor="ra")

    # 右上：本代四层质量（含 d/cap；底色已在上方画出）
    gens = sorted([st for st in STATES if st["gen"] == k], key=lambda z: ["nu", "e", "u", "d"].index(z["layer"]))
    fx = W - 56
    fy = 74
    text(d, (fx, fy), f"第 {k} 代四层质量", F(FONT_CJK, 23, 2), WHITE, anchor="ra")
    fy += 32
    for st in gens:
        col = LAYER_COL[st["layer"]]
        s2 = st["symbol"]
        cap = st["d_over_cap"] * 100
        capt = "贴零点" if st["layer"] == "nu" else f"d/cap {cap:.1f}%"
        text(d, (fx, fy), f"{s2}   {st['mass_text']}   · {capt}", F(FONT_SYM, 19), col, anchor="ra")
        fy += 28

    # ── 锚点（来自 Blender 投影） ──────────────────────
    anchors = {}
    for st in proj["states"]:
        if st["gen"] != k:
            continue
        layer = st["layer"]
        if layer == "nu":
            continue
        pkey = "far_plus" if hand == "L" else "far_minus"
        akey = "near_plus" if hand == "L" else "near_minus"
        pp = st["positions"][pkey]
        ap = st["positions"][akey]
        anchors[(layer, "particle")] = px_of(pp["x"], pp["y"])
        anchors[(layer, "anti")] = px_of(ap["x"], ap["y"])
    for rec in proj["nu_display"]:
        if rec["gen"] != k or rec["hand"] != hand:
            continue
        anchors[("nu", "particle" if rec["kind"] == "particle" else "anti")] = px_of(rec["x"], rec["y"])

    # ── 标签盒 ─────────────────────────────────────
    mass_by_layer = {st["layer"]: st["mass_text"] for st in STATES if st["gen"] == k}
    f_sym = F(FONT_SYM, 25)
    f_mass = F(FONT_SYM, 20)
    pad_x = 13
    bh = 46
    for layer in ("nu", "e", "u", "d"):
        col = LAYER_COL[layer]
        for kind, key, anti in (("particle", layer, False), ("anti", layer + "_a", True)):
            sym = sym_for(layer, k, hand, anti)
            mass = mass_by_layer[layer]
            if layer == "nu":
                mass = mass + "（贴零点）"
            anchor = anchors[(layer, kind)]
            bx, by = PANEL_LABELS_L[k][key]
            if hand == "R":
                by = H - by - bh
            w_sym = tw(d, sym, f_sym)
            w_mass = tw(d, mass, f_mass)
            bw = pad_x * 2 + w_sym + 10 + w_mass
            box = (bx, by, bx + bw, by + bh)
            rrect(d, box, fill=(8, 14, 30, 218), outline=(*col, 190), radius=11, width=2)
            d.rounded_rectangle((bx, by, bx + 4, by + bh), radius=2, fill=(*col, 255))
            text(d, (bx + pad_x, by + (bh - 25) // 2 - 1), sym, f_sym, col)
            text(d, (bx + pad_x + w_sym + 10, by + (bh - 20) // 2 + 1), mass, f_mass,
                 WHITE if not anti else (218, 230, 250))
            ax, ay = anchor
            cx_b = min(max(ax, bx), bx + bw)
            cy_b = min(max(ay, by), by + bh)
            if bx <= ax <= bx + bw and by <= ay <= by + bh:
                cx_b, cy_b = bx + bw / 2, by + bh / 2
            dx, dy = ax - cx_b, ay - cy_b
            L = math.hypot(dx, dy)
            if L > 16:
                ex, ey = ax - dx / L * 13, ay - dy / L * 13
            else:
                ex, ey = ax, ay
            leader(d, (cx_b, cy_b), (ex, ey), col, width=2, alpha=190)

    # ── 零点标注 ───────────────────────────────────
    zname = "zero_top" if hand == "L" else "zero_bot"
    zp = proj["points"][zname]
    zpx = px_of(zp["x"], zp["y"])
    zx, zy = PANEL_ZERO_L[k]
    if hand == "R":
        zy = H - zy - 40
    zlabel = "零点 γ" if hand == "L" else "零点 g"
    fz = F(FONT_SYM, 20)
    bw = 150
    box = (zx, zy, zx + bw, zy + 40)
    rrect(d, box, fill=(8, 14, 30, 210), outline=(*GOLD, 190), radius=10, width=2)
    d.ellipse([zx + 12, zy + 14, zx + 24, zy + 26], fill=(*GOLD, 255))
    text(d, (zx + 32, zy + 8), zlabel, fz, GOLD)
    leader(d, (zx + bw, zy + 20), (zpx[0] - 24, zpx[1] + 6), GOLD, width=2, alpha=170)

    # ── 页脚两条 ───────────────────────────────────
    d.rectangle((0, H - 100, W, H), fill=(3, 6, 14, 210))
    d.line([(0, H - 100), (W, H - 100)], fill=(*FAINT, 90), width=1)
    text(d, (56, H - 86),
         "实心小球 = 全部粒子：亮 = 粒子（+d），暗 = 反粒子（−d）；+z = L 手、−z = R 手 · 夸克三颗 ×3 色 · 紫 = 中微子（贴零点，放大示意）",
         F(FONT_SYM, 18), DIM)
    if hand == "L":
        nu_line = ("ν_L 在左手二重态 L=(ν_L,e_L) 内；ν_L–ν_R 在十六格载体上相邻（Dirac 边），"
                   "15 步相干相消（每步 2/9）→ m_ν = A²(2/9)¹⁵(0, 3−2√2, 1) = (0, 8.57, 49.95) meV（Zb031 §2）")
    else:
        nu_line = ("ν_R 是第 16 格补位：色单态、T₃=0、Q=0、无菌（Zb031 定理 1.2/推论 1.3）；"
                   "ν_R–ν_L 的 Dirac 边经 15 步相干相消（每步 2/9）给出 m_ν = A²(2/9)¹⁵(0, 3−2√2, 1) = (0, 8.57, 49.95) meV（§2 定理 2.4）")
    text(d, (56, H - 48), nu_line, F(FONT_SYM, 17), (224, 204, 255))

    out = Image.alpha_composite(base, ov).convert("RGB")
    p = RESULTS / f"zb040_mass_circle_gen{k}_{hand}.png"
    out.save(p)
    print("→", p)


def compose_sheet():
    """2 列（L | R）× 3 行（代 1–3）总览图：2560×2160。"""
    tw_, th_ = 1280, 720
    sheet = Image.new("RGB", (tw_ * 2, th_ * 3), (3, 6, 14))
    for row, k in enumerate((1, 2, 3)):
        for col, hand in enumerate(("L", "R")):
            im = Image.open(RESULTS / f"zb040_mass_circle_gen{k}_{hand}.png").convert("RGB")
            im = im.resize((tw_, th_), Image.LANCZOS)
            sheet.paste(im, (col * tw_, row * th_))
    d = ImageDraw.Draw(sheet)
    for x in (tw_,):
        d.line([(x, 0), (x, th_ * 3)], fill=(90, 120, 180), width=4)
    for y in (th_, th_ * 2):
        d.line([(0, y), (tw_ * 2, y)], fill=(90, 120, 180), width=4)
    out = RESULTS / "zb040_mass_circle_LR_sheet.png"
    sheet.save(out)
    print("→", out)


def main():
    compose_hero()
    for k in (1, 2, 3):
        for hand in ("L", "R"):
            compose_panel(k, hand)
    compose_sheet()


if __name__ == "__main__":
    main()
