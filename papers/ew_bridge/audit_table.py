#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""数值回归：从 ew_bridge.md 读表格里印出的数字，与按公式重算的值逐项比对。

判据：印出的数必须落在「重算值 ± 末位半个单位」内。这样
  · 打印时四舍五入不算错，
  · 用错 A^2、提前截断、抄错数字 都会被抓到（末位容差远小于 2e-6 这类偏差）。

另外核对：SU(5) 的迹与归一化、单圈跑动的四个数、公式 tag 的引用闭合。
"""
import re
import sys
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
MD = HERE / "ew_bridge.md"

PASS = 0
FAIL = 0
FAILS = []


def ok(name, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
    else:
        FAIL += 1
        FAILS.append(f"{name}  {detail}")
        print(f"FAIL  {name}  {detail}")


NUM = re.compile(r"([+-]?\d+(?:\.\d+)?)(?:\s*\\times\s*10\^\{?([+-]?\d+)\}?)?")


def parse_cell(cell):
    """返回 (value, 末位单位)；识别 $..$、\\times 10^{n}、\\%"""
    s = cell.strip().strip("$").strip()
    pct = "\\%" in s or s.endswith("%")
    m = NUM.search(s)
    if not m:
        return None, None
    mant, ex = m.group(1), m.group(2)
    v = float(mant)
    if ex is not None:
        v *= 10 ** int(ex)
    if pct:
        v /= 100.0
        unit = (10 ** int(ex) / 100.0) if ex is not None else 10 ** -(len(mant.split(".")[1]) if "." in mant else 0) / 100.0
    elif ex is not None:
        unit = 10 ** int(ex)
    else:
        dec = len(mant.split(".")[1]) if "." in mant else 0
        unit = 10 ** (-dec)
    return v, unit


def rows_of_table(md, header_contains):
    """把含指定表头的 markdown 表切成 [[cell,...], ...]（不含表头与分隔行）"""
    lines = md.split("\n")
    out = []
    for i, ln in enumerate(lines):
        if ln.startswith("|") and header_contains in ln:
            hdr = [c.strip() for c in ln.strip().strip("|").split("|")]
            j = i + 1
            if j < len(lines) and set(lines[j].replace("|", "").strip()) <= set("-: "):
                j += 1
            while j < len(lines) and lines[j].startswith("|"):
                out.append((hdr, [c.strip() for c in lines[j].strip().strip("|").split("|")]))
                j += 1
            break
    return out


md = MD.read_text(encoding="utf-8")

# ---------------- 重算 ----------------
A2 = 313.856                      # MeV，论文印出的质量单元
th0 = 2 * math.pi / 3 + 2 / 9
thk = math.pi / 12 - 2 / 9
Ms = [1 + math.sqrt(2) * math.cos(th0 + 2 * math.pi * k / 3) for k in range(3)]
m = [A2 * M * M for M in Ms]
q = A2 * math.sqrt(5) * thk ** 2
mp = 3 * A2 * (1 - math.sqrt(5) * thk ** 2)
gp = 6 * math.cos(math.pi / 12) ** 2 * (1 - math.sqrt(2) * thk ** 2)
ratio = Ms[0] ** 2 / (3 * (1 - math.sqrt(5) * thk ** 2))

PDG = {"m_e": 0.51099895, "m_mu": 105.6583755, "m_tau": 1776.86,
       "m_p": 938.27208816, "g_p": 5.5856946893}
PDG_RATIO = PDG["m_e"] / PDG["m_p"]
B_A_2H, B_A_PEAK = 1.1123, 8.7946

EXPECT = {
    "m_e": (m[0], (m[0] - PDG["m_e"]) / PDG["m_e"]),
    "m_mu": (m[1], (m[1] - PDG["m_mu"]) / PDG["m_mu"]),
    "m_tau": (m[2], (m[2] - PDG["m_tau"]) / PDG["m_tau"]),
    "m_p": (mp, (mp - PDG["m_p"]) / PDG["m_p"]),
    "g_p": (gp, (gp - PDG["g_p"]) / PDG["g_p"]),
    "m_e/m_p": (ratio, (ratio - PDG_RATIO) / PDG_RATIO),
    "1q_slot": (q, (q - B_A_2H) / B_A_2H),
    "8q_slot": (8 * q, (8 * q - B_A_PEAK) / B_A_PEAK),
}
KEY = {"$m_e$": "m_e", "$m_\\mu$": "m_mu", "$m_\\tau$": "m_tau", "$m_p$": "m_p",
       "$\\mathfrak g_p$": "g_p", "$m_e/m_p$": "m_e/m_p",
       "$1q_{\\rm slot}$": "1q_slot", "$8q_{\\rm slot}$": "8q_slot",
       "$m_e$ (MeV)": "m_e", "$m_\\mu$ (MeV)": "m_mu", "$m_\\tau$ (MeV)": "m_tau",
       "$m_p$ (MeV)": "m_p", "$1q_{\\rm slot}$ (MeV)": "1q_slot",
       "$8q_{\\rm slot}$ (MeV)": "8q_slot"}

print("—— 重算值 ——")
for k, (v, d) in EXPECT.items():
    print(f"  {k:9s} {v:.9g}   dev {d:+.3e}")

# 表 1：Quantity | Relation | Predicted | Rel. dev.
rows = rows_of_table(md, "| Quantity | Relation | Predicted | Rel. dev. |")
ok("Table 1 找到", len(rows) == 8, f"rows={len(rows)}")
for hdr, cells in rows:
    key = KEY.get(cells[0])
    if not key:
        ok(f"表1 行名可识别 {cells[0]}", False)
        continue
    pv, pu = parse_cell(cells[2])
    dv, du = parse_cell(cells[3])
    ev, ed = EXPECT[key]
    ok(f"表1 {key} 预测值", abs(pv - ev) <= pu / 2 * 1.0001, f"印 {pv:g} ≠ 算 {ev:.9g}")
    ok(f"表1 {key} 相对偏差", abs(dv - ed) <= du / 2 * 1.0001, f"印 {dv:+.2e} ≠ 算 {ed:+.2e}")

# §3.4：Lepton | Amplitude | m_k | PDG | Rel. dev.
rows = rows_of_table(md, "| Lepton | Amplitude $M_k$ | $m_k$ (MeV) | PDG [1] (MeV) | Rel. dev. |")
ok("§3.4 表找到", len(rows) == 3, f"rows={len(rows)}")
for i, (hdr, cells) in enumerate(rows):
    key = ["m_e", "m_mu", "m_tau"][i]
    av, au = parse_cell(cells[1])
    pv, pu = parse_cell(cells[2])
    dv, du = parse_cell(cells[4])
    ev, ed = EXPECT[key]
    ok(f"§3.4 {key} 振幅", abs(av - Ms[i]) <= au / 2 * 1.0001, f"印 {av} ≠ 算 {Ms[i]:.9g}")
    ok(f"§3.4 {key} 质量", abs(pv - ev) <= pu / 2 * 1.0001, f"印 {pv:g} ≠ 算 {ev:.9g}")
    ok(f"§3.4 {key} 偏差", abs(dv - ed) <= du / 2 * 1.0001, f"印 {dv:+.2e} ≠ 算 {ed:+.2e}")

# §5.2：Quantity | Predicted | Measured [1] | Rel. dev.
rows = rows_of_table(md, "| Quantity | Predicted | Measured [1] | Rel. dev. |")
ok("§5.2 表找到", len(rows) == 8, f"rows={len(rows)}")
for hdr, cells in rows:
    key = KEY.get(cells[0])
    if not key:
        ok(f"§5.2 行名可识别 {cells[0]}", False)
        continue
    pv, pu = parse_cell(cells[1])
    dv, du = parse_cell(cells[3])
    ev, ed = EXPECT[key]
    ok(f"§5.2 {key} 预测值", abs(pv - ev) <= pu / 2 * 1.0001, f"印 {pv:g} ≠ 算 {ev:.9g}")
    ok(f"§5.2 {key} 偏差", abs(dv - ed) <= du / 2 * 1.0001, f"印 {dv:+.2e} ≠ 算 {ed:+.2e}")

# ---------------- SU(5) 迹与归一化 ----------------
trY = 3 * (1 / 3) + 2 * (-1 / 2)
trY2 = 3 * (1 / 3) ** 2 + 2 * (-1 / 2) ** 2
trT32 = 2 * (1 / 2) ** 2
trQ2 = 3 * (1 / 3) ** 2 + 0 ** 2 + 1 ** 2
ok("tr Y = 0", abs(trY) < 1e-15, f"{trY}")
ok("tr T3^2 = 1/2", abs(trT32 - 0.5) < 1e-15, f"{trT32}")
ok("tr Q^2 = 4/3", abs(trQ2 - 4 / 3) < 1e-15, f"{trQ2}")
ok("trT3^2/trQ^2 = 3/8", abs(trT32 / trQ2 - 3 / 8) < 1e-15, f"{trT32/trQ2}")
ok("Y_GUT=sqrt(3/5)Y 时 trY_GUT^2 = trT3^2", abs((3 / 5) * trY2 - trT32) < 1e-15,
   f"{(3/5)*trY2} vs {trT32}")
ok("md 里归一化写的是 sqrt(3/5)（不是 sqrt(5/3)）",
   "Y_{\\rm GUT}=\\sqrt{3/5}\\,Y" in md,
   "正文仍写 sqrt(5/3)Y" if "sqrt{5/3}\\,Y" in md else "没找到该式")

# ---------------- 单圈跑动 ----------------
L = 25.4509
b = (41 / 10, -19 / 6, -7.0)
coef = (5 / 3 * b[0] + b[1]) * L / (2 * math.pi)
aU = (127.9 - coef) / (8 / 3)
a1 = aU + b[0] * L / (2 * math.pi)
a2 = aU + b[1] * L / (2 * math.pi)
a3 = aU + b[2] * L / (2 * math.pi)
sw2 = (3 / 5 / a1) / (3 / 5 / a1 + 1 / a2)
ok("alpha_U^-1 = 42.3929", abs(aU - 42.3929) < 5e-5, f"{aU:.4f}")
ok("alpha_1^-1 = 59.0005", abs(a1 - 59.0005) < 5e-5, f"{a1:.4f}")
ok("alpha_2^-1 = 29.5659", abs(a2 - 29.5659) < 5e-5, f"{a2:.4f}")
ok("sin^2 theta_W = 0.231164", abs(sw2 - 0.231164) < 5e-7, f"{sw2:.6f}")
ok("alpha_s = 0.071（SM 不统一）", abs(1 / a3 - 0.071) < 5e-4, f"{1/a3:.4f}")

# ---------------- 公式 tag：引用闭合 ----------------
tags = set(re.findall(r"\\tag\{([^}]+)\}", md))
refs = set(re.findall(r"\((\d+\.\d+[a-z]?)\)", md))
refs = {r for r in refs if re.match(r"^[1-9]\.", r)}
dangling = sorted(refs - tags)
ok("正文无悬空公式号", not dangling, f"悬空 {dangling}")
# 每节内序号连续
for sec in sorted({float(t.split(".")[0]) for t in tags}):
    nums = sorted(t for t in tags if t.startswith(f"{int(sec)}."))
    bases = []
    for t in nums:
        mm = re.match(r"^(\d+)\.(\d+)([a-z])?$", t)
        if mm:
            bases.append(int(mm.group(2)))
    gaps = sorted(set(range(1, max(bases) + 1)) - set(bases)) if bases else []
    ok(f"第 {int(sec)} 节公式号无缺口", not gaps, f"缺 {[f'{int(sec)}.{x}' for x in gaps]}")


# ---------------- md ↔ tex 表格数字一致 ----------------
tex = (HERE / "ew_bridge.tex").read_text(encoding="utf-8")
tex_rows = {}
for ln in tex.split("\n"):
    if " & " in ln and ln.strip().endswith("\\\\"):
        cells = [c.strip() for c in ln.strip().rstrip("\\\\").split("&")]
        if cells:
            tex_rows.setdefault(cells[0].strip(), []).append(cells)
nd = 0
for header in ("| Quantity | Relation | Predicted | Rel. dev. |",
               "| Lepton | Amplitude $M_k$ | $m_k$ (MeV) | PDG [1] (MeV) | Rel. dev. |",
               "| Quantity | Predicted | Measured [1] | Rel. dev. |"):
    for hdr, cells in rows_of_table(md, header):
        cands = tex_rows.get(cells[0].strip(), [])
        ok(f"md/tex 同步 {cells[0]}", bool(cands), "tex 里找不到该行")
        joined = [" & ".join(t) for t in cands]
        for c in cells[1:]:
            c2 = c.strip().strip("$").strip()
            if not re.search(r"\d", c2):
                continue
            nd += 1
            ok(f"md/tex 同步 {cells[0]} 的 {c2[:24]}", any(c2 in j for j in joined),
               f"md {c2!r} 不在 tex 的该行")

print(f"\n合计：PASS {PASS} ｜ FAIL {FAIL}")
if FAIL:
    print("失败项：")
    for f in FAILS:
        print("  -", f)
sys.exit(1 if FAIL else 0)
