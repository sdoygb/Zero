#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zdeps.py —— Zero 篇的结构化依赖图（前置声明 vs 正文引用）。

为什么要有它
------------
`zfind` 回答「库里有没有做过」，`struct_check` 查「引用的篇号在不在」。
两者都不回答**结构问题**：某篇靠什么（上游闭包）、改它会牵动谁（下游影响面）、
前置声明与正文引用差在哪。本工具把 311 篇的两类边抽成图：

  · declared —— 前言 `> 前置：`（Zb/Zd/Zs）或 `> 依据：`（Zc）里写的篇号
                （作者声明「读之前要先读」/「本文的根据」）；
  · cited    —— 正文里出现的篇号（实际使用；不含前言块自身）；
  · use / contrast —— cited 的语义细分：同一句里带显式对照标记
                （`与 X … 矛盾/冲突/相反/对照`、`X … 不适用`、`与 X … 不同对象`、
                `不同于/区别于 X`）的记为 contrast，其余记 use。
                这是**高精度、低召回**的启发式：只认显式标记，`反例支` 这类
                篇内命名分支不算；样例见 `audit`，可人工核对。

两种声明/引用边分开保留：`cited - declared` 是**提示**（正文用到了但没登记为前置），
不是缺陷；`declared - cited` 通常只是阅读顺序说明。

Lean 覆盖：扫描 `ZeroLean/Zero/ZbNNN_*.lean` 里 `zbNNN_*` 定理，并读
`_staging/FORMALIZATION_COVERAGE_Zb.md` 的状态（①已证／②具名输入／③数值／⏳待形式化）。
只覆盖 Zb；Zc/Zd/Zs 不进 Lean。

  python3 tools/zdeps.py stats
  python3 tools/zdeps.py upstream Zb173 --depth 3
  python3 tools/zdeps.py upstream Zb005 --edges use
  python3 tools/zdeps.py downstream Zb005 --depth 2
  python3 tools/zdeps.py audit
  python3 tools/zdeps.py ... --json     # 给 DSH 插件用

只在库根 `Z*.md`（正式篇）上建图；`notes/` 与 `_staging` 不参与结构判定
（覆盖账只作为 Lean 状态的来源读）。
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from collections import Counter, deque
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ID_RE = re.compile(r"(?<![A-Za-z0-9])(Z[bcds]\d{3})(?!\d)")
FRONT_RE = re.compile(r"^>\s*(前置|依据)[:：]\s*(.+)$", re.M)
H1_RE = re.compile(r"^#\s*(Z[bcds]\d{3})\s*[·:：]\s*(.+)$", re.M)
PREREQ_MAX_DEPTH = 6
AUDIT_TOP = 10
LEAN_DIR = Path("ZeroLean") / "Zero"
COVERAGE_REL = Path("_staging") / "FORMALIZATION_COVERAGE_Zb.md"
THEOREM_RE = re.compile(r"^\s*(?:theorem|lemma)\s+(zb\d{3}_[A-Za-z0-9_']*)", re.M)
OPEN_RE = re.compile(r"^##\s+.*开放", re.M)
INPUT_RE = re.compile(r"^>\s*输入分类[:：]\s*(.+)$", re.M)
# 对照标记：只认「ID 与标记在同一个短窗口里」的显式写法（高精度，低召回）
CONTRAST_RULES = (
    ("不适用", r"{id}[^。；，|]{{0,14}}(?:不适用|不能推广|不可推广)"),
    ("矛盾/相反", r"(?:与|和|同)\s*{id}[^。；，|]{{0,18}}(?:矛盾|冲突|相反|相悖)"),
    ("对照", r"(?:与|和|同)\s*{id}[^。；，|]{{0,18}}对照"),
    ("不同对象", r"(?:与|和|同)\s*{id}[^。；，|]{{0,14}}(?:不同对象|不同量|不同层|不同结构|不同含义)"),
    ("不同对象", r"{id}[^。；，|]{{0,10}}(?:不同对象|不同量|不同层|不同结构|不同含义|不是同一(?:对象|量|层|结构|概念))"),
    ("区别于", r"(?:不同于|区别于)\s*{id}"),
)
NEG_CONTRAST_RE = re.compile(r"(?:不|无|并非|并不|没有)\s*(?:矛盾|冲突|相悖)")
# 句级预筛：句子里没有任何标记词就不必逐篇号跑规则（大多数句子走这条快路）
QUICK_MARK_RE = re.compile(r"不适用|不能推广|不可推广|矛盾|冲突|相反|相悖|对照|不同对象|不同量|"
                           r"不同层|不同结构|不同含义|不同于|区别于|不是同一")


def apply_vault(vault):
    """把语料根切到 vault（`--vault` 或环境变量 ZERO_VAULT）。"""
    global ROOT
    if not vault:
        return
    new = Path(vault).expanduser().resolve()
    if not new.is_dir():
        raise SystemExit("--vault 不是目录：%s" % new)
    ROOT = new


class Piece(object):
    __slots__ = ("pid", "title", "path", "declared", "cited", "has_front", "front_kind",
                 "use_seen", "contrast", "contrast_hits", "text", "has_open", "inputs")

    def __init__(self, pid, title, path):
        self.pid = pid
        self.title = title
        self.path = path
        self.declared = set()
        self.cited = set()
        self.has_front = False
        self.front_kind = ""
        self.use_seen = set()
        self.contrast = {}
        self.contrast_hits = 0
        self.text = ""
        self.has_open = False
        self.inputs = ""


def _body(text):
    """正文 = 第一个 `## ` 节起（前言块整块排除，正文里的引用块照收）。

    兜底：没有 `## ` 时只剥掉开头连续的 `#`／`>`／空行（前言块），
    正文里引用块中的篇号仍是引用。
    """
    m = re.search(r"^## ", text, re.M)
    if m:
        return text[m.start():]
    lines = text.splitlines()
    i = 0
    while i < len(lines) and (lines[i].startswith("#") or lines[i].startswith(">") or not lines[i].strip()):
        i += 1
    return "\n".join(lines[i:])


# ── 引用的语义细分（高精度，低召回）────────────────────────────

_RULE_CACHE = {}


def _rules_for(dst):
    """把规则模板里的 {id} 换成具体篇号；按篇号缓存编译结果。"""
    rules = _RULE_CACHE.get(dst)
    if rules is None:
        d = re.escape(dst)
        rules = [(name, re.compile(tpl.format(id=d))) for name, tpl in CONTRAST_RULES]
        _RULE_CACHE[dst] = rules
    return rules


def classify_sentence(pid, sentence):
    """一句里哪些目标篇号带显式对照标记。返回 {dst: (规则名, 片段)}。"""
    out = {}
    for m in ID_RE.finditer(sentence):
        dst = m.group(1)
        if dst == pid or dst in out:
            continue
        s = max(0, m.start() - 60)
        e = min(len(sentence), m.end() + 60)
        win = sentence[s:e]
        for name, rx in _rules_for(dst):
            mm = rx.search(win)
            if not mm:
                continue
            if NEG_CONTRAST_RE.search(mm.group(0)):  # 「不矛盾」「并不冲突」不算
                continue
            out[dst] = (name, sentence.strip()[:160])
            break
    return out


def scan_citations(pid, body):
    """逐行、逐单元格、逐句扫描正文。返回 (use_seen, contrast, contrast_hits)。

    表格按 `|` 切单元格，避免行首的「反例」标签漂到相邻单元格的引用上；
    标题行不参与（标题里的篇号只作导航）。
    """
    use_seen = set()
    contrast = {}
    hits = 0
    for line in body.splitlines():
        if line.lstrip().startswith("#"):
            continue
        for cell in line.split("|"):
            for sent in re.split(r"(?<=[。；！？])", cell):
                ids = set(ID_RE.findall(sent)) - {pid}
                if not ids:
                    continue
                if not QUICK_MARK_RE.search(sent):
                    use_seen |= ids
                    continue
                found = classify_sentence(pid, sent)
                for dst, (rule, snippet) in found.items():
                    contrast.setdefault(dst, {"rule": rule, "snippet": snippet})
                    hits += 1
                for dst in ids - set(found):
                    use_seen.add(dst)
    return use_seen, contrast, hits


def load(vault=None):
    """读库根所有正式篇，返回 {篇号: Piece}。"""
    root = Path(vault).expanduser().resolve() if vault else ROOT
    pieces = {}
    for p in sorted(root.glob("Z*.md")):
        m = re.match(r"(Z[bcds]\d{3})_", p.name)
        if not m:
            continue
        pid = m.group(1)
        text = p.read_text(encoding="utf-8", errors="ignore")
        h1 = H1_RE.search(text)
        title = h1.group(2).strip() if h1 else p.stem[len(pid) + 1:]
        pc = Piece(pid, title, p.name)
        fm = FRONT_RE.search(text)
        if fm:
            pc.has_front = True
            pc.front_kind = fm.group(1)
            pc.declared = set(ID_RE.findall(fm.group(2))) - {pid}
        pc.text = text
        pc.has_open = bool(OPEN_RE.search(text))
        m_in = INPUT_RE.search(text)
        pc.inputs = m_in.group(1).strip() if m_in else ""
        body = _body(text)
        pc.cited = set(ID_RE.findall(body)) - {pid}
        pc.use_seen, pc.contrast, pc.contrast_hits = scan_citations(pid, body)
        pieces[pid] = pc
    return pieces


# ── Lean 覆盖 ────────────────────────────────────────────────

def load_lean(root=None):
    """扫描 kernel 定理与覆盖账：{theorems: {pid: n}, modules: {pid: [file]}, status: {pid: 状态}}。"""
    root = Path(root) if root else ROOT
    theorems = {}
    modules = {}
    ldir = root / LEAN_DIR
    if ldir.is_dir():
        for f in sorted(ldir.glob("Zb[0-9][0-9][0-9]_*.lean")):
            pid = "Zb" + f.name[2:5]
            txt = f.read_text(encoding="utf-8", errors="ignore")
            theorems[pid] = theorems.get(pid, 0) + len(THEOREM_RE.findall(txt))
            modules.setdefault(pid, []).append(f.name)
    status = {}
    cov = root / COVERAGE_REL
    if cov.exists():
        for line in cov.read_text(encoding="utf-8", errors="ignore").splitlines():
            parts = [x.strip() for x in line.split("|")]
            if len(parts) >= 5 and re.match(r"^Zb\d{3}$", parts[1]):
                status[parts[1]] = parts[3]
    return {"theorems": theorems, "modules": modules, "status": status}


def lean_summary(lean):
    """Lean 覆盖的汇总（给 stats/audit 用）。"""
    th = lean["theorems"]
    st = lean["status"]
    tally = {}
    for s in st.values():
        key = s[:1]
        tally[key] = tally.get(key, 0) + 1
    return {
        "theorems": sum(th.values()),
        "modules": sum(len(v) for v in lean["modules"].values()),
        "covered": sum(1 for n in th.values() if n > 0),
        "covered_ids": sorted(p for p, n in th.items() if n > 0),
        "status_tally": tally,
    }


# ── 图与闭包 ─────────────────────────────────────────────────

def edge_map(pieces, kind):
    """kind: declared | cited | use | contrast | contrast_only | union。返回 {src: set(dst)}。"""
    out = {}
    for pid, pc in pieces.items():
        if kind == "declared":
            out[pid] = set(pc.declared)
        elif kind == "cited":
            out[pid] = set(pc.cited)
        elif kind == "use":
            # 声明边也是「正面使用」：作者声明的前置即使正文只在对照片段里出现，也算依赖
            out[pid] = set(pc.declared) | (set(pc.cited) - (set(pc.contrast) - pc.use_seen))
        elif kind == "contrast":
            out[pid] = set(pc.contrast)
        elif kind == "contrast_only":
            out[pid] = set(pc.contrast) - pc.use_seen - set(pc.declared)
        else:
            out[pid] = set(pc.declared) | set(pc.cited)
    return out


def reverse_map(pieces, kind):
    rev = {pid: set() for pid in pieces}
    for src, dsts in edge_map(pieces, kind).items():
        for d in dsts:
            if d in rev:
                rev[d].add(src)
    return rev


def closure(start, graph, max_depth):
    """BFS 分层闭包。start 自身在 depth 0。"""
    levels = {0: [start]}
    seen = {start}
    frontier = [start]
    for d in range(1, max_depth + 1):
        nxt = []
        for u in sorted(frontier):
            for v in sorted(graph.get(u, ())):
                if v not in seen:
                    seen.add(v)
                    nxt.append(v)
        if not nxt:
            break
        levels[d] = sorted(nxt)
        frontier = nxt
    return levels


def find_cycles(pieces):
    """只在 declared 边上找环（前置关系应当无环）。返回环列表（每环为篇号序列）。"""
    graph = edge_map(pieces, "declared")
    WHITE, GREY, BLACK = 0, 1, 2
    color = {pid: WHITE for pid in graph}
    stack = []
    cycles = []

    def dfs(u):
        color[u] = GREY
        stack.append(u)
        for v in sorted(graph.get(u, ())):
            if v not in graph:
                continue
            if color[v] == GREY:
                i = stack.index(v)
                cycles.append(stack[i:] + [v])
            elif color[v] == WHITE:
                dfs(v)
        stack.pop()
        color[u] = BLACK

    for pid in sorted(graph):
        if color[pid] == WHITE:
            dfs(pid)
    return cycles


# ── 锚点登记 ────────────────────────────────────────────────

CONST_REL = Path("_staging") / "constants.json"


def load_constants(root=None):
    root = Path(root) if root else ROOT
    path = root / CONST_REL
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def constants_report(pieces, root=None, full=False):
    """校验登记行，并抓同一数量的各种数值写法。只覆盖已登记行。"""
    root = Path(root) if root else ROOT
    reg = load_constants(root)
    if reg is None:
        return {"ok": False, "error": "缺或读不动 %s" % (root / CONST_REL), "data": None, "text": ""}
    rows = []
    n_bad = 0
    n_var = 0
    for row in reg.get("rows", []):
        rid = str(row.get("id", ""))
        val = str(row.get("value", ""))
        pid = str(row.get("defined_in", ""))
        try:
            tol = float(row.get("tolerance") or 0.001)
        except (TypeError, ValueError):
            tol = 0.001
        info = {"id": rid, "value": val, "unit": row.get("unit", ""),
                "status": row.get("status", ""), "defined_in": pid,
                "forms": [], "problems": [], "ok": True}
        if pid not in pieces:
            info["ok"] = False
            info["problems"].append("定义篇不存在：%s" % pid)
        elif val and val not in pieces[pid].text:
            info["ok"] = False
            info["problems"].append("定义篇（%s）未见该值" % pid)
        scan = row.get("scan")
        if scan:
            try:
                rx = re.compile(str(scan))
            except re.error as e:
                info["ok"] = False
                info["problems"].append("scan 正则错：%s" % e)
                rx = None
            if rx is not None:
                forms = {}
                for spid, pc in pieces.items():
                    for m in rx.finditer(pc.text):
                        s = m.group(1) if m.groups() else m.group(0)
                        forms.setdefault(s, set()).add(spid)
                ref = _num(val)
                for s in sorted(forms, key=lambda x: (-len(forms[x]), x)):
                    x = _num(s)
                    if ref is None or x is None:
                        cls = "n/a"
                    elif x == ref:
                        cls = "同值"
                    elif abs(x - ref) <= abs(ref) * tol:
                        cls = "近值"
                    else:
                        cls = "超差"
                    if cls == "超差":
                        info["ok"] = False
                        info["problems"].append("超出容差的写法：%s" % s)
                    info["forms"].append({"form": s, "n": len(forms[s]),
                                          "pieces": sorted(forms[s]), "class": cls})
                if len(forms) > 1:
                    n_var += 1
        if not info["ok"]:
            n_bad += 1
        rows.append(info)
    lines = ["锚点登记：%d 行（%s；只覆盖已登记行，不声称全库符号一致）" % (len(rows), CONST_REL)]
    for r in rows:
        flag = "OK" if r["ok"] else "!!"
        head = "[%s] %s = %s %s（%s，%s）" % (
            flag, r["id"], r["value"], r["unit"], r["defined_in"], r["status"])
        if r["forms"]:
            head += "；写法 " + "、".join("%s（%d 篇）" % (f["form"], f["n"]) for f in r["forms"][:6])
        lines.append(head)
        for p in r["problems"]:
            lines.append("     - %s" % p)
        if full:
            for f in r["forms"]:
                tail = "、".join(f["pieces"][:6]) + (" …" if len(f["pieces"]) > 6 else "")
                lines.append("       %s [%s] %d 篇：%s" % (f["form"], f["class"], len(f["pieces"]), tail))
    lines.append("汇总：%d 行有非规范/缺失项；%d 行存在多种写法" % (n_bad, n_var))
    return {"ok": n_bad == 0, "error": "",
            "data": {"registry": str(CONST_REL), "rows": rows,
                     "problems": n_bad, "variant_rows": n_var},
            "text": "\n".join(lines)}


# ── 增量变更与影响域 ────────────────────────────────────────

STATE_REL = Path("_staging") / "zdeps_state.json"
EQ_RE = re.compile(r"\$\$(.*?)\$\$|\$([^$\n]+)\$", re.DOTALL)
SCRIPT_FRONT_RE = re.compile(r"^>\s*关联脚本[:：]\s*(.+)$", re.M)
VERIFY_COMMENT_RE = re.compile(r"<!--\s*verify:\s*([^>]+?)\s*-->")


def _now():
    return datetime.now().isoformat(timespec="seconds")


def _formula_blob(text):
    """所有 LaTeX 公式的归一化拼接（只去空白，不做语义化简）。"""
    parts = []
    for m in EQ_RE.finditer(text):
        parts.append((m.group(1) or m.group(2) or "").strip())
    return re.sub(r"\s+", "", "|".join(parts))


def _piece_hashes(pc):
    md = hashlib.sha256(pc.text.replace("\r\n", "\n").encode("utf-8")).hexdigest()[:16]
    eq = hashlib.sha256(_formula_blob(pc.text).encode("utf-8")).hexdigest()[:16]
    return md, eq


def _scripts_of(pc):
    """关联脚本：前言 `> 关联脚本：` 里的反引号名，加正文 `<!-- verify: ... -->`。"""
    out = []
    m = SCRIPT_FRONT_RE.search(pc.text)
    if m:
        out += re.findall(r"`([^`]+)`", m.group(1))
        if not out:
            out += [x.strip() for x in re.split(r"[、,，;；]", m.group(1)) if x.strip()]
    out += [x.strip() for x in VERIFY_COMMENT_RE.findall(pc.text)]
    return sorted({x for x in out if x})


FENCE_RE = re.compile(r"```.*?```", re.DOTALL)
INLINE_CODE_RE = re.compile(r"`[^`]*`")
MATH_SPAN_RE = re.compile(r"\$\$.*?\$\$|\$[^$\n]*\$", re.DOTALL)
URL_RE = re.compile(r"https?://\S+|\]\([^)]*\)")
NUM_RE = re.compile(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?(?![\w.])")
ASSUMPTION_RE = re.compile(r"假设|假定|仅当|当且仅当|边界条件|前提条件|适用条件")


def _text_numbers(text):
    """正文里的数值字面量（去掉代码块、行内代码、公式、URL）；公式归 eq_hash 管。"""
    t = FENCE_RE.sub(" ", text)
    t = INLINE_CODE_RE.sub(" ", t)
    t = URL_RE.sub(" ", t)
    t = MATH_SPAN_RE.sub(" ", t)
    out = set()
    for m in NUM_RE.finditer(t):
        raw = m.group(0)
        try:
            x = float(raw)
        except ValueError:
            continue
        if abs(x) < 1e-12:
            continue
        is_int = "." not in raw and "e" not in raw.lower()
        if is_int and 1900 <= abs(x) <= 2100:  # 年份
            continue
        if "." in raw or "e" in raw.lower() or abs(x) >= 1000:
            out.add(round(x, 12))
    return sorted(out)


def _anchor_candidates(nums, rows):
    """新出现的数里，与已登记锚点「近而不等」的候选（只报告，不判错）。"""
    out = []
    for x in nums:
        best = None
        for r in rows:
            try:
                v = float(r.get("value", ""))
            except (TypeError, ValueError):
                continue
            if v == 0:
                continue
            rel = abs(x - v) / abs(v)
            tol = float(r.get("tolerance", 0.001) or 0.001)
            if best is None or rel < best[0]:
                best = (rel, r.get("id", "?"), v, tol)
        if best and best[0] <= max(5 * best[3], 0.002):
            if best[0] > best[3]:
                out.append({"num": x, "anchor": best[1], "canon": best[2],
                            "rel": round(best[0], 6)})
    return out


SECTION_SPLIT_RE = re.compile(r"(?=^##\s+)", re.M)


def _sections(text):
    """按 `## ` 切节；sid 用标题文本哈希（稳定，不随插入漂移）。"""
    out = []
    for sec in SECTION_SPLIT_RE.split(text):
        if not sec.startswith("## "):
            continue
        head = sec.splitlines()[0].lstrip("# ").strip()
        sid = hashlib.sha256(head.encode("utf-8")).hexdigest()[:8]
        out.append({"sid": sid, "heading": head[:80],
                    "md": hashlib.sha256(sec.replace("\r\n", "\n").encode("utf-8")).hexdigest()[:8],
                    "eq": hashlib.sha256(_formula_blob(sec).encode("utf-8")).hexdigest()[:8]})
    return out


def _assumption_hits(text, headings):
    """改动章节里出现「假设/仅当/边界条件」等词 → 返回这些章节标题。"""
    hits = []
    for sec in SECTION_SPLIT_RE.split(text):
        if not sec.startswith("## "):
            continue
        head = sec.splitlines()[0].lstrip("# ").strip()[:80]
        if head in headings and ASSUMPTION_RE.search(sec):
            hits.append(head)
    return hits[:8]


def _section_changes(old, new):
    old = {s["sid"]: s for s in (old or [])}
    new = {s["sid"]: s for s in (new or [])}
    formula, text, added, removed = [], [], [], []
    for sid, cur in new.items():
        if sid not in old:
            added.append(cur["heading"])
        elif cur.get("eq") != old[sid].get("eq"):
            formula.append(cur["heading"])
        elif cur.get("md") != old[sid].get("md"):
            text.append(cur["heading"])
    for sid, cur in old.items():
        if sid not in new:
            removed.append(cur["heading"])
    return {"formula": formula[:8], "text": text[:8], "added": added[:8], "removed": removed[:8]}


LEAN_DIR = Path("ZeroLean") / "Zero"


def _lean_hashes():
    """ZeroLean 的 .lean 文件哈希（相对库根 → 12 位 sha）。"""
    d = ROOT / LEAN_DIR
    if not d.is_dir():
        return {}
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()[:12]
            for p in sorted(d.glob("*.lean"))}


def _lean_pieces(files):
    out = set()
    for f in files:
        m = re.match(r"(Z[bcds]\d{3})_", Path(f).name)
        if m:
            out.add(m.group(1))
    return sorted(out)


def _load_state(root):
    p = Path(root) / STATE_REL
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def _save_state(root, state):
    p = Path(root) / STATE_REL
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")


SRC_ROOTS = ("ZeroGPU/src", "Zero261114/src", "Zero261117/src", "Zero261115/src", "tools")
# 合并库后 Zc/Zd/Zs 的 src 仍在库根的兄弟目录里，名字里已带 src/ 前缀
SIBLING_ROOTS = ("Zero261114", "Zero261115", "Zero261117")


def _resolve_script(name):
    """把脚本名解析成库内路径：绝对、库根相对、或 SRC_ROOTS 里的裸名。"""
    p = Path(name)
    if p.is_absolute():
        return p if p.exists() else None
    cand = ROOT / name
    if cand.exists():
        return cand
    for root in SRC_ROOTS:
        q = ROOT / root / name
        if q.exists():
            return q
    for sib in SIBLING_ROOTS:
        q = ROOT.parent / sib / name
        if q.exists():
            return q
    return None


def _run_bound_script(pid, name, timeout):
    """跑一次绑定脚本；只报退出码与尾部，不判成败（FAIL 可能是判定）。"""
    path = _resolve_script(name)
    if path is None:
        return {"piece": pid, "script": name, "missing": True, "exit": None, "tail": ""}
    try:
        p = subprocess.run([sys.executable, str(path)], cwd=str(ROOT),
                           capture_output=True, text=True, timeout=max(5, min(300, int(timeout))))
        out = (p.stdout or "") + (p.stderr or "")
        return {"piece": pid, "script": name, "missing": False, "exit": p.returncode,
                "tail": out.strip()[-1200:]}
    except subprocess.TimeoutExpired:
        return {"piece": pid, "script": name, "missing": False, "exit": None, "tail": "超时"}


def cmd_sync(pieces, args):
    """比对当前篇内容与状态基线：公式改动 → stale 并沿反向图扩散。"""
    root = ROOT
    state = _load_state(root)
    now = _now()
    if state is None:
        state = {"version": 1, "baseline_at": now, "last_sync": now,
                 "pieces": {}, "events": []}
        for pid in sorted(pieces):
            md, eq = _piece_hashes(pieces[pid])
            state["pieces"][pid] = {"status": "baseline", "md_hash": md, "eq_hash": eq,
                                    "base_eq": eq,
                                    "nums": _text_numbers(pieces[pid].text),
                                    "scripts": _scripts_of(pieces[pid]),
                                    "sections": _sections(pieces[pid].text)}
        state["lean"] = _lean_hashes()
        _save_state(root, state)
        text = "已建立基线：%d 篇（%s）" % (len(pieces), STATE_REL)
        return {"ok": True, "mode": "sync", "error": "", "text": text,
                "data": {"baseline": True, "pieces": len(pieces), "changed_formula": [],
                         "changed_text": [], "new": [], "missing": [], "impacted": []}}

    edges = edge_map(pieces, args.edges)
    rev = {}
    for src, dsts in edges.items():
        for d in dsts:
            rev.setdefault(d, set()).add(src)

    changed_eq, changed_text, new, removed = [], [], [], []
    for pid in sorted(pieces):
        pc = pieces[pid]
        md, eq = _piece_hashes(pc)
        scripts = _scripts_of(pc)
        prev = state["pieces"].get(pid)
        if prev is None:
            state["pieces"][pid] = {"status": "new", "md_hash": md, "eq_hash": eq,
                                    "scripts": scripts, "changed_at": now}
            new.append(pid)
            continue
        if eq != prev.get("eq_hash"):
            changed_eq.append(pid)
            secs = _sections(pc.text)
            changes = _section_changes(prev.get("sections"), secs)
            nums = _text_numbers(pc.text)
            nums_added = sorted(set(nums) - set(prev.get("nums") or []))
            nums_removed = sorted(set(prev.get("nums") or []) - set(nums))
            base_eq = prev.get("base_eq", prev.get("eq_hash"))
            hits = _assumption_hits(pc.text, changes["formula"] + changes["added"])
            entry = {"status": "stale", "md_hash": md, "eq_hash": eq,
                     "base_eq": base_eq,
                     "eq_old": prev.get("eq_hash"), "eq_new": eq,
                     "nums": nums,
                     "changed_numbers": {"added": nums_added[:20], "removed": nums_removed[:20],
                                         "candidates": _anchor_candidates(nums_added, (load_constants() or {"rows": []})["rows"])[:10]},
                     "scripts": scripts, "changed_at": now,
                     "sections": secs, "changed_sections": changes,
                     "assumption_hits": hits,
                     "stale_from": [pid]}
            if eq == base_eq and prev.get("eq_hash") != base_eq:
                entry["reverted"] = True
            state["pieces"][pid] = entry
        elif md != prev.get("md_hash"):
            changed_text.append(pid)
            # 已经是 stale 的篇不会被一次文本改动「洗白」；原来 edited 的仍是 edited
            keep_stale = prev.get("status") == "stale"
            status = "stale" if (args.propagate_text or keep_stale) else "edited"
            secs = _sections(pc.text)
            changes = _section_changes(prev.get("sections"), secs)
            hits = _assumption_hits(pc.text, changes["text"] + changes["added"])
            nums = _text_numbers(pc.text)
            nums_added = sorted(set(nums) - set(prev.get("nums") or []))
            nums_removed = sorted(set(prev.get("nums") or []) - set(nums))
            entry = {"status": status, "md_hash": md, "eq_hash": eq,
                     "base_eq": prev.get("base_eq", prev.get("eq_hash")),
                     "nums": nums,
                     "changed_numbers": {"added": nums_added[:20], "removed": nums_removed[:20],
                                         "candidates": _anchor_candidates(nums_added, (load_constants() or {"rows": []})["rows"])[:10]},
                     "scripts": scripts, "changed_at": now, "sections": secs,
                     "changed_sections": changes, "assumption_hits": hits}
            if eq == prev.get("base_eq", prev.get("eq_hash")) and prev.get("eq_hash") != prev.get("base_eq", prev.get("eq_hash")):
                entry["reverted"] = True
            if status == "stale":
                entry["stale_from"] = prev.get("stale_from") or [pid]
            state["events"].append({"at": now, "type": "text", "piece": pid})
            state["pieces"][pid] = entry
        else:
            prev["scripts"] = scripts
            prev["md_hash"] = md
            prev["eq_hash"] = eq
            prev["sections"] = _sections(pc.text)
            prev["nums"] = _text_numbers(pc.text)
            prev.setdefault("base_eq", eq)

    for pid in sorted(set(state["pieces"]) - set(pieces)):
        state["pieces"][pid]["status"] = "missing"
        state["pieces"][pid]["changed_at"] = now
        removed.append(pid)

    roots = list(changed_eq) + (list(changed_text) if args.propagate_text else [])
    impacted = []
    if roots:
        seen = set(roots)
        depth = {r: 0 for r in roots}
        q = deque(roots)
        while q:
            u = q.popleft()
            if depth[u] >= args.depth:
                continue
            for v in sorted(rev.get(u, ())):
                if v in seen:
                    continue
                seen.add(v)
                depth[v] = depth[u] + 1
                q.append(v)
                impacted.append(v)
                st = state["pieces"].setdefault(v, {"status": "stale", "md_hash": "", "eq_hash": ""})
                st["status"] = "stale"
                st["stale_at"] = now
                src = st.get("stale_from", [])
                if u not in src:
                    src.append(u)
                st["stale_from"] = src[-3:]

    lean_now = _lean_hashes()
    lean_changed = []
    if "lean" in state:
        old_lean = state.get("lean", {})
        files_changed = (sorted(set(lean_now) - set(old_lean)) +
                         sorted(f for f in old_lean if f in lean_now and old_lean[f] != lean_now[f]) +
                         sorted(set(old_lean) - set(lean_now)))
        if files_changed:
            lean_pids = _lean_pieces(files_changed)
            for pid in lean_pids:
                if pid in state["pieces"]:
                    state["pieces"][pid]["lean_stale"] = True
            lean_changed = lean_pids
            state["events"].append({"at": now, "type": "lean",
                                    "files": files_changed[:50], "pieces": lean_pids})
    state["lean"] = lean_now

    run_results = []
    run_scope = getattr(args, "run_scope", "roots")
    if getattr(args, "run", False):
        if run_scope == "stale":
            targets = sorted(p for p, v in state["pieces"].items()
                             if v.get("status") == "stale" and p in pieces and _scripts_of(pieces[p]))
        else:
            targets = [p for p in roots if p in pieces and _scripts_of(pieces[p])]
        targets = targets[:max(1, min(20, getattr(args, "run_max", 5)))]
        for pid in targets:
            for name in _scripts_of(pieces[pid]):
                run_results.append(_run_bound_script(pid, name, args.run_timeout))
        state["events"].append({"at": now, "type": "run", "results": run_results})

    state["last_sync"] = now
    state["events"] = state["events"][-200:]
    _save_state(root, state)

    stale_total = sum(1 for v in state["pieces"].values() if v.get("status") == "stale")
    lines = [
        "变更同步（%s，edges=%s，深度≤%d）" % (STATE_REL, args.edges, args.depth),
        "公式改动 %d 篇%s；文本改动 %d 篇%s；新增 %d；缺失 %d" % (
            len(changed_eq), ("：" + "、".join(changed_eq[:8])) if changed_eq else "",
            len(changed_text), ("（未传播，--propagate-text 可传播）" if changed_text and not args.propagate_text else ""),
            len(new), len(removed)),
        "影响域：%d 篇下游%s" % (len(impacted), ("：" + "、".join(impacted[:15]) + (" …" if len(impacted) > 15 else "")) if impacted else ""),
        "stale 总计：%d 篇（含既往未 mark 的）" % stale_total,
    ]
    for pid in (changed_eq + changed_text)[:5]:
        ch = state["pieces"].get(pid, {}).get("changed_sections") or {}
        parts = []
        if ch.get("formula"):
            parts.append("公式 " + "、".join(ch["formula"][:4]))
        if ch.get("text"):
            parts.append("文本 " + "、".join(ch["text"][:4]))
        if ch.get("added"):
            parts.append("新增 " + "、".join(ch["added"][:3]))
        if ch.get("removed"):
            parts.append("删除 " + "、".join(ch["removed"][:3]))
        if parts:
            lines.append("  %s 章节：%s" % (pid, "；".join(parts)))
        stp = state["pieces"].get(pid, {})
        cn = stp.get("changed_numbers") or {}
        if cn.get("candidates"):
            cands = "、".join("%s≈%s(%+.3g%%)" % (c["num"], c["anchor"], c["rel"] * 100)
                              for c in cn["candidates"][:4])
            lines.append("  %s 数值候选：%s" % (pid, cands))
        if stp.get("assumption_hits"):
            down = sorted(rev.get(pid, ()))
            lines.append("  %s 假设句候选：%s（直接下游：%s）" % (
                pid, "、".join(stp["assumption_hits"]),
                "、".join(down[:5]) if down else "无"))
        if stp.get("reverted"):
            lines.append("  %s 公式已回到基线值（stale 仍保留，确认后 mark）" % pid)
    if lean_changed:
        lines.append("Lean 变更：%d 篇（%s）；对应篇标 lean_stale（覆盖状态待复核）" % (
            len(lean_changed), "、".join(lean_changed[:8])))
    if run_results:
        lines.append("绑定脚本（%d 个；scope=%s；退出码不是质量指标，要看输出）：" % (
            len(run_results), run_scope))
        for r in run_results:
            lines.append("  %s %s → exit=%s %s" % (
                r["piece"], r["script"], r["exit"],
                ("缺文件" if r.get("missing") else (r.get("tail", "")[:60].replace("\n", " ")))))
    return {"ok": True, "mode": "sync", "error": "", "text": "\n".join(lines),
            "data": {"baseline": False, "changed_formula": changed_eq, "changed_text": changed_text,
                     "new": new, "missing": removed, "impacted": impacted,
                     "stale_total": stale_total, "edges": args.edges, "depth": args.depth,
                     "run": run_results, "run_scope": run_scope, "lean_changed": lean_changed}}


def cmd_status(pieces, args):
    state = _load_state(ROOT)
    if state is None:
        return {"ok": False, "mode": "status", "error": "未建基线：先跑 python3 tools/zdeps.py sync", "text": ""}
    counts = Counter(v.get("status", "?") for v in state["pieces"].values())
    open_items = [(pid, v) for pid, v in sorted(state["pieces"].items())
                  if v.get("status") in ("stale", "edited", "missing", "new")]
    lines = ["变更状态（%s；基线 %s，最近同步 %s）" % (
        STATE_REL, state.get("baseline_at", "?"), state.get("last_sync", "?"))]
    lines.append("；".join("%s %d" % (k, counts.get(k, 0)) for k in ("baseline", "stale", "edited", "new", "missing", "audited")))
    for pid, v in open_items[:args.top]:
        src = ("，来自 " + "、".join(v.get("stale_from", []))) if v.get("stale_from") else ""
        scr = ("，脚本 " + "、".join(v.get("scripts", []))) if v.get("scripts") else ""
        lines.append("  %s [%s]%s%s" % (pid, v.get("status"), src, scr))
    stale = [pid for pid, v in state["pieces"].items() if v.get("status") == "stale"]
    unsynced = []
    if getattr(args, "worktree", True):
        for pid, pc in pieces.items():
            st = state["pieces"].get(pid)
            if not st or not st.get("md_hash"):
                continue
            md, eq = _piece_hashes(pc)
            if md != st.get("md_hash") or eq != st.get("eq_hash"):
                unsynced.append(pid)
    if unsynced:
        lines.append("未同步改动：%d 篇（改了没跑 sync；%s）" % (
            len(unsynced), "、".join(sorted(unsynced)[:args.top])))
    else:
        lines.append("未同步改动：0 篇")
    lean_stale = sorted(pid for pid, v in state["pieces"].items() if v.get("lean_stale"))
    if lean_stale:
        lines.append("Lean 待复核：%d 篇（%s）" % (len(lean_stale), "、".join(lean_stale[:args.top])))
    assume = sorted(pid for pid, v in state["pieces"].items() if v.get("assumption_hits"))
    if assume:
        lines.append("假设句候选：%d 篇（%s；确认后 mark）" % (
            len(assume), "、".join(assume[:args.top])))
    ok = not (args.strict and (stale or unsynced))
    return {"ok": ok, "mode": "status", "error": "",
            "text": "\n".join(lines),
            "data": {"counts": dict(counts), "open": [pid for pid, _ in open_items],
                     "stale": sorted(stale), "unsynced": sorted(unsynced)}}


def cmd_mark(pieces, args):
    state = _load_state(ROOT)
    if state is None:
        return {"ok": False, "mode": "mark", "error": "未建基线：先跑 sync", "text": ""}
    ids = []
    for raw in args.ids:
        ids += [x for x in re.split(r"[,\s]+", raw) if x]
    done, unknown = [], []
    for pid in ids:
        if pid not in state["pieces"]:
            unknown.append(pid)
            continue
        st = state["pieces"][pid]
        st["status"] = "audited"
        st.pop("stale_from", None)
        st.pop("lean_stale", None)
        st.pop("assumption_hits", None)
        st["audited_at"] = _now()
        done.append(pid)
    _save_state(ROOT, state)
    text = "已标记 audited：%s" % ("、".join(done) if done else "（无）")
    if unknown:
        text += "；未知篇号：%s" % "、".join(unknown)
    return {"ok": not unknown, "mode": "mark", "error": "", "text": text,
            "data": {"audited": done, "unknown": unknown}}


def _git_diff(rel, limit=6000):
    """工作区相对 HEAD 的 diff；不是 git 仓库/无改动时返回空。"""
    try:
        p = subprocess.run(["git", "diff", "--", rel], cwd=str(ROOT),
                           capture_output=True, text=True, timeout=30)
        return (p.stdout or "").strip()[:limit]
    except Exception:
        return ""


def cmd_pack(pieces, args):
    """把（旧/新哈希、下游原文、diff、审计提示词）打成一个 Markdown 包。"""
    state = _load_state(ROOT)
    ids = []
    for raw in (args.id or []):
        ids += [x for x in re.split(r"[,\s]+", raw) if x]
    if not ids and state:
        ids = sorted(p for p, v in state["pieces"].items() if v.get("status") == "stale")
    if not ids:
        return {"ok": False, "mode": "pack", "error": "没有指定篇，也没有 stale 篇（用 --id）", "text": ""}

    rev = reverse_map(pieces, "union")
    now = _now()
    stamp = now.replace("-", "").replace(":", "").replace("T", "-")
    out = Path(args.out) if args.out else ROOT / "_staging" / "audit_packets" / ("%s-%s.md" % (stamp, "-".join(ids[:4])))
    if not out.is_absolute():
        out = ROOT / out
    out.parent.mkdir(parents=True, exist_ok=True)

    lines = ["# 张力审计包：%s" % "、".join(ids), "", "生成：%s" % now,
             "状态文件：%s" % STATE_REL, ""]
    total_down = set()
    total_direct = set()
    for pid in ids:
        if pid not in pieces:
            lines.append("## %s（缺篇）" % pid)
            continue
        st = (state or {}).get("pieces", {}).get(pid, {})
        ch = st.get("changed_sections") or {}
        direct = sorted(rev.get(pid, ()))
        total_direct |= set(direct)
        levels = closure(pid, rev, PREREQ_MAX_DEPTH)
        down = sorted({x for k, v in levels.items() if k > 0 for x in v})
        total_down |= set(down)
        lines.append("## %s" % pid)
        if st.get("eq_old"):
            lines.append("状态：%s；公式哈希：%s → %s" % (
                st.get("status", "（未建基线）"), st.get("eq_old"), st.get("eq_hash", "?")))
        else:
            lines.append("状态：%s；公式哈希（当前）：%s" % (
                st.get("status", "（未建基线）"), st.get("eq_hash", "?")))
        if ch:
            if ch.get("formula"):
                lines.append("公式改动章节：%s" % "、".join(ch["formula"]))
            if ch.get("text"):
                lines.append("文本改动章节：%s" % "、".join(ch["text"]))
        scr = st.get("scripts") or _scripts_of(pieces[pid])
        lines.append("绑定脚本：%s" % ("、".join(scr) if scr else "（无）"))
        lines.append("下游：直接 %d 篇（%s）；传递闭包 %d 篇（%s%s）" % (
            len(direct), "、".join(direct[:args.max_down]) or "—",
            len(down), "、".join((direct + [x for x in down if x not in direct])[:args.max_down]),
            " …" if len(down) > args.max_down else ""))
        lines.append("")
        diff = _git_diff(pieces[pid].path)
        lines.append("### 工作区 diff")
        if diff:
            lines.append("~~~diff")
            lines.append(diff)
            lines.append("~~~")
        else:
            lines.append("（无未提交 diff；若改动已提交，用 `git show` 看历史）")
        lines.append("")

    order = sorted(total_direct) + sorted(total_down - total_direct)
    lines.append("## 下游原文（前 %d 篇）" % args.max_down)
    for pid in order[:args.max_down]:
        if pid not in pieces:
            continue
        st = (state or {}).get("pieces", {}).get(pid, {})
        lines.append("### %s（状态：%s%s）" % (
            pid, st.get("status", "?"),
            "；stale 来自 " + "、".join(st.get("stale_from", [])) if st.get("stale_from") else ""))
        lines.append("~~~text")
        lines.append(pieces[pid].text[:2500])
        lines.append("~~~")
        lines.append("")

    lines.append("## 审计提示词")
    lines.append("")
    lines.append("上游节点 [%s] 的核心公式已改变。请逐条审查下列下游节点：" % "、".join(ids))
    lines.append("1）是否仍依赖旧公式的废弃项、旧系数或旧幂次；")
    lines.append("2）量纲与边界极限是否出现矛盾；")
    lines.append("3）若存在张力，给出该下游章节的 Markdown 局部补丁（Diff）与对应的 SymPy 验证代码。")
    lines.append("只对有张力的节点输出补丁；没有张力的写明「无张力」及依据。")
    lines.append("下游：%s；传递闭包共 %d 篇（直接 %d）" % (
        "、".join(order[:args.max_down]), len(total_down), len(total_direct)))

    out.write_text("\n".join(lines), encoding="utf-8")
    text = "审计包：%s（%d 个上游，%d 篇下游；%d 字节）" % (
        out.relative_to(ROOT) if str(out).startswith(str(ROOT)) else out,
        len(ids), len(total_down), out.stat().st_size)
    return {"ok": True, "mode": "pack", "error": "", "text": text,
            "data": {"path": str(out), "ids": ids, "downstream": sorted(total_down)}}


# ── 各命令 ───────────────────────────────────────────────────

def cmd_constants(pieces, args):
    rep = constants_report(pieces, full=True)
    return {"ok": rep["ok"], "mode": "constants", "error": rep["error"],
            "text": rep["text"], "data": rep["data"]}


def cmd_stats(pieces, args):
    uni = edge_map(pieces, "union")
    dec = edge_map(pieces, "declared")
    cit = edge_map(pieces, "cited")
    con = edge_map(pieces, "contrast")
    con_only = edge_map(pieces, "contrast_only")
    use = edge_map(pieces, "use")
    indeg = {pid: 0 for pid in pieces}
    for src, dsts in uni.items():
        for d in dsts:
            if d in indeg:
                indeg[d] += 1
    outdeg = {pid: len(dsts) for pid, dsts in uni.items()}
    all_ids = set(pieces)
    dangling = set()
    for pc in pieces.values():
        dangling |= ((pc.declared | pc.cited) - all_ids)
    isolated = [pid for pid in pieces
                if indeg[pid] == 0 and outdeg[pid] == 0]
    top_in = sorted(indeg.items(), key=lambda kv: (-kv[1], kv[0]))[:10]

    lean = load_lean()
    ls = lean_summary(lean)
    n_cit = sum(len(v) for v in cit.values())
    n_use = sum(len(v) for v in use.values())
    n_con = sum(len(v) for v in con.values())
    n_con_only = sum(len(v) for v in con_only.values())
    pct = (100.0 * n_con / n_cit) if n_cit else 0.0
    tally = ls["status_tally"]
    tally_txt = "、".join("%s%d" % (k, tally[k]) for k in ("①", "②", "③", "⏳", "❔") if k in tally) or "无"

    lines = [
        "依赖图：%d 篇（只含库根 Z*.md）" % len(pieces),
        "声明边 %d；正文引用边 %d；并集边 %d" % (
            sum(len(v) for v in dec.values()),
            n_cit,
            sum(len(v) for v in uni.values()),
        ),
        "引用细分（只认显式标记）：正面使用 %d；带对照标记 %d（其中仅对照 %d，占引用边 %.1f%%）" % (
            n_use, n_con, n_con_only, pct),
        "Lean：kernel 定理 %d 条／模块 %d 个／覆盖 %d 篇 Zb；覆盖账 %d 篇（%s）" % (
            ls["theorems"], ls["modules"], ls["covered"],
            sum(ls["status_tally"].values()), tally_txt),
        "声明行：前置 %d 篇／依据 %d 篇；声明为空 %d 篇" % (
            sum(1 for pc in pieces.values() if pc.front_kind == "前置"),
            sum(1 for pc in pieces.values() if pc.front_kind == "依据"),
            sum(1 for pc in pieces.values() if pc.has_front and not pc.declared)),
        "没有任何依赖声明行：%d 篇" % sum(1 for pc in pieces.values() if not pc.has_front),
        "悬空引用：%d 个%s" % (len(dangling), ("（" + "、".join(sorted(dangling)) + "）") if dangling else ""),
        "无出无入：%d 篇%s" % (len(isolated), ("（" + "、".join(isolated[:8]) + "）") if isolated else ""),
        "被引最多：" + "、".join("%s(%d)" % (pid, n) for pid, n in top_in if n > 0),
    ]
    text = "\n".join(lines)
    return {"ok": True, "mode": "stats", "error": "", "text": text,
            "data": {
                "pieces": len(pieces),
                "declared_edges": sum(len(v) for v in dec.values()),
                "cited_edges": n_cit,
                "union_edges": sum(len(v) for v in uni.values()),
                "use_edges": n_use,
                "contrast_edges": n_con,
                "contrast_only_edges": n_con_only,
                "dangling": sorted(dangling),
                "isolated": isolated,
                "top_in": [{"id": pid, "n": n} for pid, n in top_in],
                "lean": {"theorems": ls["theorems"], "modules": ls["modules"],
                         "covered": ls["covered"], "status": tally},
            }}


def _node_label(pieces, pid):
    pc = pieces.get(pid)
    if pc is None:
        return pid + "（缺）"
    return "%s %s" % (pid, pc.title[:34])


def node_tags(pid, pieces, lean):
    """篇级标签：kernel 覆盖、覆盖账状态（⏳/②/③）、开放节。"""
    tags = []
    if lean["theorems"].get(pid, 0) > 0:
        tags.append("kernel")
    st = lean["status"].get(pid, "")
    if st[:1] == "⏳":
        tags.append("⏳")
    elif st[:1] in ("②", "③"):
        tags.append(st[:1])
    if pieces[pid].has_open:
        tags.append("open")
    return "".join(" [%s]" % t for t in tags)


def cmd_upstream(pieces, args):
    pid = args.id
    if pid not in pieces:
        return {"ok": False, "mode": "upstream", "error": "库里没有 %s" % pid, "text": ""}
    depth = args.depth
    graph = edge_map(pieces, args.edges)
    levels = closure(pid, graph, depth)
    total = sum(len(v) for k, v in levels.items() if k > 0)
    lean = load_lean()
    covered = set(lean_summary(lean)["covered_ids"])
    direct_con = sorted(pieces[pid].contrast)
    lines = ["%s 的上游依赖（edges=%s，深度 ≤%d）：共 %d 篇" % (pid, args.edges, depth, total)]
    for d in sorted(levels):
        if d == 0:
            continue
        lines.append("[%d] %s" % (d, "、".join(levels[d])))
    missing = sorted({x for lv in levels.values() for x in lv} - set(pieces))
    if missing:
        lines.append("缺篇：%s" % "、".join(missing))
    if direct_con and args.edges != "contrast":
        lines.append("对照/边界引用（直接，共 %d 条）：%s" % (
            len(direct_con), "、".join(direct_con[:10])))
    nodes = sorted({x for lv in levels.values() for x in lv} - {pid})
    cov = [x for x in nodes if x in covered]
    if cov:
        lines.append("其中已进 kernel：%d 篇（%s%s）" % (
            len(cov), "、".join(cov[:8]), " …" if len(cov) > 8 else ""))
    debt = [x for x in nodes if lean["status"].get(x, "")[:1] == "⏳"]
    if debt:
        lines.append("其中形式化债（⏳/②）：%d 篇（%s%s）" % (
            len(debt), "、".join(debt[:8]), " …" if len(debt) > 8 else ""))
    if args.detail:
        lines.append("")
        for d in sorted(levels):
            if d == 0:
                continue
            for x in levels[d]:
                lines.append("  %s %s%s" % (d, _node_label(pieces, x), node_tags(x, pieces, lean)))
    return {"ok": True, "mode": "upstream", "error": "", "text": "\n".join(lines),
            "data": {"id": pid, "edges": args.edges, "depth": depth,
                     "levels": [{"depth": d, "ids": levels[d]} for d in sorted(levels)],
                     "total": total, "contrast_direct": direct_con,
                     "lean_covered": len(cov)}}


def cmd_downstream(pieces, args):
    pid = args.id
    if pid not in pieces:
        return {"ok": False, "mode": "downstream", "error": "库里没有 %s" % pid, "text": ""}
    depth = args.depth
    rev = reverse_map(pieces, args.edges)
    levels = closure(pid, rev, depth)
    total = sum(len(v) for k, v in levels.items() if k > 0)
    direct = levels.get(1, [])
    declared_by = {x for x in direct if pid in pieces[x].declared}
    cited_by = {x for x in direct if pid in pieces[x].cited}
    contrast_by = sorted(src for src, pc in pieces.items() if pid in pc.contrast)
    lean = load_lean()
    covered = set(lean_summary(lean)["covered_ids"])
    lines = ["%s 的下游影响面（edges=%s，深度 ≤%d）：共 %d 篇" % (pid, args.edges, depth, total)]
    if direct:
        lines.append("[1] 直接：%s" % "、".join(direct))
        lines.append("    其中前置声明 %d 篇、仅正文引用 %d 篇" % (
            len(declared_by), len(cited_by - declared_by)))
    if contrast_by and args.edges != "contrast":
        lines.append("把本篇当对照/边界引用的：%d 篇（%s%s）" % (
            len(contrast_by), "、".join(contrast_by[:10]), " …" if len(contrast_by) > 10 else ""))
    for d in sorted(levels):
        if d <= 1:
            continue
        lines.append("[%d] %s" % (d, "、".join(levels[d])))
    nodes = sorted({x for lv in levels.values() for x in lv} - {pid})
    cov = [x for x in nodes if x in covered]
    if cov:
        lines.append("其中已进 kernel：%d 篇（%s%s）" % (
            len(cov), "、".join(cov[:8]), " …" if len(cov) > 8 else ""))
    debt = [x for x in nodes if lean["status"].get(x, "")[:1] == "⏳"]
    if debt:
        lines.append("其中形式化债（⏳/②）：%d 篇（%s%s）" % (
            len(debt), "、".join(debt[:8]), " …" if len(debt) > 8 else ""))
    if args.detail:
        lines.append("")
        for d in sorted(levels):
            if d == 0:
                continue
            for x in levels[d]:
                lines.append("  %s %s%s" % (d, _node_label(pieces, x), node_tags(x, pieces, lean)))
    return {"ok": True, "mode": "downstream", "error": "", "text": "\n".join(lines),
            "data": {"id": pid, "edges": args.edges, "depth": depth,
                     "levels": [{"depth": d, "ids": levels[d]} for d in sorted(levels)],
                     "direct": direct, "total": total, "contrast_by": contrast_by,
                     "lean_covered": len(cov)}}


def cmd_audit(pieces, args):
    uni = edge_map(pieces, "union")
    indeg = {pid: 0 for pid in pieces}
    for src, dsts in uni.items():
        for d in dsts:
            if d in indeg:
                indeg[d] += 1

    undeclared = []
    declared_only = []
    for pid, pc in pieces.items():
        if not pc.has_front:
            continue
        extra = pc.cited - pc.declared
        only = pc.declared - pc.cited
        if extra:
            undeclared.append((pid, len(extra), sorted(extra)))
        if only:
            declared_only.append((pid, len(only), sorted(only)))
    undeclared.sort(key=lambda t: (-t[1], t[0]))
    declared_only.sort(key=lambda t: (-t[1], t[0]))

    no_front = sorted(pid for pid, pc in pieces.items() if not pc.has_front)
    dangling = set()
    for pc in pieces.values():
        dangling |= ((pc.declared | pc.cited) - set(pieces))
    cycles = find_cycles(pieces)
    unreferenced = sorted(pid for pid, pc in pieces.items() if indeg[pid] == 0)
    top_in = sorted(indeg.items(), key=lambda kv: (-kv[1], kv[0]))[:AUDIT_TOP]

    lean = load_lean()
    ls = lean_summary(lean)
    tally = ls["status_tally"]
    tally_txt = "、".join("%s%d" % (k, tally[k]) for k in ("①", "②", "③", "⏳", "❔") if k in tally) or "无"
    gaps = []
    for pid in pieces:
        if not pid.startswith("Zb") or lean["theorems"].get(pid, 0) > 0:
            continue
        st = lean["status"].get(pid, "未登记")
        if st[:1] in ("②", "③"):
            continue
        gaps.append((pid, indeg.get(pid, 0), st))
    gaps.sort(key=lambda t: (-t[1], t[0]))

    con_edges = []
    for src, pc in pieces.items():
        for dst, info in pc.contrast.items():
            con_edges.append((src, dst, info["rule"], info["snippet"]))
    con_edges.sort()

    lines = ["依赖图体检（%d 篇）" % len(pieces)]
    lines.append("悬空引用 %d；声明关系环 %d（多为交叉引用，不一定是错）" % (len(dangling), len(cycles)))
    if cycles:
        for c in cycles[:5]:
            lines.append("  环：%s" % " → ".join(c))
    lines.append("被引最多：" + "、".join("%s(%d)" % (p, n) for p, n in top_in if n > 0))
    lines.append("无人引用：%d 篇%s" % (
        len(unreferenced), ("（" + "、".join(unreferenced[:8]) + "）") if unreferenced else ""))
    lines.append("")
    lines.append("Lean：kernel 定理 %d 条／模块 %d 个／覆盖 %d 篇 Zb；覆盖账 %s（Zc/Zd/Zs 不进 Lean）" % (
        ls["theorems"], ls["modules"], ls["covered"], tally_txt))
    fp = [p for p, c in pieces.items() if _formula_blob(c.text)]
    ws = [p for p in fp if _scripts_of(pieces[p])]
    lines.append("脚本覆盖：公式篇 %d，有绑定 %d，无绑定 %d（`sync --run` 只跑有绑定的）" % (
        len(fp), len(ws), len(fp) - len(ws)))
    st_lean = _load_state(ROOT)
    if st_lean:
        lean_stale = sorted(p for p, v in st_lean["pieces"].items() if v.get("lean_stale"))
        if lean_stale:
            lines.append("Lean 变更待复核：%d 篇（%s）" % (
                len(lean_stale), "、".join(lean_stale[:8])))
        assume = sorted(p for p, v in st_lean["pieces"].items() if v.get("assumption_hits"))
        if assume:
            lines.append("假设句候选（改动含假设/仅当/边界条件）：%d 篇（%s）" % (
                len(assume), "、".join(assume[:8])))
    lines.append("被引多但既无 kernel 定理、覆盖账也不是 ②/③（改它影响大；前 5）：")
    for pid, n, st in gaps[:5]:
        lines.append("  %s  %d 引  %s" % (pid, n, st[:20]))
    debt_edges = []
    named_edges = []
    for src, pc in pieces.items():
        for dst in pc.declared:
            st = lean["status"].get(dst, "")
            if st[:1] == "⏳":
                debt_edges.append((src, dst, st))
            elif st[:1] == "②":
                named_edges.append((src, dst, st))
    debt_edges.sort()
    named_edges.sort()
    open_pieces = sorted(pid for pid, pc in pieces.items() if pc.has_open)
    input_pieces = sorted(pid for pid, pc in pieces.items() if pc.inputs)
    lines.append("前置边指向 ⏳（待形式化，形式化债的位置）：%d 条（前 5）" % len(debt_edges))
    for src, dst, st in debt_edges[:5]:
        lines.append("  %s → %s [%s]" % (src, dst, st[:16]))
    lines.append("前置边指向 ②（具名输入）：%d 条（前 3）" % len(named_edges))
    for src, dst, st in named_edges[:3]:
        lines.append("  %s → %s [%s]" % (src, dst, st[:16]))
    lines.append("带开放节：%d 篇%s" % (
        len(open_pieces), ("（" + "、".join(open_pieces[:10]) + "）") if open_pieces else ""))
    lines.append("输入分类行（C／I／初值／锚）：%d 篇%s" % (
        len(input_pieces), ("（" + "、".join(input_pieces[:10]) + "）") if input_pieces else ""))
    const = constants_report(pieces)
    if const.get("data"):
        cd = const["data"]
        lines.append("锚点登记（%s）：%d 行，%d 行有非规范/缺失项，%d 行有≥2 种写法（超差 %d）" % (
            cd["registry"], len(cd["rows"]), cd["problems"], cd["variant_rows"],
            sum(1 for r in cd["rows"] for f in r["forms"] if f["class"] == "超差")))
        for r in cd["rows"][:3]:
            forms = "、".join("%s（%d 篇）" % (f["form"], f["n"]) for f in r["forms"][:6]) or "—"
            lines.append("  %s = %s %s；%s" % (r["id"], r["value"], r["unit"], forms))
    st = _load_state(ROOT)
    if st is None:
        lines.append("变更状态：未建基线（python3 tools/zdeps.py sync）")
    else:
        sc = Counter(v.get("status", "?") for v in st["pieces"].values())
        unsync = []
        for pid, pc in pieces.items():
            s0 = st["pieces"].get(pid)
            if s0 and s0.get("md_hash"):
                md, eq = _piece_hashes(pc)
                if md != s0.get("md_hash") or eq != s0.get("eq_hash"):
                    unsync.append(pid)
        lines.append("变更状态：stale %d／edited %d／new %d／missing %d；未同步 %d 篇（先 sync，审计后 mark）" % (
            sc.get("stale", 0), sc.get("edited", 0), sc.get("new", 0), sc.get("missing", 0), len(unsync)))
        stale = [p for p, v in sorted(st["pieces"].items()) if v.get("status") == "stale"]
        if stale:
            lines.append("  stale（前 5）：%s" % "、".join(stale[:5]))
    lines.append("")
    lines.append("正文引用但声明行未登记（提示，不是缺陷；前 %d 篇）：" % min(args.top, len(undeclared)))
    for pid, n, ids in undeclared[:args.top]:
        lines.append("  %s  %d：%s" % (pid, n, "、".join(ids[:12])))
    lines.append("")
    lines.append("声明行登记但正文未直接引（前 %d 篇）：" % min(args.top, len(declared_only)))
    for pid, n, ids in declared_only[:args.top]:
        lines.append("  %s  %d：%s" % (pid, n, "、".join(ids[:12])))
    lines.append("")
    lines.append("无依赖声明行：%d 篇%s" % (
        len(no_front), ("（" + "、".join(no_front[:10]) + "）") if no_front else ""))
    lines.append("")
    lines.append("对照/边界引用（显式标记，共 %d 条；前 %d 条供人工核对）：" % (
        len(con_edges), min(args.top, len(con_edges))))
    for src, dst, rule, sn in con_edges[:args.top]:
        lines.append("  %s → %s [%s] %s" % (src, dst, rule, sn[:80]))
    return {"ok": True, "mode": "audit", "error": "", "text": "\n".join(lines),
            "data": {
                "pieces": len(pieces),
                "dangling": sorted(dangling),
                "cycles": cycles,
                "undeclared": [{"id": p, "n": n, "ids": ids} for p, n, ids in undeclared],
                "declared_only": [{"id": p, "n": n, "ids": ids} for p, n, ids in declared_only],
                "no_front": no_front,
                "unreferenced": unreferenced,
                "top_in": [{"id": p, "n": n} for p, n in top_in],
                "lean": {"theorems": ls["theorems"], "modules": ls["modules"],
                         "covered": ls["covered"], "status": tally,
                         "gaps": [{"id": p, "n": n, "status": s} for p, n, s in gaps]},
                "contrast": [{"from": s, "to": d, "rule": r, "snippet": sn}
                             for s, d, r, sn in con_edges],
                "status": {"open": open_pieces, "inputs": input_pieces,
                           "debt_edges": [{"from": s, "to": d, "status": st}
                                          for s, d, st in debt_edges],
                           "named_input_edges": [{"from": s, "to": d, "status": st}
                                                 for s, d, st in named_edges]},
                "constants": (const.get("data") or {}),
            }}


# ── 入口 ─────────────────────────────────────────────────────

def build_parser():
    common = argparse.ArgumentParser(add_help=False)
    # SUPPRESS：放在子命令后面时不覆盖顶层已解析的值
    common.add_argument("--json", action="store_true", default=argparse.SUPPRESS,
                        help="输出 JSON（DSH 插件用）；也可写在子命令后")

    p = argparse.ArgumentParser(description="Zero 篇依赖图（前置声明 vs 正文引用）")
    p.add_argument("--vault", default=None, help="库根（默认=本脚本上两级；也可用 ZERO_VAULT）")
    p.add_argument("--json", action="store_true", help="输出 JSON（DSH 插件用）")
    sub = p.add_subparsers(dest="cmd")

    s = sub.add_parser("stats", parents=[common], help="图规模与整体分布")
    s.set_defaults(fn=cmd_stats)

    for name, fn, helptext in (
        ("upstream", cmd_upstream, "某篇的上游依赖闭包"),
        ("downstream", cmd_downstream, "某篇的下游影响面（反向闭包）"),
    ):
        sp = sub.add_parser(name, parents=[common], help=helptext)
        sp.add_argument("id", help="篇号，如 Zb173")
        sp.add_argument("--depth", type=int, default=3, help="最大深度（1–6，默认 3）")
        sp.add_argument("--detail", action="store_true", help="每层附篇名（kernel 覆盖标 [kernel]）")
        sp.add_argument("--edges", choices=("declared", "cited", "use", "contrast", "contrast_only", "union"),
                        default="union",
                        help="边类型：declared 声明／cited 全部引用／use 正面使用／"
                             "contrast 对照（任一）／contrast_only 仅对照／union 并集（默认）")
        sp.set_defaults(fn=fn)

    a = sub.add_parser("audit", parents=[common], help="全库体检：悬空、环、未登记引用、影响面")
    a.add_argument("--top", type=int, default=10, help="每个清单列多少条（默认 10）")
    a.set_defaults(fn=cmd_audit)

    c = sub.add_parser("constants", parents=[common], help="锚点登记与数值形态审计")
    c.set_defaults(fn=cmd_constants)

    sy = sub.add_parser("sync", parents=[common], help="增量同步：公式改动标 stale 并扩散影响域")
    sy.add_argument("--edges", choices=("declared", "cited", "use", "contrast", "contrast_only", "union"),
                    default="union", help="影响域沿哪种边反向扩散（默认 union）")
    sy.add_argument("--depth", type=int, default=6, help="影响域最大深度（1–6，默认 6）")
    sy.add_argument("--propagate-text", action="store_true",
                    help="文本改动也向下游标 stale（改到隐含假设时用；默认只记 edited）")
    sy.add_argument("--run", action="store_true", help="跑绑定脚本（只报退出码，不判成败）")
    sy.add_argument("--run-scope", choices=("roots", "stale"), default="roots",
                    help="roots=只跑改动篇（默认）；stale=改动篇＋受波及的 stale 篇（上限 --run-max）")
    sy.add_argument("--run-max", type=int, default=5, help="stale 范围最多跑几篇（1–20，默认 5）")
    sy.add_argument("--run-timeout", type=int, default=120, help="每个脚本超时秒数（5–300，默认 120）")
    sy.set_defaults(fn=cmd_sync)

    st = sub.add_parser("status", parents=[common], help="列出未消化的 stale／edited／new／missing")
    st.add_argument("--top", type=int, default=20, help="列多少条（默认 20）")
    st.add_argument("--strict", action="store_true", help="有 stale 或未同步改动时退出码非 0（CI 用）")
    st.add_argument("--no-worktree", dest="worktree", action="store_false",
                    help="只读状态文件，不重算当前文件哈希（默认会查，防止改了没 sync）")
    st.set_defaults(fn=cmd_status)

    mk = sub.add_parser("mark", parents=[common], help="审计后把篇标记为 audited")
    mk.add_argument("ids", nargs="+", help="篇号，空格或逗号分隔")
    mk.set_defaults(fn=cmd_mark)

    pk = sub.add_parser("pack", parents=[common], help="生成张力审计包（上游变更 + 下游原文 + 提示词）")
    pk.add_argument("--id", nargs="*", default=[], help="上游篇号；省略=所有 stale 篇")
    pk.add_argument("--out", default=None, help="输出路径（默认 _staging/audit_packets/…）")
    pk.add_argument("--max-down", type=int, default=3, help="包内附几篇下游原文（默认 3）")
    pk.set_defaults(fn=cmd_pack)
    return p


def main():
    p = build_parser()
    args = p.parse_args()
    if not args.cmd:
        p.print_help()
        return 2
    apply_vault(args.vault or __import__("os").environ.get("ZERO_VAULT"))
    args.depth = max(1, min(PREREQ_MAX_DEPTH, getattr(args, "depth", 3)))
    args.top = max(1, min(30, getattr(args, "top", 10)))
    pieces = load(ROOT)
    if not pieces:
        result = {"ok": False, "mode": args.cmd, "error": "库根没有 Z*.md：%s" % ROOT, "text": ""}
    else:
        try:
            result = args.fn(pieces, args)
        except Exception as e:  # noqa: BLE001 —— 工具面永不抛栈
            result = {"ok": False, "mode": args.cmd, "error": "%s: %s" % (type(e).__name__, e), "text": ""}
    if args.json:
        print(json.dumps(result, ensure_ascii=False))
    else:
        print(result.get("text", "") or ("错误：%s" % result.get("error", "")))
    return 0 if result.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main())
