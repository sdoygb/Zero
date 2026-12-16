#!/usr/bin/env python3
"""Z₀ 根审计的公共库：解析 Audit.lean 的输出，算「从两条公理出发的可达集」。

三条口径要分清：

  · `LEDGER|定理|公理…` —— `#print axioms` 的机读版（非导出前提）；
  · `USES|常量|常量…`   —— 证明项/定义体里引用的 `Zero.*` 常量（**承重**引用）；
  · `USEST|常量|常量…`  —— 陈述（type）里引用的 `Zero.*` 常量（**词汇**引用）。

`rooted_strict` 只走承重边；`rooted` 走承重＋词汇两类边（"用到了公理的词汇"）。
"""
import re
from collections import defaultdict, deque

# `Zero` 类（核心的 `Zero`/`One` 类）与编译器生成物混进了 `Zero.*` 前缀，先剔掉
CORE = {"Zero", "Zero.toOfNat0", "Zero.toOfNat1", "Zero.toOfNat2", "Zero.zero", "Zero.instZero"}
GENERATED = re.compile(
    r"(\._proof_.*|\._simp_.*|\._congr_.*|\.hcongr_.*|\.mk$|\.rec$|\.recOn$|\.casesOn$|"
    r"\.ctorIdx$|\.noConfusion.*|\.injEq$|\.below$|\.brecOn$|\.ndrecOn$|\.sizeOf_spec$|"
    r"\.eq_\d+$|\.congr_simp$)$")


def prune(names):
    """剔掉核心 `Zero` 类的方法与编译器生成的辅助常量。"""
    return [n for n in names if n not in CORE and not GENERATED.search(n)]


def parse(out):
    ledger, uses, usest, roots = {}, {}, {}, []
    for line in out.splitlines():
        if line.startswith("LEDGER|"):
            _, name, ax = line.split("|", 2)
            ledger[name] = [a for a in ax.split(",") if a]
        elif line.startswith("USES|"):
            _, name, u = line.split("|", 2)
            uses[name] = prune([a for a in u.split(",") if a])
        elif line.startswith("USEST|"):
            _, name, u = line.split("|", 2)
            usest[name] = prune([a for a in u.split(",") if a])
        elif line.startswith("ROOTS|"):
            roots = [a for a in line.split("|", 1)[1].split(",") if a]
    return ledger, uses, usest, roots


def reach(roots, edges, extra=None):
    """从 roots 出发，在「用户 → 被用」的反图上做 BFS，返回 (可达集, 距离)。"""
    rev = defaultdict(set)
    for t, cs in edges.items():
        for c in cs:
            rev[c].add(t)
    for c, ts in (extra or {}).items():      # 只作为边、没有自己条目的常量
        for t in ts:
            rev[c].add(t)
    dist = {r: 0 for r in roots}
    seen = set(roots)
    dq = deque(roots)
    while dq:
        c = dq.popleft()
        for t in rev.get(c, ()):
            if t not in seen:
                seen.add(t)
                dist[t] = dist[c] + 1
                dq.append(t)
    return seen, dist


def merge(*edge_dicts):
    out = defaultdict(list)
    for d in edge_dicts:
        for k, vs in d.items():
            out[k].extend(vs)
    return {k: sorted(set(v)) for k, v in out.items()}


def short(name):
    return name.rsplit(".", 1)[-1]


def note_of(name):
    """从定理全名里认出 ZbNNN 篇号（`zbNNN_` 前缀），认不出返回 '-'。"""
    s = short(name)
    if s[:2] == "zb" and s[2:5].isdigit() and s[5:6] == "_":
        return "Zb" + s[2:5]
    return "-"
