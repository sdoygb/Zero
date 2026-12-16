#!/usr/bin/env python3
"""Z₀ 根审计：从两条公理的载体出发，算每条定理在依赖图里的可达性。

用法：
  python3 scripts/root_audit.py            # 跑 audit，写 JSON + Markdown 报告
  python3 scripts/root_audit.py --no-run   # 复用上次的 /tmp 输出（调试用）

判定口径（两条，分开报，不许混）：

  · **承重可达**（strict）：证明项/定义体里的引用链能走到 Z₀ 的某个载体。
    这是"这条定理是从公理推出来的"的强读法。
  · **词汇可达**（vocab）：把陈述（type）里的引用也算进去。
    "用到了公理的词汇"是弱读法；它不能单独用来宣称"由公理推出"。

两条都不是的，记作**工具箱引理**：它不需要 Z₀ 就能证（Laplacian、K₄、CHSH……），
供下游推导调用。这不是"断链"，是它的性质；报告里分开列。
"""
import argparse
import json
import os
import pathlib
import re
import subprocess
import sys
from collections import defaultdict, deque

ROOT = pathlib.Path(__file__).resolve().parent.parent
VAULT = ROOT.parent
LEAN_BIN = pathlib.Path.home() / ".local" / "lean4" / "bin"
OUT_JSON = VAULT / "_staging" / "lean_root_audit.json"
OUT_MD = VAULT / "_staging" / "lean_root_audit.md"
OUT_TSV = VAULT / "_staging" / "lean_root_ledger.tsv"
CACHE = pathlib.Path("/tmp/zero_lean_audit.txt")

sys.path.insert(0, str(ROOT / "scripts"))
import rootlib  # noqa: E402
import check as checklib  # noqa: E402


def run_audit():
    env = dict(os.environ)
    env["PATH"] = f"{LEAN_BIN}:{env.get('PATH', '')}"
    p = subprocess.run(["lake", "env", "lean", "Zero/Audit.lean"], cwd=ROOT, env=env,
                       capture_output=True, text=True)
    return p.stdout


def note_of(name):
    s = name.rsplit(".", 1)[-1]
    if s[:2] == "zb" and s[2:5].isdigit() and s[5:6] == "_":
        return "Zb" + s[2:5]
    return "-"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-run", action="store_true")
    ap.add_argument("--top", type=int, default=40)
    a = ap.parse_args()

    if a.no_run and CACHE.exists():
        out = CACHE.read_text(encoding="utf-8", errors="ignore")
    else:
        out = run_audit()
        CACHE.write_text(out, encoding="utf-8")

    ledger, uses, usest, roots = rootlib.parse(out)
    if not roots:
        print("FATAL: 没读到 ROOTS —— Audit.lean 没跑出结果（编译失败？）")
        return 2

    proof_edges = uses
    both = defaultdict(list)
    for d in (uses, usest):
        for k, vs in d.items():
            both[k].extend(vs)
    both = {k: sorted(set(v)) for k, v in both.items()}

    strict_set, strict_dist = rootlib.reach(roots, proof_edges)
    vocab_set, vocab_dist = rootlib.reach(roots, both)

    # 只算「作者手写的定理」：与 check.py 同一口径（源码里有的、非编译器生成）
    declared = checklib.source_theorems()
    authored = {t for t in ledger
                if t.rsplit(".", 1)[-1] in declared
                and not checklib.GENERATED.match(t.rsplit(".", 1)[-1])}
    strict_hit = sorted(authored & strict_set)
    vocab_hit = sorted(authored & vocab_set)
    # 具名输入：依赖登记过的自定义公理、且不经 Z₀（与台账同一个桶）
    allowed_custom = {a for a in ("propext", "Quot.sound", "Classical.choice", "sorryAx")}
    input_hit = sorted(t for t in authored - vocab_set
                       if [x for x in ledger.get(t, []) if x not in allowed_custom])
    toolbox = sorted((authored - vocab_set) - set(input_hit))

    per_note = defaultdict(lambda: {"authored": 0, "strict": 0, "vocab": 0})
    for t in authored:
        n = note_of(t)
        per_note[n]["authored"] += 1
        if t in strict_set:
            per_note[n]["strict"] += 1
        if t in vocab_set:
            per_note[n]["vocab"] += 1

    # 根关系分类：derived（承重可达）/ framework-object（用框架对象层）/ article-local / mathlib-only / input
    import pathlib as _pathlib
    defs = set(uses) - set(ledger)      # 有 USES 行但不是定理 = 定义/结构常量
    fb = set()
    for f in ("Zero/Basic.lean", "Zero/Z0.lean"):
        txt = (_pathlib.Path(__file__).resolve().parent.parent / f).read_text(encoding="utf-8")
        for m in re.finditer(r"^(?:@\[[^\]]*\]\s*)?(?:private\s+)?(?:def|abbrev|structure|inductive)\s+([A-Za-z0-9_]+)", txt, re.M):
            fb.add("Zero." + m.group(1))

    def relation(t):
        if t in strict_set:
            return "derived"
        ax = ledger.get(t, [])
        if [x for x in ax if x not in ("propext", "Quot.sound", "Classical.choice", "sorryAx")]:
            return "input"
        ns = set(uses.get(t, [])) | set(usest.get(t, []))
        if ns & fb:
            return "framework-object"
        if any(n in defs for n in ns):
            return "article-local"
        return "mathlib-only"

    # 逐条归属台账：每条作者定理一行
    ledger_rows = []
    for t in sorted(authored):
        ax = ledger.get(t, [])
        custom = [x for x in ax if x not in ("propext", "Quot.sound", "Classical.choice", "sorryAx")]
        if t in strict_set:
            bucket = "z0-strict"
        elif t in vocab_set:
            bucket = "z0-vocab"
        elif custom:
            bucket = "input:" + ",".join(custom)
        else:
            bucket = "toolbox"
        ledger_rows.append((t, note_of(t), bucket, relation(t),
                            str(strict_dist.get(t, "")) if t in strict_set else "",
                            ",".join(ax)))
    with OUT_TSV.open("w", encoding="utf-8") as f:
        f.write("theorem\tnote\tbucket\troot_relation\tdist\taxioms\n")
        for row in ledger_rows:
            f.write("\t".join(row) + "\n")

    rel_counts = {}
    for t in authored:
        rel_counts[relation(t)] = rel_counts.get(relation(t), 0) + 1

    data = {
        "roots": roots,
        "root_relation": rel_counts,
        "authored_theorems": len(authored),
        "strict_rooted": len(strict_hit),
        "vocab_rooted": len(vocab_hit),
        "toolbox": len(toolbox),
        "input": len(input_hit),
        "strict_list": strict_hit,
        "vocab_only_list": sorted(set(vocab_hit) - set(strict_hit)),
        "toolbox_list": toolbox,
        "strict_dist": {k: strict_dist[k] for k in strict_hit},
        "per_note": dict(sorted(per_note.items())),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")

    lines = []
    lines.append("# ZeroLean 根审计：定理离 Z₀ 有多远\n")
    lines.append(f"根（Z₀ 的载体，共 {len(roots)} 个）：" + "、".join(f"`{r}`" for r in roots) + "\n")
    lines.append("| 口径 | 条数 | 说明 |")
    lines.append("|:--|--:|:--|")
    lines.append(f"| 作者定理总数 | {len(authored)} | 进审计环境的 `Zero.*` 定理 |")
    lines.append(f"| 承重可达 | {len(strict_hit)} | 证明项经引用链走到 Z₀ 的某个载体 |")
    lines.append(f"| 词汇可达 | {len(vocab_hit)} | 再把陈述里的引用算进来 |")
    lines.append(f"| 工具箱引理 | {len(toolbox)} | 两条都不经 Z₀——可独立证明，供下游调用 |")
    lines.append(f"| 具名输入 | {len(input_hit)} | 依赖 `scripts/axioms-allow.txt` 里登记的公理 |")
    lines.append("")
    lines.append("## 根关系全表（每条作者定理恰一个标签）\n")
    rel_desc = {
        "derived": "承重可达：证明项经引用链走到 Z₀ 的载体",
        "framework-object": "用到框架对象层（`V4`／`K4L`／`State`／`Sign`…），证明是纯线代，不经过公理",
        "article-local": "对象是各篇自己构造的（矩阵、图、算子），公理对它不作声",
        "mathlib-only": "陈述只用 Mathlib 的抽象结构",
        "input": "依赖登记过的具名公理",
    }
    lines.append("| 根关系 | 条数 | 含义 |")
    lines.append("|:--|--:|:--|")
    for k in ("derived", "framework-object", "article-local", "mathlib-only", "input"):
        lines.append(f"| `{k}` | {rel_counts.get(k, 0)} | {rel_desc[k]} |")
    lines.append(f"| **合计** | **{sum(rel_counts.values())}** | |")
    lines.append("")
    if strict_hit:
        lines.append("## 承重可达（从公理推出来的）\n")
        lines.append("| 定理 | 篇 | 距离 |")
        lines.append("|:--|:--|--:|")
        for t in strict_hit:
            lines.append(f"| `{t}` | {note_of(t)} | {strict_dist[t]} |")
        lines.append("")
    only = sorted(set(vocab_hit) - set(strict_hit))
    if only:
        lines.append("## 只用到了词汇（陈述提到公理载体，证明没经过）\n")
        lines.append("| 定理 | 篇 |")
        lines.append("|:--|:--|")
        for t in only:
            lines.append(f"| `{t}` | {note_of(t)} |")
        lines.append("")
    covered = [(n, v) for n, v in per_note.items() if n != "-"]
    lines.append("## 逐篇（Zb 篇号）\n")
    lines.append("| 篇 | 定理 | 承重可达 | 词汇可达 |")
    lines.append("|:--|--:|--:|--:|")
    for n, v in sorted(covered):
        if v["authored"]:
            lines.append(f"| {n} | {v['authored']} | {v['strict']} | {v['vocab']} |")
    lines.append("")
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"根：{', '.join(roots)}")
    print(f"作者定理 {len(authored)} ｜ 承重可达 {len(strict_hit)} ｜ 词汇可达 {len(vocab_hit)} ｜ 工具箱 {len(toolbox)} ｜ 具名输入 {len(input_hit)}")
    if strict_hit:
        print("承重可达：")
        for t in strict_hit[:a.top]:
            print(f"  ✓ {t}  (dist {strict_dist[t]})")
    print(f"报告：{OUT_MD}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
