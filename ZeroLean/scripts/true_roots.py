#!/usr/bin/env python3
"""真根表：对每条定理算「依赖闭包的终端」。

口径：
  · 图 = `Zero.*` 常量之间的引用边（`USES`：证明项/定义体里出现的常量）；
  · 一条定理的**真根** = 它的依赖闭包里、**不再引用任何 `Zero.*` 常量**的那些终端；
  · 若闭包里根本没有 `Zero.*` 边（纯 Mathlib），真根记为 `mathlib`。

终端按它**定义在哪个文件**归类，于是能看出根落在哪一层：
  `Z0.lean`（两条公理的载体）／`Basic.lean`（框架对象层：V4、K4L）／其余（各篇自己的构造）。
"""
import json
import pathlib
import re
import sys
from collections import defaultdict, Counter

ROOT = pathlib.Path(__file__).resolve().parent.parent
VAULT = ROOT.parent
CACHE = pathlib.Path("/tmp/zero_lean_audit.txt")
OUT_TSV = VAULT / "_staging" / "lean_true_roots.tsv"
OUT_MD = VAULT / "_staging" / "lean_true_roots.md"

sys.path.insert(0, str(ROOT / "scripts"))
import rootlib  # noqa: E402
import check as checklib  # noqa: E402

DECL = re.compile(
    r"(?m)^\s*(?:@\[[^\]\n]*\]\s*)*(?:private\s+|protected\s+|noncomputable\s+|partial\s+)*"
    r"(?:theorem|lemma|def|abbrev|structure|inductive)\s+([^\s:({\[]+)")


def decl_files():
    """常量短名 -> 定义所在文件（相对 ZeroLean/）。"""
    m = {}
    for p in sorted((ROOT / "Zero").rglob("*.lean")):
        rel = str(p.relative_to(ROOT))
        txt = p.read_text(encoding="utf-8", errors="ignore")
        ns = re.findall(r"(?m)^namespace\s+(\S+)", txt)
        base = ".".join(ns)
        for d in DECL.finditer(txt):
            name = d.group(1).strip().strip("'")
            short = name.split(".")[-1]
            full = f"{base}.{name}" if base else name
            m.setdefault(short, rel)
            m.setdefault(full, rel)
            m.setdefault("Zero." + full, rel)
    return m


def main():
    out = CACHE.read_text(encoding="utf-8", errors="ignore") if CACHE.exists() else ""
    ledger, uses, usest, roots = rootlib.parse(out)
    if not roots:
        print("FATAL: 没有 ROOTS，先跑 scripts/root_audit.py")
        return 2

    files = decl_files()
    declared = checklib.source_theorems()
    authored = sorted(t for t in ledger
                      if t.rsplit(".", 1)[-1] in declared
                      and not checklib.GENERATED.match(t.rsplit(".", 1)[-1]))

    def where(name):
        f = files.get(name) or files.get(name.rsplit(".", 1)[-1])
        if f is None:
            return "?"
        if f.endswith("Z0.lean"):
            return "Z0"
        if f.endswith("Basic.lean"):
            return "Basic"
        return "article"

    terminals_of = {}
    layer_of = {}
    for t in authored:
        seen, stack, terms = set(), [t], set()
        any_zero_edge = False
        while stack:
            n = stack.pop()
            if n in seen:
                continue
            seen.add(n)
            nxt = [c for c in uses.get(n, []) if c in uses or c in ledger]
            if n != t and not nxt:
                terms.add(n)
            if nxt:
                any_zero_edge = True
            stack.extend(nxt)
        # 闭包里没有别的 Zero 边 -> 纯 mathlib
        others = seen - {t}
        if not others:
            terminals_of[t] = {"mathlib"}
            layer_of[t] = "mathlib"
        else:
            terminals_of[t] = terms or {"mathlib"}
            layers = {where(x) for x in (terms or set())}
            if "Z0" in layers:
                layer_of[t] = "Z0"
            elif "Basic" in layers:
                layer_of[t] = "Basic"
            else:
                layer_of[t] = "article"

    # 第二把尺：闭包里**碰没碰到**框架对象层（不一定在终端）
    fb = set()
    for f in ("Zero/Basic.lean", "Zero/Z0.lean"):
        txt = (ROOT / f).read_text(encoding="utf-8")
        for m in re.finditer(r"^(?:@\[[^\]]*\]\s*)?(?:private\s+)?(?:def|abbrev|structure|inductive|theorem|lemma)\s+([A-Za-z0-9_]+)", txt, re.M):
            fb.add("Zero." + m.group(1))

    def closure(t, with_type=False):
        seen, st = set(), [t]
        while st:
            n = st.pop()
            if n in seen:
                continue
            seen.add(n)
            st.extend(uses.get(n, []))
            if with_type:
                st.extend(usest.get(n, []))
        return seen

    touches = {}
    touches_stmt = {}
    for t in authored:
        cl = closure(t)                      # 只走证明项（承重）
        cs = closure(t, with_type=True)      # 证明 ＋ 陈述（含 decide 型定理）
        def lay(c):
            if any(n.startswith("Zero.Z0.") for n in c):
                return "Z0"
            if any(n in fb for n in c):
                return "Basic"
            return "neither"
        touches[t] = lay(cl)
        touches_stmt[t] = lay(cs)

    cnt = Counter(layer_of.values())
    tcnt = Counter(touches.values())
    scnt = Counter(touches_stmt.values())
    # 终端频次：哪些定义是最吃重的"真根"
    term_freq = Counter()
    for terms in terminals_of.values():
        for x in terms:
            term_freq[x] += 1

    with OUT_TSV.open("w", encoding="utf-8") as f:
        f.write("theorem\tnote\troot_layer\tproof_touches\tstmt_touches\tterminals\n")
        for t in authored:
            note = t.rsplit(".", 1)[-1]
            note = "Zb" + note[2:5] if note[:2] == "zb" and note[2:5].isdigit() else "-"
            f.write(f"{t}\t{note}\t{layer_of[t]}\t{touches[t]}\t{touches_stmt[t]}\t{','.join(sorted(terminals_of[t]))}\n")

    lines = ["# 真根表：每条定理的依赖闭包追到哪\n"]
    lines.append(f"作者定理 {len(authored)} 条；真根层次：")
    lines.append("")
    lines.append("| 真根落在 | 条数 |")
    lines.append("|:--|--:|")
    for k in ("Z0", "Basic", "article", "mathlib"):
        lines.append(f"| `{k}` | {cnt.get(k, 0)} |")
    lines.append("")
    lines.append("## 闭包碰没碰到框架对象层（比终端更宽的一把尺）\n")
    lines.append("| 闭包经过 | 条数 | 含义 |")
    lines.append("|:--|--:|:--|")
    lines.append(f"| `Z0` | {tcnt.get('Z0', 0)} | 经过两条公理的载体（含只在陈述里出现的） |")
    lines.append(f"| `Basic` | {tcnt.get('Basic', 0)} | 经过框架对象层（`V4`／`K4L`），没经过 Z₀ |")
    lines.append(f"| `neither` | {tcnt.get('neither', 0)} | **连框架对象层都没碰到**（只看证明项） |")
    lines.append("")
    lines.append("把**陈述**也算进来（`decide` 型定理的证明项是空的，但陈述里可能写着 K₄）：\n")
    lines.append("| 闭包经过 | 条数 |")
    lines.append("|:--|--:|")
    for k in ("Z0", "Basic", "neither"):
        lines.append(f"| `{k}` | {scnt.get(k, 0)} |")
    lines.append("")
    lines.append("## 最吃重的真根（被多少条定理的闭包包含）\n")
    lines.append("| 终端常量 | 所在层 | 条数 |")
    lines.append("|:--|:--|--:|")
    for name, c in term_freq.most_common(25):
        lines.append(f"| `{name}` | {where(name)} | {c} |")
    lines.append("")
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"作者定理 {len(authored)}｜终端层：{dict(cnt)}")
    print(f"闭包碰层（证明项）：{dict(tcnt)}｜（证明＋陈述）：{dict(scnt)}")
    print("最吃重的真根：")
    for name, c in term_freq.most_common(12):
        print(f"  {c:4d}  [{where(name):7s}] {name}")
    print(f"表：{OUT_TSV}\n报告：{OUT_MD}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
