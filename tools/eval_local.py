#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""eval_local.py —— 纯本地（无网络）召回评测：内容层 + 改写层。

与 `eval_recall.py` 同一套题面口径（内容层＝从正文抽一句当 query，改写层＝人工换说法），
区别是**不调任何嵌入接口**：只评测本地检索器，用于在没有向量服务时选型与回归。

用法：
  python3 tools/eval_local.py                 # 全部引擎
  python3 tools/eval_local.py --engine old    # 只跑现有 BM25 基线
  python3 tools/eval_local.py --engine new --corpus all
"""
from __future__ import annotations

import argparse
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import zretrieval as zr  # noqa: E402

SENT_SPLIT = __import__("re").compile(r"[。！？；\n]")
BAD_CHARS = set("$|#>`*_[]{}<>\\【】")


def good_sentence(s: str) -> bool:
    s = s.strip()
    if not (18 <= len(s) <= 80):
        return False
    if any(ch in BAD_CHARS for ch in s):
        return False
    if s.startswith(("数", "图", "表", "注", "式", "由", "其中")):
        return False
    return True


def extract_sentence(text: str) -> str | None:
    body = []
    for line in text.split("\n"):
        ln = line.strip()
        if not ln or ln.startswith(("#", ">", "|", "$$", "```")):
            continue
        if ln.startswith(("-", "+", "*")):
            ln = ln.lstrip("-+* ").strip()
        body.append(ln)
    for ln in body:
        for s in SENT_SPLIT.split(ln):
            if good_sentence(s):
                return s.strip()
    return None


def build_queries(chunks, n, seed):
    formal = sorted({c.note for c in chunks if c.note.startswith(("Zb", "Zc", "Zd", "Zs"))})
    rnd = random.Random(seed)
    picks = rnd.sample(formal, min(n, len(formal)))
    qs = []
    for note in picks:
        rel = next((c.path for c in chunks if c.note == note), None)
        if not rel:
            continue
        try:
            s = extract_sentence((zr.ROOT / rel).read_text(encoding="utf-8"))
        except OSError:
            continue
        if s:
            qs.append((s, note))
    return qs


REWRITES = [
    ("水在生命里到底做了什么，为什么说它是因果的起点", "Zc002"),
    ("一条化学键断开时能量从哪里来", "Zc003"),
    ("个体到哪儿算结束，边界怎么判", "Zc006"),
    ("人死后自我是被回收还是消散", "Zc010"),
    ("针扎进穴位为什么有效，作用在哪一层", "Zc016"),
    ("一天里哪个时段肾经最旺", "Zc019"),
    ("十二因缘什么时候会断掉", "Zc025"),
    ("元素周期表的骨架能不能从格点推出来", "Zc032"),
    ("超导的能隙方程怎么得到指数小的能隙", "Zb037"),
    ("常温超导在材料上差多远", "Zd003"),
    ("界面声子的频率够不够高", "Zd012"),
    ("把供声子的层和供电子的层分开行不行", "Zd005"),
    ("双缝条纹能不能在 L2 上产生", "Zb027"),
    ("临界温度由哪几个材料数决定", "Zd002"),
    ("社会里的利为什么是零和的", "Zs011"),
    ("战争与和平能不能用两态统计读出来", "Zs006"),
    ("为什么格点上的点不能和层一一对应", "Zb006"),
    ("自我为什么和身体绑在一起", "Zb117"),
    ("光为什么没有质量却能被引力弯折", "Zb095"),
    ("宇宙背景为什么不带能量", "Zb054"),
    ("时间是不是从热里冒出来的", "Zb019"),
    ("自旋半整数为什么要转两圈才回来", "Zb026"),
    ("质量谱的三个代是怎么排出来的", "Zb039"),
    ("配对为什么在有限图上也能给能隙", "Zb063"),
    ("超导的磁通为什么是半个量子", "Zb037"),
    ("两个原子成键的交换能怎么算", "Zb110"),
]

HELDOUT = [
    ("格点上的整数流是怎么守恒的", "Zb004"),
    ("为什么格点上的泊松方程能给长程势", "Zb012"),
    ("读数和测量有什么不同", "Zb021"),
    ("对称破缺以后为什么会出现零能模", "Zb030"),
    ("三代之间的相位差为什么是等间距的", "Zb041"),
    ("幂等选择怎么决定下一次还能选什么", "Zb044"),
    ("粗粒化以后熵会不会减少", "Zb047"),
    ("中心力下为什么轨道是椭圆", "Zb051"),
    ("最短波长给膨胀率什么限制", "Zb057"),
    ("层高和面积在闭合词上怎么算", "Zb067"),
    ("端口是什么，记录怎么回写", "Zb074"),
    ("四维里2-形式为什么能拆成自对偶和反自对偶", "Zb080"),
    ("子系统的偏置量只能由边界通量改变吗", "Zb086"),
    ("降水可以拆成哪三层", "Zb090"),
    ("格点上还有精确的洛伦兹不变性吗", "Zb097"),
    ("DNA序列里的因果是怎么积累的", "Zc029"),
    ("两个分子之间靠什么互相吸引", "Zc042"),
    ("简正模之间为什么会耦合", "Zc045"),
    ("形变势为什么和声子耦合强度成正比", "Zd014"),
    ("层厚和相干长度怎么限制超晶格", "Zd028"),
    ("比值指标怎么归一化才不算证据", "Zs005"),
    ("两个哈勃常数是不是真的矛盾", "Zb101"),
]


def metrics(ranks, k_list=(1, 3, 5, 8)):
    n = len(ranks) or 1
    out = {f"hit@{k}": sum(1 for r in ranks if r and r <= k) / n for k in k_list}
    out["MRR"] = sum((1 / r if r else 0) for r in ranks) / n
    out["n"] = len(ranks)
    return out


def rank_of(order, ans, k=8):
    seen = []
    for n in order:
        if n.startswith("README"):
            continue
        if n not in seen:
            seen.append(n)
        if n == ans:
            return len(seen)
        if len(seen) >= k:
            break
    return None


def fmt(name, m):
    return (f"{name:10s} hit@1={m['hit@1']:.3f} hit@3={m['hit@3']:.3f} "
            f"hit@5={m['hit@5']:.3f} hit@8={m['hit@8']:.3f} MRR={m['MRR']:.3f} (n={m['n']})")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--engine", default="all", choices=["all", "old", "local"])
    ap.add_argument("--split", default="all", choices=["all", "dev", "heldout", "content"])
    ap.add_argument("--content", type=int, default=0,
                    help="内容层题数（从正文抽句；用 310 篇旧语料切块，它含于新语料）")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()

    import local_search as lsmod

    engines = {}
    if a.engine in ("all", "local"):
        searcher, mode = lsmod.load_or_build(zr.ROOT, verbose=False)
        engines[f"local-2view"] = lambda q: [n for n, _ in searcher.search(q, 8)]
        print(f"本地索引：{mode}")
    if a.engine in ("all", "old"):
        chunks, bm = zr.load_corpus()
        engines["bm25-old"] = lambda q: [c.note for _, c in bm.search(q, 30)][:8]
        print(f"旧语料：{len(chunks)} 块")

    splits = []
    if a.split == "content" or a.content:
        cchunks, _ = zr.load_corpus()
        qs = build_queries(cchunks, a.content or 40, a.seed)
        splits.append(("content", qs))
    if a.split in ("all", "dev"):
        splits.append(("dev", [(q, n) for q, n in REWRITES if any(c.note == n for c in chunks)] if "old" in engines else REWRITES))
    if a.split in ("all", "heldout"):
        splits.append(("heldout", [(q, n) for q, n in HELDOUT if any(c.note == n for c in chunks)] if "old" in engines else HELDOUT))

    for label, qs in splits:
        print(f"── {label}（{len(qs)} 题）")
        for name, fn in engines.items():
            t = time.time()
            ranks = [rank_of(fn(q), ans) for q, ans in qs]
            m = metrics(ranks)
            print("  " + fmt(name, m) + f"  [{time.time() - t:.1f}s]")
            if a.verbose:
                for (q, ans), r in zip(qs, ranks):
                    if r != 1:
                        print(f"    ✗ r={r} {ans} | {q[:36]} → {fn(q)[:3]}")
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
