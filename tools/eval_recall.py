#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""eval_recall.py —— 召回命中率评测（内容层 / 改写层两套题）+ 融合权重网格。

口径（与 zretrieval.multi_search 的注释同一套）：
  内容层：从某篇正文抽一句（不是标题）当 query，正确答案＝该篇。
  改写层：人工把内容改写成不含原句词的问法，答案仍是该篇（查同义/换说法能力）。

输出 hit@1/3/5/8 与 MRR，分别给 BM25、细块向量、整节向量、三路融合（当前 RRF_W）。
`--diag` 另做权重网格（w_lex=1 固定，扫 w_fine × w_sec），不写索引。

用法：
  python3 tools/eval_recall.py                  # 40 条内容层 + 内置改写题
  python3 tools/eval_recall.py --diag           # 加权重网格
  python3 tools/eval_recall.py --n 60 --seed 7
"""
from __future__ import annotations

import argparse
import json
import random
import re
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import zretrieval as zr  # noqa: E402

SENT_SPLIT = re.compile(r"[。！？；\n]")
BAD_CHARS = set("$|#>`*_[]{}<>\\【】")
POOL = 60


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


def embed_batch(texts: list[str]) -> np.ndarray:
    """一次批量嵌入（带重试）；查询侧必须带 instruction。"""
    key = zr._sf_key()
    payload = {"model": zr.DEFAULT_MODEL,
               "input": [zr.INSTRUCT + t for t in texts],
               "dimensions": zr.DEFAULT_DIMS}
    body = json.dumps(payload).encode()
    last = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                "https://api.siliconflow.cn/v1/embeddings", data=body,
                headers={"Authorization": f"Bearer {key}", "Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                d = json.loads(r.read())
            E = np.asarray([x["embedding"] for x in d["data"]], dtype=np.float32)
            return E / np.linalg.norm(E, axis=1, keepdims=True)
        except Exception as exc:  # noqa: BLE001
            last = exc
            print(f"  embed retry {attempt + 1}: {type(exc).__name__}", file=sys.stderr)
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"批量嵌入失败：{last}")


def metrics(ranks, k_list=(1, 3, 5, 8)):
    n = len(ranks)
    out = {f"hit@{k}": sum(1 for r in ranks if r and r <= k) / n for k in k_list}
    out["MRR"] = sum((1 / r if r else 0) for r in ranks) / n
    out["n"] = n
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
    return (f"{name}: hit@1={m['hit@1']:.3f} hit@3={m['hit@3']:.3f} "
            f"hit@5={m['hit@5']:.3f} hit@8={m['hit@8']:.3f} MRR={m['MRR']:.3f} (n={m['n']})")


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
    ("元素周期表的骨架能不能从格点推出来", "Zb032"),
    ("超导的能隙方程怎么得到指数小的能隙", "Zb037"),
    ("常温超导在材料上差多远", "Zd003"),
    ("界面声子的频率够不够高", "Zd012"),
    ("把供声子的层和供电子的层分开行不行", "Zd005"),
    ("双缝条纹能不能在 L2 上产生", "Zb027"),
    ("临界温度由哪几个材料数决定", "Zd002"),
    ("社会里的利为什么是零和的", "Zs011"),
    ("战争与和平能不能用两态统计读出来", "Zs006"),
]


def run_three(qs, chunks, E, bm, fine, sec):
    """返回 {名称: 排名列表}；本地算，不再调 API。"""
    lex, fin, secr = [], [], []
    for i, (q, ans) in enumerate(qs):
        lex.append([c.note for _, c in bm.search(q, POOL)])
        fin.append([fine[1][j]["note"] for j in np.argsort(-(fine[0] @ E[i]))[:POOL]])
        secr.append([sec[1][j]["note"] for j in np.argsort(-(sec[0] @ E[i]))[:POOL]])
    return {"bm25": (lex, None), "fine": (fin, None), "sec": (secr, None)}


def fuse(lex, fin, sec, w, K=60, anchor=None):
    def dd(lst):
        out, seen = [], set()
        for n in lst:
            if n.startswith("README") or n in seen:
                continue
            seen.add(n)
            out.append(n)
        return out
    lex, fin, sec = dd(lex), dd(fin), dd(sec)
    score = {}
    for lst, wt in ((lex, w[0]), (fin, w[1]), (sec, w[2])):
        if wt == 0:
            continue
        for i, n in enumerate(lst, 1):
            if not n.startswith("README"):
                score[n] = score.get(n, 0.0) + wt / (K + i)
    order = [n for n in sorted(score, key=lambda x: -score[x])]
    # 锚定（与 zretrieval.multi_search 同口径）：BM25 篇级 top1 自信时置顶，但不丢向量结果
    if anchor and len(anchor) == 2:
        ratio = anchor[0][0] / max(anchor[1][0], 1e-9)
        top = anchor[0][1]
        if ratio >= zr.ROUTE_RATIO and top in order:
            order.remove(top)
            order.insert(0, top)
    return order


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--diag", action="store_true", help="加融合权重网格")
    a = ap.parse_args()

    chunks, bm = zr.load_corpus()
    print(f"语料 {len(chunks)} 块")
    qs1 = build_queries(chunks, a.n, a.seed)
    qs2 = [(q, n) for q, n in REWRITES if any(c.note == n for c in chunks)]
    print(f"内容层题 {len(qs1)} 条；改写层题 {len(qs2)} 条\n")

    allq = qs1 + qs2
    E = embed_batch([q for q, _ in allq])
    E1, E2 = E[:len(qs1)], E[len(qs1):]
    fine = zr._load_index(zr.FINE_INDEX)
    sec = zr._load_index(zr.COARSE_INDEX)
    print(f"细块索引 {fine[0].shape[0]} 块；整节索引 {sec[0].shape[0]} 块\n")

    def build(qs, E):
        """一次算好三路排名与 BM25 篇级置信度；网格只做加权，不重算 BM25/向量。"""
        ans = [a for _, a in qs]
        lex, fin, secr, anchors = [], [], [], []
        for i, (q, _) in enumerate(qs):
            hits = bm.search(q, POOL)
            lex.append([c.note for _, c in hits])
            fin.append([fine[1][j]["note"] for j in np.argsort(-(fine[0] @ E[i]))[:POOL]])
            secr.append([sec[1][j]["note"] for j in np.argsort(-(sec[0] @ E[i]))[:POOL]])
            seen, tops = set(), []
            for sc, c in hits:
                if c.note in seen:
                    continue
                seen.add(c.note)
                tops.append((sc, c.note))
                if len(tops) == 2:
                    break
            anchors.append(tops)
        return ans, lex, fin, secr, anchors

    def evaluate(B, w):
        ans, lex, fin, secr, anchors = B
        def mk(lst):
            return metrics([rank_of(lst[i], ans[i]) for i in range(len(ans))])
        res = {"bm25": mk(lex), "fine": mk(fin), "sec": mk(secr)}
        fused = [fuse(lex[i], fin[i], secr[i], w, anchor=anchors[i])
                 for i in range(len(ans))]
        res["fuse"] = metrics([rank_of(fused[i], ans[i]) for i in range(len(ans))])
        return res

    B1, B2 = build(qs1, E1), build(qs2, E2)
    w0 = (zr.RRF_W["lex"], zr.RRF_W["fine"], zr.RRF_W["sec"])
    for tag, B in (("内容层", B1), ("改写层", B2)):
        res = evaluate(B, w0)
        print(f"── {tag}（融合权重 lex={w0[0]} fine={w0[1]} sec={w0[2]}）")
        for k in ("bm25", "fine", "sec", "fuse"):
            print("  " + fmt(k, res[k]))
        print()

    if a.diag:
        print("── 权重网格（w_lex=1 固定；给 内容层hit@5 / 改写层hit@5 / 两题MRR均值）")
        rows = []
        for wf in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2):
            for ws in (0.0, 0.15, 0.3, 0.5):
                r1 = evaluate(B1, (1.0, wf, ws))["fuse"]
                r2 = evaluate(B2, (1.0, wf, ws))["fuse"]
                rows.append((r1["hit@5"], r2["hit@5"], (r1["MRR"] + r2["MRR"]) / 2, wf, ws))
        rows.sort(key=lambda x: -(x[0] + x[1]))
        for c5, r5, mrr, wf, ws in rows[:12]:
            print(f"  w_fine={wf:.1f} w_sec={ws:.2f}  内容@5={c5:.3f} 改写@5={r5:.3f} MRR均={mrr:.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
