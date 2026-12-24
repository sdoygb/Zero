#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""grounded_sft_trim.py — 只保留 assistant 实际引用的证据块（负例保留前 2 块），缩短 SFT prompt。

原因：原 SFT 每题 6 块证据，Qwen 分词后 p50 5525 tokens（max 6498），T4 16GB 上 QLoRA 在
seq=6144 时 backward OOM（torch 2.11/transformers 5.20.2）。只留被引证据（+负例留 2 块）可把
p50 降到 ~2.6k，seq=4096 可覆盖约 86% 样本。
用法：python3 tools/grounded_sft_trim.py --src _staging/grounded_qa/sft --dst _staging/grounded_qa/sft_cited
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path


def split_user(s: str):
    i = s.find("[证据]\n")
    if i < 0:
        return s, {}, ""
    head = s[: i + len("[证据]\n")]
    rest = s[i + len("[证据]\n") :]
    j = rest.rfind("\n请按 JSON 契约作答")
    if j < 0:
        j = len(rest)
    evtext, footer = rest[:j], rest[j:]
    ms = list(re.finditer(r"(?m)^\[(E\d+)\] ", evtext))
    blocks = {}
    for k, m in enumerate(ms):
        end = ms[k + 1].start() if k + 1 < len(ms) else len(evtext)
        blocks[m.group(1)] = evtext[m.start():end]
    return head, blocks, footer


def trim_record(rec: dict) -> tuple[dict, dict]:
    msgs = rec["messages"]
    ans = json.loads(msgs[2]["content"])
    cited = [c.get("evidence") for c in (ans.get("citations") or []) if isinstance(c, dict) and c.get("evidence")]
    head, blocks, footer = split_user(msgs[1]["content"])
    if not blocks:
        return rec, {"before": 0, "after": 0}
    if cited:
        keep = [e for e in blocks if e in set(cited)]
    else:
        keep = list(blocks)[:2]  # insufficient 负例：留前两块作"证据不足"上下文
    new_user = head + "".join(blocks[e] for e in keep) + footer
    out = json.loads(json.dumps(rec, ensure_ascii=False))
    out["messages"][1]["content"] = new_user
    out["meta"]["evidence_trimmed"] = {"kept": keep, "before": len(blocks)}
    return out, {"before": len(blocks), "after": len(keep)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="_staging/grounded_qa/sft")
    ap.add_argument("--dst", default="_staging/grounded_qa/sft_cited")
    a = ap.parse_args()
    src, dst = Path(a.src), Path(a.dst)
    dst.mkdir(parents=True, exist_ok=True)
    rows = [json.loads(l) for l in (src / "sft_all.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    out, stats = [], Counter()
    for r in rows:
        o, s = trim_record(r)
        out.append(o)
        stats["before_blocks"] += s["before"]
        stats["after_blocks"] += s["after"]
        stats["n"] += 1
    # 与 build_sft 一致的 8:1 切分（按 sft_all 顺序）
    train, dev = [], []
    for n, r in enumerate(out):
        (dev if n % 8 == 7 else train).append(r)
    (dst / "sft_all.jsonl").write_text("".join(json.dumps(r, ensure_ascii=False) + "\n" for r in out), encoding="utf-8")
    (dst / "sft_train.jsonl").write_text(
        "".join(json.dumps({"messages": r["messages"]}, ensure_ascii=False) + "\n" for r in train), encoding="utf-8")
    (dst / "sft_dev.jsonl").write_text(
        "".join(json.dumps({"messages": r["messages"]}, ensure_ascii=False) + "\n" for r in dev), encoding="utf-8")
    rep = {"n": len(out), "train": len(train), "dev": len(dev),
           "avg_blocks_before": round(stats["before_blocks"] / stats["n"], 2),
           "avg_blocks_after": round(stats["after_blocks"] / stats["n"], 2),
           "categories": dict(Counter(r["category"] for r in out))}
    (dst / "trim_report.json").write_text(json.dumps(rep, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(rep, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
