#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""grounded_qa_recheck.py — 对已落盘的 B0 回答重跑新的 grounded_verify（不再调模型）。"""
import argparse
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import grounded_verify as gv  # noqa: E402


def summarize(merged):
    by_cat = {}
    fails = Counter()
    verdicts = Counter()
    token_in = token_out = 0
    for r in merged:
        cat = r.get("category") or "?"
        d = by_cat.setdefault(cat, {"n": 0, "parse": 0, "verify_pass": 0, "verdict_ok": 0})
        d["n"] += 1
        d["parse"] += int(isinstance(r.get("response"), dict))
        d["verify_pass"] += int(bool(r.get("ok")))
        v = (r.get("response") or {}).get("verdict") if isinstance(r.get("response"), dict) else None
        verdicts[str(v)] += 1
        ev = r.get("expected_verdicts")
        if not ev or v in ev:
            d["verdict_ok"] += 1
        for c in r.get("checks") or []:
            if not c.get("ok") and c.get("hard", True):
                fails[c.get("name")] += 1
        u = r.get("usage") or {}
        token_in += int(u.get("prompt_tokens") or 0)
        token_out += int(u.get("completion_tokens") or 0)
    return {
        "total": len(merged),
        "parse_ok": sum(1 for r in merged if isinstance(r.get("response"), dict)),
        "verify_pass": sum(1 for r in merged if r.get("ok")),
        "by_category": by_cat,
        "hard_fail_counts": dict(fails.most_common()),
        "verdict_counts": dict(verdicts.most_common()),
        "tokens": {"prompt": token_in, "completion": token_out},
        "seconds": sum(float(r.get("seconds") or 0) for r in merged),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--packs", default=str(ROOT / "_staging/grounded_qa/eval_packs.jsonl"))
    ap.add_argument("--responses", default=str(ROOT / "_staging/grounded_qa/b0_responses.jsonl"))
    ap.add_argument("--summary", default=str(ROOT / "_staging/grounded_qa/b0_summary.json"))
    a = ap.parse_args()
    packs = {p["eval_id"]: p for p in (json.loads(l) for l in Path(a.packs).read_text(encoding="utf-8").splitlines() if l.strip())}
    rows = [json.loads(l) for l in Path(a.responses).read_text(encoding="utf-8").splitlines() if l.strip()]
    for r in rows:
        pack = packs.get(r.get("eval_id"))
        if not pack or not isinstance(r.get("response"), dict):
            continue
        r["checks"] = gv.verify(r["response"], pack)
        r["ok"] = not gv.hard_failures(r["checks"])
    Path(a.responses).write_text("".join(json.dumps(r, ensure_ascii=False) + "\n" for r in rows), encoding="utf-8")
    s = summarize(rows)
    Path(a.summary).write_text(json.dumps(s, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(s, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
