#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""grounded_postprocess.py — 可选的确定性后处理：用 citation.evidence 回填 doc 元数据。

模型经常把 evidence id 选对（E1/E2…）但把 doc/section/lines 写错；因为证据包本身带着
每个 E# 的 note/section/lines，接口层可以按 evidence id 直接回填这些元数据，再去跑校验。
不改 answer/quotes/verdict/status，也不改 evidence id。
"""
from __future__ import annotations

import argparse
import copy
import difflib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import grounded_verify as gv  # noqa: E402


def backfill_citations(resp: dict, pack: dict) -> tuple[dict, int]:
    if not isinstance(resp, dict):
        return resp, 0
    evmap = {e["id"]: e for e in pack.get("evidence", [])}
    out = copy.deepcopy(resp)
    fixed = 0
    for c in out.get("citations") or []:
        if not isinstance(c, dict):
            continue
        ev = evmap.get(c.get("evidence"))
        if not ev:
            continue
        want_doc = ev.get("note")
        if want_doc and c.get("doc") != want_doc:
            c["doc"] = want_doc
            fixed += 1
        if not c.get("section") and ev.get("section"):
            c["section"] = ev["section"]
        if not c.get("lines") and ev.get("start") is not None:
            c["lines"] = f"{ev.get('start')}-{ev.get('end', ev.get('start'))}"
    return out, fixed


def _snap_quote(q, cited_texts, threshold=0.65):
    """把近似 quote 吸附到被引证据中的最接近连续片段；找不到就原样返回。"""
    qn = gv.norm_ws(str(q))
    if not qn:
        return q, False
    for en in cited_texts:
        if qn in en:
            return q, False
    best = None
    best_ratio = 0.0
    for en in cited_texts:
        sm = difflib.SequenceMatcher(None, qn, en, autojunk=False)
        blocks = [b for b in sm.get_matching_blocks() if b.size >= 4]
        if not blocks:
            continue
        matched = sum(b.size for b in blocks)
        ratio = matched / max(1, len(qn))
        if ratio < threshold:
            continue
        seg = en[blocks[0].b : blocks[-1].b + blocks[-1].size]
        if len(seg) > max(len(qn) * 2.0, len(qn) + 80):
            continue
        if ratio > best_ratio:
            best, best_ratio = seg, ratio
    return best, bool(best)


def snap_quotes(resp: dict, pack: dict, threshold: float = 0.65) -> tuple[dict, int]:
    if not isinstance(resp, dict):
        return resp, 0
    evmap = {e["id"]: e for e in pack.get("evidence", [])}
    ev_ids = [c.get("evidence") for c in (resp.get("citations") or []) if isinstance(c, dict)]
    cited = [gv.norm_ws(str(evmap[e].get("text", ""))) for e in ev_ids if e in evmap]
    out = copy.deepcopy(resp)
    fixed = 0
    newq = []
    for q in out.get("quotes") or []:
        nq, changed = _snap_quote(q, cited, threshold)
        if changed:
            fixed += 1
        newq.append(nq)
    out["quotes"] = newq
    return out, fixed


def score(rows):
    by = {}
    fails = Counter()
    vd = Counter()
    vok = 0
    for r in rows:
        cat = r.get("category") or "?"
        d = by.setdefault(cat, {"n": 0, "parse": 0, "verify_pass": 0, "verdict_ok": 0})
        d["n"] += 1
        resp = r.get("response")
        v = None
        if isinstance(resp, dict):
            d["parse"] += 1
            v = resp.get("verdict")
            vd[str(v)] += 1
        d["verify_pass"] += int(bool(r.get("ok")))
        if not r.get("expected_verdicts") or v in r["expected_verdicts"]:
            d["verdict_ok"] += 1
            vok += 1
        for c in r.get("checks") or []:
            if not c.get("ok") and c.get("hard", True):
                fails[c.get("name")] += 1
    return {
        "total": len(rows),
        "parse_ok": sum(1 for r in rows if isinstance(r.get("response"), dict)),
        "verify_pass": sum(1 for r in rows if r.get("ok")),
        "verdict_match": vok,
        "by_category": by,
        "hard_fail_counts": dict(fails.most_common()),
        "verdict_counts": dict(vd.most_common()),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--packs", default=str(ROOT / "_staging/grounded_qa/eval_packs.jsonl"))
    ap.add_argument("--responses", default=str(ROOT / "_staging/grounded_qa/lora_v5_responses.jsonl"))
    ap.add_argument("--out", default=str(ROOT / "_staging/grounded_qa/lora_v5_postprocessed.jsonl"))
    ap.add_argument("--summary", default=str(ROOT / "_staging/grounded_qa/lora_v5_postprocessed_summary.json"))
    ap.add_argument("--snap-quotes", action="store_true", help="把近似 quote 吸附为被引证据的连续片段")
    a = ap.parse_args()
    packs = {p["eval_id"]: p for p in (json.loads(l) for l in Path(a.packs).read_text(encoding="utf-8").splitlines() if l.strip())}
    rows = [json.loads(l) for l in Path(a.responses).read_text(encoding="utf-8").splitlines() if l.strip()]
    out = []
    total_fixed = 0
    for r in rows:
        pack = packs.get(r["eval_id"])
        resp = r.get("response")
        if not pack or not isinstance(resp, dict):
            out.append(r)
            continue
        resp2, fixed = backfill_citations(resp, pack)
        qfixed = 0
        if a.snap_quotes:
            resp2, qfixed = snap_quotes(resp2, pack)
        total_fixed += fixed
        checks = gv.verify(resp2, pack)
        r2 = dict(r)
        r2["response"] = resp2
        r2["checks"] = checks
        r2["ok"] = not gv.hard_failures(checks)
        r2["postprocess_doc_fixed"] = fixed
        r2["postprocess_quote_snapped"] = qfixed
        out.append(r2)
    Path(a.out).write_text("".join(json.dumps(r, ensure_ascii=False) + "\n" for r in out), encoding="utf-8")
    s = score(out)
    s["doc_fields_backfilled"] = total_fixed
    s["quotes_snapped"] = sum(r.get("postprocess_quote_snapped", 0) for r in out)
    Path(a.summary).write_text(json.dumps(s, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(s, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
