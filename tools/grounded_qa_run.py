#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""grounded_qa_run.py — 用 DeepSeek API 跑 Grounded QA 基线（B0）。

读取 eval_packs.jsonl（或 --packs），对每题调用 OpenAI 兼容 chat/completions：
- 系统提示词 = grounded_contract.SYSTEM_PROMPT
- 用户提示词 = pack["user_prompt"]
- 解析 JSON 回答 → grounded_verify.verify() 校验 → 落盘 JSONL + 汇总报告。
API key：环境变量 DEEPSEEK_API_KEY，或 ~/.dsh/.credentials.yaml 的 refs.DEEPSEEK_API_KEY（只读，不打印）。
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json, re, sys, time, urllib.request, urllib.error
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import grounded_contract as gc  # noqa: E402
import grounded_verify as gv  # noqa: E402


def read_key():
    import os
    k = os.environ.get("DEEPSEEK_API_KEY")
    if k:
        return k
    p = Path.home() / ".dsh" / ".credentials.yaml"
    txt = p.read_text(encoding="utf-8")
    inrefs = False
    for line in txt.splitlines():
        if line.startswith("refs:"):
            inrefs = True
            continue
        if inrefs:
            if line and not line.startswith(" "):
                break
            m = re.match(r"\s{2}([A-Za-z_][A-Za-z0-9_]*):\s*(.+)$", line)
            if m and m.group(1) == "DEEPSEEK_API_KEY":
                return m.group(2).strip().strip("\"'")
    raise SystemExit("DEEPSEEK_API_KEY 未找到（env 或 ~/.dsh/.credentials.yaml）")


def parse_json_obj(text: str):
    s = str(text or "").strip()
    s = re.sub(r"^```(?:json)?\s*", "", s)
    s = re.sub(r"\s*```$", "", s)
    try:
        return json.loads(s)
    except Exception:
        pass
    dec = json.JSONDecoder()
    i = s.find("{")
    if i >= 0:
        try:
            obj, _ = dec.raw_decode(s[i:])
            if isinstance(obj, dict):
                return obj
        except Exception:
            pass
    return None


def call_one(args, key, pack):
    url = args.base.rstrip("/") + "/chat/completions"
    body = {
        "model": args.model,
        "messages": [
            {"role": "system", "content": gc.SYSTEM_PROMPT},
            {"role": "user", "content": pack.get("user_prompt") or pack.get("prompt") or ""},
        ],
        "temperature": 0,
        "max_tokens": args.max_tokens,
        "stream": False,
    }
    if args.thinking == "off":
        body["thinking"] = {"type": "disabled"}
    req = urllib.request.Request(
        url,
        data=json.dumps(body, ensure_ascii=False).encode("utf-8"),
        headers={"Authorization": f"Bearer {key}", "Content-Type": "application/json"},
    )
    t0 = time.time()
    try:
        with urllib.request.urlopen(req, timeout=args.timeout) as r:
            data = json.load(r)
        msg = (data.get("choices") or [{}])[0].get("message") or {}
        raw = msg.get("content") or ""
        resp = parse_json_obj(raw)
        usage = data.get("usage") or {}
        err = None
    except Exception as exc:  # noqa: BLE001
        raw, resp, usage, err = "", None, {}, f"{type(exc).__name__}: {exc}"
    checks = gv.verify(resp, pack) if isinstance(resp, dict) else [
        {"name": "parse", "ok": False, "detail": err or "响应不是 JSON object", "hard": True}
    ]
    hard = gv.hard_failures(checks)
    return {
        "eval_id": pack.get("eval_id"),
        "category": pack.get("category"),
        "question": pack.get("question"),
        "expected_verdicts": pack.get("expected_verdicts"),
        "expected_docs": pack.get("expected_docs"),
        "model": args.model,
        "raw": raw,
        "response": resp,
        "usage": usage,
        "error": err,
        "checks": checks,
        "ok": not hard,
        "seconds": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--packs", default=str(ROOT / "_staging/grounded_qa/eval_packs.jsonl"))
    ap.add_argument("--out", default=str(ROOT / "_staging/grounded_qa/b0_responses.jsonl"))
    ap.add_argument("--summary", default=str(ROOT / "_staging/grounded_qa/b0_summary.json"))
    ap.add_argument("--model", default="deepseek-flash")
    ap.add_argument("--base", default="https://api.deepseek.com")
    ap.add_argument("--max-tokens", type=int, default=1200)
    ap.add_argument("--timeout", type=int, default=90)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--thinking", choices=["off", "on"], default="off",
                    help="off=关思考（默认，JSON 更稳/省 token）；on=开思考")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--missing-only", action="store_true", help="跳过 out 里已有且 ok 的 eval_id")
    args = ap.parse_args()

    packs = [json.loads(l) for l in Path(args.packs).read_text(encoding="utf-8").splitlines() if l.strip()]
    if args.limit:
        packs = packs[: args.limit]
    existing = {}
    outp = Path(args.out)
    if args.missing_only and outp.exists():
        for l in outp.read_text(encoding="utf-8").splitlines():
            if l.strip():
                try:
                    r = json.loads(l)
                    if r.get("ok") and r.get("eval_id"):
                        existing[r["eval_id"]] = r
                except Exception:
                    pass
    todo = [p for p in packs if p.get("eval_id") not in existing]
    key = read_key()
    print(f"packs={len(packs)} existing_ok={len(existing)} todo={len(todo)} model={args.model} workers={args.workers}")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = {ex.submit(call_one, args, key, p): p for p in todo}
        for i, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            r = fut.result()
            results.append(r)
            if i % 10 == 0 or i == len(todo):
                print(f"  {i}/{len(todo)} done; last={r['eval_id']} ok={r['ok']} {r['seconds']}s", flush=True)
    # 合并 existing
    merged = list(existing.values()) + results
    order = {p["eval_id"]: i for i, p in enumerate(packs)}
    merged.sort(key=lambda r: order.get(r.get("eval_id"), 10**6))
    outp.write_text("".join(json.dumps(r, ensure_ascii=False) + "\n" for r in merged), encoding="utf-8")

    # summary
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
    summary = {
        "model": args.model,
        "total": len(merged),
        "parse_ok": sum(1 for r in merged if isinstance(r.get("response"), dict)),
        "verify_pass": sum(1 for r in merged if r.get("ok")),
        "by_category": by_cat,
        "hard_fail_counts": dict(fails.most_common()),
        "verdict_counts": dict(verdicts.most_common()),
        "tokens": {"prompt": token_in, "completion": token_out},
        "seconds": sum(float(r.get("seconds") or 0) for r in merged),
    }
    Path(args.summary).write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
