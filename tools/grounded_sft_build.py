#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""grounded_sft_build.py — 构造 Grounded QA 的 SFT 数据集（teacher + 程序校验）。

流程：
  1. 取 conclusions.jsonl 中未被 eval_set 用到的结论 → teacher 改写成 1 个自然问题；
  2. grounded_pack 建证据包（默认不含 memory 条目，可用 --memory 打开）；
  3. deepseek-flash 按 grounded_contract 契约作答 → grounded_verify 校验；
     失败时把校验错误回喂重试一次；
  4. 另造一批 out-of-scope 负例（应答 insufficient）；
  5. 输出 sft_all.jsonl / sft_train.jsonl / sft_dev.jsonl / sft_report.json。
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import re
import sys
import time
import urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import grounded_contract as gc  # noqa: E402
import grounded_pack as gp  # noqa: E402
import grounded_verify as gv  # noqa: E402
from grounded_qa_run import read_key, parse_json_obj  # noqa: E402

EVAL = ROOT / "_staging/grounded_qa/eval_set.jsonl"
LEDGER = ROOT / "_staging/检索台账/conclusions.jsonl"
OUTDIR = ROOT / "_staging/grounded_qa"

NEG_QUESTIONS = [
    "请给出 Zero 对 2026 年奥斯卡最佳影片的预测。",
    "Zero 理论里，如何给红烧肉调味？",
    "Zero 对明天上海天气的判定是什么？",
    "请给出 Zero 推导的比特币价格公式。",
    "Zero 对《红楼梦》作者是谁的定理是什么？",
    "Zero 对 2026 年 F1 世界冠军的判定？",
    "请写出 Zero 中关于咖啡因半衰期的定理编号。",
    "Zero 对某款智能手机电池续航的预测是什么？",
    "Zero 理论如何计算一部电影的票房？",
    "Zero 对企鹅迁徙路线的判定是什么？",
    "Zero 对 2026 年高考作文题目的预测？",
    "Zero 对猫为什么喜欢纸箱的定理？",
    "Zero 对下周油价走势的判定？",
    "Zero 中关于熊猫饮食的推导篇是哪一篇？",
    "Zero 对莫扎特交响曲和声结构的定理是什么？",
    "Zero 对 2026 年世界杯决赛比分的判定是什么？",
]


def chat(key, model, system, user, max_tokens=1200, thinking_off=True, timeout=90):
    url = "https://api.deepseek.com/chat/completions"
    body = {
        "model": model,
        "messages": [{"role": "system", "content": system}, {"role": "user", "content": user}],
        "temperature": 0,
        "max_tokens": max_tokens,
        "stream": False,
    }
    if thinking_off:
        body["thinking"] = {"type": "disabled"}
    req = urllib.request.Request(
        url, data=json.dumps(body, ensure_ascii=False).encode("utf-8"),
        headers={"Authorization": f"Bearer {key}", "Content-Type": "application/json"},
    )
    t0 = time.time()
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = json.load(r)
        msg = (data.get("choices") or [{}])[0].get("message") or {}
        return msg.get("content") or "", data.get("usage") or {}, None, round(time.time() - t0, 2)
    except Exception as exc:  # noqa: BLE001
        return "", {}, f"{type(exc).__name__}: {exc}", round(time.time() - t0, 2)


QGEN_SYSTEM = """你是 Zero 库的数据集构造员。把一条「结论台账」改写成若干自然中文问题，供检索问答模型使用。
要求：
- 像用户会问的问题，不要出现「根据台账」「这条结论」等字样；
- 不泄露答案，不出现 Zbxxx/Zcxxx/Zdxxx/Zsxxx 篇号和 § 节号；
- 每个问题必须能靠查阅 Zero 库（篇、笔记、推导稿）回答；多个问题问法要不同（对象/判定/边界/输入/档位）；
- 只输出 JSON：{"questions":["...", "..."]}。"""


def gen_question(key, model, claim, timeout, n=1):
    user = f"结论：{claim}\n请生成 {n} 个问题（JSON）。"
    raw, usage, err, sec = chat(key, model, QGEN_SYSTEM, user, max_tokens=500, timeout=timeout)
    obj = parse_json_obj(raw)
    qs = []
    if isinstance(obj, dict):
        if isinstance(obj.get("questions"), list):
            qs = [str(x) for x in obj["questions"]]
        elif isinstance(obj.get("question"), str):
            qs = [obj["question"]]
    out = []
    for q in qs:
        q = str(q).strip()
        if not q or re.search(r"Z[a-zA-Z]{0,2}\d{3}", q) or len(q) > 140:
            continue
        if q not in out:
            out.append(q)
    if not out:
        return [], usage, err or "question parse failed", sec
    return out[:n], usage, None, sec


def gen_answer(key, model, pack, timeout):
    raw, usage, err, sec = chat(key, model, gc.SYSTEM_PROMPT, pack["user_prompt"],
                                max_tokens=1200, timeout=timeout)
    resp = parse_json_obj(raw)
    checks = gv.verify(resp, pack) if isinstance(resp, dict) else [
        {"name": "parse", "ok": False, "detail": err or "非 JSON", "hard": True}]
    hard = gv.hard_failures(checks)
    return resp, raw, checks, hard, usage, err, sec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--claims", type=int, default=80)
    ap.add_argument("--per-claim", type=int, default=1)
    ap.add_argument("--negatives", type=int, default=16)
    ap.add_argument("--model", default="deepseek-flash")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--timeout", type=int, default=90)
    ap.add_argument("--memory", action="store_true", help="证据包也合入 ~/.dsh/memory 条目（默认关）")
    ap.add_argument("--outdir", default=str(OUTDIR))
    args = ap.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    key = read_key()

    # 已用于 eval 的台账下标
    eval_rows = [json.loads(l) for l in EVAL.read_text(encoding="utf-8").splitlines() if l.strip()]
    used_idx = set()
    for r in eval_rows:
        m = re.match(r"conclusions\.jsonl#(\d+)", r.get("source") or "")
        if m:
            used_idx.add(int(m.group(1)))
    ledger = [json.loads(l) for l in LEDGER.read_text(encoding="utf-8").splitlines() if l.strip()]
    pool = [(i, row) for i, row in enumerate(ledger) if i not in used_idx and len(row.get("claim", "")) >= 15]
    pool = pool[: args.claims]
    print(f"eval_used={len(used_idx)} ledger={len(ledger)} train_claims={len(pool)} model={args.model}")

    # Phase 1: 生成问题
    q_items = []  # (i, j, claim, question)
    usage_tot = {"prompt_tokens": 0, "completion_tokens": 0}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(gen_question, key, args.model, row["claim"], args.timeout, args.per_claim): (i, row)
                for i, row in pool}
        for fut in concurrent.futures.as_completed(futs):
            i, row = futs[fut]
            qs, u, err, sec = fut.result()
            for k in ("prompt_tokens", "completion_tokens"):
                usage_tot[k] += int(u.get(k) or 0)
            for j, q in enumerate(qs):
                q_items.append((i, j, row["claim"], q))
    print(f"questions generated: {len(q_items)}/{len(pool)}")

    # Phase 2: 建证据包（串行复用缓存）
    import local_search as ls
    import zretrieval as zr
    chunks, bm = zr.load_corpus()
    searcher, _ = ls.load_or_build(ROOT, verbose=False)
    packs = {}
    for i, j, claim, q in q_items:
        packs[f"C{i}_{j}"] = gp.build_pack(q, k=6, chunks=chunks, bm=bm, searcher=searcher,
                                           use_memory=args.memory)
    # 负例包
    neg_packs = {}
    for j, q in enumerate(NEG_QUESTIONS[: args.negatives]):
        neg_packs[j] = gp.build_pack(q, k=6, chunks=chunks, bm=bm, searcher=searcher,
                                     use_memory=args.memory)

    # Phase 3: teacher 作答 + 校验（含一次重试）
    def answer_task(item_id, kind, q, claim, pack, source=""):
        resp, raw, checks, hard, usage, err, sec = gen_answer(key, args.model, pack, args.timeout)
        retried = False
        if isinstance(resp, dict) and hard:
            retried = True
            errs = "; ".join(f"{c['name']}: {c.get('detail','')[:100]}" for c in hard[:3])
            raw2, usage2, err2, sec2 = chat(
                key, args.model, gc.SYSTEM_PROMPT,
                pack["user_prompt"] + f"\n\n上次输出未通过程序校验：{errs}。请只输出修正后的 JSON。",
                max_tokens=1200, timeout=args.timeout)
            resp2 = parse_json_obj(raw2)
            checks2 = gv.verify(resp2, pack) if isinstance(resp2, dict) else [
                {"name": "parse", "ok": False, "detail": err2 or "非 JSON", "hard": True}]
            hard2 = gv.hard_failures(checks2)
            if not hard2 or not hard:
                resp, raw, checks, hard = resp2, raw2, checks2, hard2
            for k in ("prompt_tokens", "completion_tokens"):
                usage[k] = int(usage.get(k) or 0) + int(usage2.get(k) or 0)
            sec = round(sec + sec2, 2)
        ok = isinstance(resp, dict) and not hard
        return {
            "id": item_id, "kind": kind, "question": q, "claim": claim, "source": source,
            "pack": pack, "response": resp, "raw": raw, "checks": checks,
            "ok": ok, "retried": retried, "usage": usage, "err": err, "seconds": sec,
        }

    results = []
    tasks = [(f"C{i}_{j}", "positive", q, claim, packs[f"C{i}_{j}"], f"conclusions.jsonl#{i}")
             for i, j, claim, q in q_items]
    tasks += [(f"N{j}", "negative", q, "", neg_packs[j], "manual-negative")
              for j, q in enumerate(NEG_QUESTIONS[: args.negatives])]
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(answer_task, *t): t for t in tasks}
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            r = fut.result()
            result = r
            results.append(result)
            for k in ("prompt_tokens", "completion_tokens"):
                usage_tot[k] += int(r["usage"].get(k) or 0)
            done += 1
            if done % 10 == 0 or done == len(tasks):
                print(f"  answered {done}/{len(tasks)}", flush=True)

    # 筛选与落盘
    examples = []
    stats = Counter()
    for r in results:
        resp = r["response"] or {}
        ver = resp.get("verdict")
        ok = r["ok"]
        if r["kind"] == "negative":
            keep = ok and ver == "insufficient"
        else:
            # 正例里 teacher 判断 insufficient 也保留：训练"证据不足就弃答"的纪律
            keep = ok and ver in ("answered", "open", "insufficient")
        stats[f"{r['kind']}:{'pass' if ok else 'fail'}"] += 1
        stats[f"{r['kind']}:verdict:{ver}"] += 1
        if not keep:
            continue
        assistant = json.dumps(resp, ensure_ascii=False, separators=(",", ":"))
        rec = {
            "id": r["id"],
            "kind": r["kind"],
            "category": ("insufficient" if (r["kind"] == "negative" or ver == "insufficient")
                         else ("open" if ver == "open" else "answered")),
            "messages": [
                {"role": "system", "content": gc.SYSTEM_PROMPT},
                {"role": "user", "content": r["pack"]["user_prompt"]},
                {"role": "assistant", "content": assistant},
            ],
            "meta": {
                "question": r["question"], "claim": r["claim"], "verdict": ver,
                "status": resp.get("status"), "citations": resp.get("citations"),
                "retried": r["retried"], "source": r.get("source") or "",
            },
        }
        examples.append(rec)

    # 按 id 稳定分 train/dev（每 8 个取 1 个 dev）
    def _key(x):
        m = re.match(r"C(\d+)_(\d+)$", x["id"])
        if m:
            return (0, int(m.group(1)), int(m.group(2)))
        m = re.match(r"N(\d+)$", x["id"])
        return (1, int(m.group(1)) if m else 0, 0)
    examples.sort(key=_key)
    train, dev = [], []
    for n, rec in enumerate(examples):
        (dev if n % 8 == 7 else train).append(rec)
    allp = outdir / "sft_all.jsonl"
    allp.write_text("".join(json.dumps(r, ensure_ascii=False) + "\n" for r in examples), encoding="utf-8")
    (outdir / "sft_train.jsonl").write_text(
        "".join(json.dumps({"messages": r["messages"]}, ensure_ascii=False) + "\n" for r in train), encoding="utf-8")
    (outdir / "sft_dev.jsonl").write_text(
        "".join(json.dumps({"messages": r["messages"]}, ensure_ascii=False) + "\n" for r in dev), encoding="utf-8")
    report = {
        "model": args.model, "claims_used": len(pool), "questions": len(q_items),
        "negatives_asked": len(neg_packs), "kept": len(examples),
        "train": len(train), "dev": len(dev),
        "usage": usage_tot, "stats": dict(stats),
        "kept_by_category": dict(Counter(r["category"] for r in examples)),
    }
    (outdir / "sft_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
