#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""grounded_pack.py — 为一条问题构造 Grounded QA 证据包（[E1]…）。

复用现有检索栈：
  · zretrieval.load_corpus() 的 BM25 分块（含 节/起始行/档位）
  · zretrieval.local_recall() 的本地两视图（篇级）加分
  · 不调用模型、不联网、只读库。

输出 JSON：question / generated_at / mode / evidence[] / prompt（system+user 可直接喂模型）。
证据元数据：id, note, path, section, start, end, tier, tier_raw, is_draft, date, status_hints, text, score。
"""
from __future__ import annotations

import argparse
import datetime
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import grounded_contract as gc  # noqa: E402

STATUS_HINT_RE = re.compile(
    r"开放|未证|待形式化|不主张|具名输入|条件|判定|推导篇|构造篇|核查篇|方案篇|"
    r"草稿|工作稿|候选|待确认|边界|输入"
)
TIER_BOOST = {"正式": 1.25, "文档": 1.0, "暂存": 0.85, "归档": 0.6}

# 问句里的功能词/客套词：对 BM25 是噪声（尤其"是什么/怎么/库内/Zero"）。
# 只删多字短语与句末语气词，不删单字，避免误伤"中微子""目的"等词。
STOP_PHRASES = [
    "是什么", "什么样的", "什么", "怎么样", "怎么", "如何", "哪些", "是否",
    "有没有", "能不能", "可不可以", "可以", "请问", "为什么", "多少",
    "哪个", "哪几", "哪一", "库内", "库里", "Zero", "zero", "吗", "呢", "的", "了", "还是",
]
STOP_RE = re.compile("|".join(re.escape(x) for x in sorted(STOP_PHRASES, key=len, reverse=True)))
_TITLE_TOK_CACHE: dict[int, dict] = {}


def clean_query(q: str) -> str:
    """去掉问句功能词/标点，保留实词；空则回落原句。"""
    s = STOP_RE.sub(" ", q)
    s = re.sub(r"[？?。，,：:；;！!「」『』（）()\[\]“”\"'、\s]+", " ", s)
    s = " ".join(s.split()).strip()
    return s or q.strip()


def _display_tier(c, rel: str) -> tuple[str, bool]:
    is_draft = rel.startswith("_staging/")
    if rel.startswith("_staging/推导/"):
        return "暂存·推导稿", True
    if rel.startswith("_staging/"):
        return "暂存/归档", True
    return c.tier or "?", is_draft


def _status_hints(rel: str, text: str) -> list[str]:
    head = ""
    try:
        head = (ROOT / rel).read_text(encoding="utf-8", errors="ignore")[:1500]
    except OSError:
        pass
    seen = []
    for m in STATUS_HINT_RE.findall(head + "\n" + text[:600]):
        if m not in seen:
            seen.append(m)
    return seen[:6]


def _date(rel: str) -> str:
    try:
        return datetime.date.fromtimestamp((ROOT / rel).stat().st_mtime).isoformat()
    except OSError:
        return ""


MEMORY_ROOT = Path.home() / ".dsh" / "memory"
MEMORY_PROJECT = MEMORY_ROOT / "projects" / "--Users-oygb-Downloads-Zero--"


def search_memory(query: str, limit: int = 2, min_score: float = 0.16) -> list[dict]:
    """在 ~/.dsh/memory 的项目片/全局片里找与 query 词面重叠的条目（只读）。"""
    import zretrieval as zr
    q_toks = set(zr.tokenize(query))
    if not q_toks:
        return []
    files = []
    if MEMORY_PROJECT.is_dir():
        files += sorted(p for p in MEMORY_PROJECT.glob("*.md") if p.name != "MEMORY.md")
    topics = MEMORY_ROOT / "topics"
    if topics.is_dir():
        files += sorted(topics.glob("*.md"))
    hits = []
    for f in files:
        try:
            lines = f.read_text(encoding="utf-8", errors="ignore").splitlines()
        except OSError:
            continue
        for i, ln in enumerate(lines, 1):
            m = re.match(r"^\s*-\s+\[(\d{4}-\d{2}-\d{2})\]\s*(.+)$", ln)
            if not m:
                continue
            entry = m.group(2)
            toks = set(zr.tokenize(entry))
            if not toks:
                continue
            ov = len(q_toks & toks) / max(1, len(q_toks))
            if ov >= min_score:
                hits.append((ov, f, i, m.group(1), ln.strip()))
    hits.sort(key=lambda x: -x[0])
    out = []
    seen = set()
    for ov, f, i, date, text in hits:
        if text in seen:
            continue
        seen.add(text)
        out.append({
            "score": ov, "file": f, "line": i, "date": date,
            "text": text[:1600],
        })
        if len(out) >= limit:
            break
    return out


def build_pack(question: str, k: int = 6, max_chars: int = 7000, use_recall: bool = True,
               chunks=None, bm=None, searcher=None, clean: bool = True,
               use_memory: bool = True) -> dict:
    import zretrieval as zr

    question = question.strip()
    if chunks is None or bm is None:
        chunks, bm = zr.load_corpus()
    query = clean_query(question) if clean else question
    recall_scores: dict[str, float] = {}
    if use_recall:
        try:
            if searcher is not None:
                hits = searcher.search(query, k=12)
            else:
                hits, _ = zr.local_recall(query, k=12)
            recall_scores = {str(n): float(s) for n, s in hits}
        except Exception:
            recall_scores = {}

    title_tok = _TITLE_TOK_CACHE.get(id(chunks))
    if title_tok is None:
        title_tok = {}
        for c in chunks:
            if c.note not in title_tok:
                title_tok[c.note] = set(zr.tokenize(c.path))
        _TITLE_TOK_CACHE[id(chunks)] = title_tok
    q_toks = set(zr.tokenize(query))

    bm_hits = bm.search(query, 120)
    scored: list[tuple[float, object]] = []
    seen_keys = set()
    for score, c in bm_hits:
        key = (c.path, c.start)
        if key in seen_keys:
            continue
        seen_keys.add(key)
        s = float(score) * TIER_BOOST.get(c.tier, 0.75)
        if c.note in recall_scores:
            s *= 1.35 + min(0.5, recall_scores[c.note] * 10.0)
        tb = len(q_toks & title_tok.get(c.note, set())) / max(1, len(q_toks))
        s *= 1.0 + 0.4 * tb
        scored.append((s, c))

    # 召回篇的补充：top 召回篇若没有 BM25 命中块，取该篇中词面最接近的一块
    try:
        from zretrieval import tokenize
        by_note: dict[str, list] = {}
        for c in chunks:
            by_note.setdefault(c.note, []).append(c)
        have_notes = {c.note for _, c in scored[:max(k * 2, 8)]}
        for note, _rs in sorted(recall_scores.items(), key=lambda x: -x[1])[:8]:
            if note in have_notes:
                continue
            best = None
            best_ov = 0.0
            for c in by_note.get(note, []):
                toks = set(tokenize(c.text + " " + c.heading))
                ov = len(q_toks & toks) / max(1, len(q_toks))
                if ov > best_ov:
                    best_ov, best = ov, c
            if best is not None and best_ov > 0:
                scored.append((best_ov * 2.0, best))
    except Exception:
        pass

    scored.sort(key=lambda x: -x[0])
    evidence = []
    used_chars = 0
    used_notes = set()
    for score, c in scored:
        rel = str(c.path)
        # 一篇取一块：避免同一篇多节挤占证据位（覆盖率实验：per-note=1 比放开多中 4–5 题）
        if c.note in used_notes and evidence:
            continue
        text = c.text
        if used_chars + len(text) > max_chars and evidence:
            continue
        if len(text) > max_chars:
            text = text[:max_chars]
        used_notes.add(c.note)
        tier, is_draft = _display_tier(c, rel)
        start = int(c.start)
        end = start + text.count("\n")
        idx = len(evidence) + 1
        evidence.append({
            "id": f"E{idx}",
            "note": c.note,
            "path": rel,
            "section": c.heading,
            "start": start,
            "end": end,
            "tier": tier,
            "tier_raw": c.tier,
            "is_draft": is_draft,
            "date": _date(rel),
            "status_hints": _status_hints(rel, text),
            "text": text,
            "score": round(float(score), 4),
        })
        used_chars += len(text)
        if len(evidence) >= k:
            break

    if use_memory and len(evidence) < k + 2:
        try:
            for mh in search_memory(query, limit=2):
                if used_chars + len(mh["text"]) > max_chars and evidence:
                    continue
                idx = len(evidence) + 1
                evidence.append({
                    "id": f"E{idx}",
                    "note": f"记忆·{mh['file'].stem}",
                    "path": f"memory:{mh['file'].name}",
                    "section": f"记忆条目（{mh['date']}）",
                    "start": mh["line"],
                    "end": mh["line"],
                    "tier": "记忆·写作时点",
                    "tier_raw": "记忆",
                    "is_draft": False,
                    "is_memory": True,
                    "date": mh["date"],
                    "status_hints": sorted(set(STATUS_HINT_RE.findall(mh["text"])[:4])),
                    "text": mh["text"],
                    "score": round(float(mh["score"]), 4),
                })
                used_chars += len(mh["text"])
        except Exception:
            pass

    user_prompt = gc.build_user_prompt(question, evidence)
    return {
        "question": question,
        "generated_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "mode": "local-two-view+bm25" if use_recall else "bm25",
        "evidence": evidence,
        "prompt": gc.SYSTEM_PROMPT + "\n\n" + user_prompt,
        "user_prompt": user_prompt,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="构造 Grounded QA 证据包")
    ap.add_argument("question", nargs="?", help="问题")
    ap.add_argument("-k", type=int, default=6, help="最多证据块数（默认 6）")
    ap.add_argument("--max-chars", type=int, default=7000, help="证据总字符预算（默认 7000）")
    ap.add_argument("--no-recall", action="store_true", help="不用 local_recall 加分（仅 BM25）")
    ap.add_argument("--no-clean", action="store_true", help="不删问句功能词（用原句检索）")
    ap.add_argument("--no-memory", action="store_true", help="不把 ~/.dsh/memory 条目并入证据包")
    ap.add_argument("--out", help="写 JSON 到文件（否则 stdout）")
    ap.add_argument("--prompt-only", action="store_true", help="只打印 prompt 文本")
    a = ap.parse_args()
    if not a.question:
        ap.error("需要 question")
    pack = build_pack(a.question, k=a.k, max_chars=a.max_chars, use_recall=not a.no_recall,
                      clean=not a.no_clean, use_memory=not a.no_memory)
    if a.prompt_only:
        print(pack["prompt"])
        return 0
    text = json.dumps(pack, ensure_ascii=False, indent=2)
    if a.out:
        Path(a.out).write_text(text + "\n", encoding="utf-8")
        print(f"wrote {a.out}: {len(pack['evidence'])} evidence / {sum(len(e['text']) for e in pack['evidence'])} chars")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
