#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""grounded_verify.py — 校验 Grounded QA 模型的 JSON 回答是否真正 grounded。

输入：证据包 JSON（grounded_pack.py 产物）+ 回答 JSON（模型输出）。
检查：
  1. schema/字段合法（verdict/status/枚举）
  2. citations 指向真实 evidence，doc 与证据一致
  3. quotes 必须逐字出现在被引证据里（空白归一后）
  4. answer 里的数值 token 必须在被引证据里出现（去掉 Zbxxx/§n/Ln/En/年份 后）
  5. 档位不越级：只引草稿/工作稿不得说「已证」；证据有「开放/未证/待形式化」不得说「已证/必然/定论」
  6. 结论一致性：insufficient 不能带 citations；conflict 需列冲突
用法：
  python3 tools/grounded_verify.py --pack pack.json --response resp.json
  python3 tools/grounded_verify.py --selftest
退出码：0 全过 / 1 有硬失败 / 2 用法或读取错误。
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import grounded_contract as gc  # noqa: E402

WS = re.compile(r"\s+")
CERTAIN_RE = re.compile(r"已证|必然|定论|一定|完全成立|严格证明")
OPEN_MARK_RE = re.compile(r"开放|未证|待形式化|不主张|工作稿|草稿|候选|未定论|未定|尚不|无法|写作时点")
NUM_RE = re.compile(r"\d+(?:\.\d+)?(?:[eE][+-]?\d+)?%?")


def norm_ws(s: str) -> str:
    return WS.sub(" ", str(s)).strip()


def strip_refs(s: str) -> str:
    t = str(s)
    t = re.sub(r"Z[a-zA-Z]{0,2}\d{3}", " ", t)  # Zb103 / Zc012 ...
    t = re.sub(r"§\s*\d+(?:\.\d+)*", " ", t)
    t = re.sub(r"\bL\d+(?:\s*[-–]\s*L?\d+)?\b", " ", t)
    t = re.sub(r"\bE\d+\b", " ", t)
    # 日期/文件名里的 8 位日期、P 编号（P15–P25 / Zero_P98）不是「物理数值」
    t = re.sub(r"\b(?:19|20)\d{2}[-/]\d{1,2}[-/]\d{1,2}\b", " ", t)
    t = re.sub(r"(?<!\d)(?:19|20)\d{6}(?!\d)", " ", t)
    t = re.sub(r"\b20\d{2}\b", " ", t)
    t = re.sub(r"\b[Pp]\d+(?:\s*[-–]\s*[Pp]?\d+)?\b", " ", t)
    return t


def extract_numbers(answer: str) -> list[str]:
    return NUM_RE.findall(strip_refs(answer))


def verify(response: dict, pack: dict) -> list[dict]:
    """返回 checks 列表：{name, ok, detail, hard}（hard=False 为提示）。"""
    checks: list[dict] = []

    def add(name: str, ok: bool, detail: str = "", hard: bool = True) -> None:
        checks.append({"name": name, "ok": bool(ok), "detail": detail, "hard": hard})

    if not isinstance(response, dict):
        add("schema", False, "response 不是 JSON object")
        return checks
    evs = {e.get("id"): e for e in (pack.get("evidence") or [])}
    verdict = response.get("verdict")
    status = response.get("status")
    answer = str(response.get("answer") or "")
    citations = response.get("citations")
    quotes = response.get("quotes") or []

    add("verdict", verdict in gc.VERDICTS, f"verdict={verdict!r}")
    add("status", status in gc.STATUSES, f"status={status!r}")
    add("answer", bool(answer.strip()), "answer 为空")

    cited = []
    if isinstance(citations, list):
        for i, c in enumerate(citations):
            eid = c.get("evidence") if isinstance(c, dict) else None
            if eid not in evs:
                add(f"citation[{i}].evidence", False, f"未知 evidence={eid!r}")
                continue
            ev = evs[eid]
            cited.append(ev)
            doc = c.get("doc")
            if doc:
                note = str(ev.get("note") or "")
                ok_doc = (str(doc) == note or str(doc) in str(ev.get("path", ""))
                          or (len(note) >= 4 and note in str(doc)))
                add(f"citation[{i}].doc", ok_doc, f"doc={doc!r} vs 证据 {ev.get('note')} / {ev.get('path')}")
            lines = c.get("lines")
            if lines:
                nums = [int(x) for x in re.findall(r"\d+", str(lines))]
                if len(nums) >= 2:
                    a, b = min(nums[0], nums[1]), max(nums[0], nums[1])
                    ov = not (b < int(ev.get("start", 0)) or a > int(ev.get("end", 10**9)))
                    add(f"citation[{i}].lines", ov,
                        f"lines={lines!r} vs 证据行 {ev.get('start')}-{ev.get('end')}", hard=False)
    else:
        add("citations", False, "citations 不是数组")

    cited_text = norm_ws(" ".join(str(e.get("text", "")) for e in cited))

    if quotes:
        for i, q in enumerate(quotes):
            qn = norm_ws(q)
            ok = bool(qn) and qn in cited_text
            add(f"quote[{i}]", ok, f"逐字匹配失败：{qn[:60]!r}" if not ok else "")

    # 数值必须来自被引证据
    if cited:
        bad_nums = []
        for num in extract_numbers(answer):
            if num not in cited_text:
                bad_nums.append(num)
        add("numbers", not bad_nums,
            f"answer 中未见于被引证据的数值：{bad_nums}" if bad_nums else "")
    else:
        add("numbers", True, "无引用证据，跳过数值检查")

    # 档位越级
    if cited:
        hints = " ".join(" ".join(e.get("status_hints") or []) for e in cited)
        all_nonformal = all(bool(e.get("is_draft")) or bool(e.get("is_memory")) for e in cited)
        combined = norm_ws(hints + " " + cited_text[:4000])
        if status == "已证" and all_nonformal:
            add("status_escalation", False, "只引用了草稿/暂存/记忆证据，不能标 已证")
        elif CERTAIN_RE.search(answer) and OPEN_MARK_RE.search(combined) and not OPEN_MARK_RE.search(answer):
            add("status_escalation", False, "证据含开放/未证/草稿标记，answer 却出现确定性断言")
        else:
            add("status_escalation", True)

    # verdict 一致性
    if verdict == "insufficient":
        add("insufficient_citations", len(citations or []) == 0, "insufficient 应不带 citations")
    elif verdict == "answered":
        add("answered_citations", len(citations or []) > 0, "answered 必须带至少一个 citation")
        if not isinstance(quotes, list) or len(quotes) == 0:
            add("answered_quotes", False, "answered 建议至少一条 quotes（逐字证据）", hard=False)
    elif verdict == "open":
        add("open_citations", len(citations or []) > 0, "open 也需引用证据（说明为何开放）", hard=False)
    elif verdict == "conflict":
        conf = response.get("conflicts")
        add("conflict_list", bool(conf) or bool(re.search(r"冲突|矛盾", answer)),
            "conflict 需在 conflicts 列出双方")

    return checks


def hard_failures(checks: list[dict]) -> list[dict]:
    return [c for c in checks if c.get("hard", True) and not c.get("ok")]


def selftest() -> int:
    fails = []

    def chk(cond, msg):
        print(f"  {'ok  ' if cond else 'FAIL'}  {msg}")
        if not cond:
            fails.append(msg)

    pack = {
        "question": "测试问题",
        "evidence": [
            {"id": "E1", "note": "Zb999", "path": "Zb999_测试.md", "section": "1 定义",
             "start": 10, "end": 20, "tier": "正式", "is_draft": False,
             "status_hints": ["判定"], "text": "判定：参数值 0.231164 由锚定给出，见 Zb999 §1。"},
            {"id": "E2", "note": "草案", "path": "_staging/推导/草案.md", "section": "草稿",
             "start": 1, "end": 10, "tier": "暂存·推导稿", "is_draft": True,
             "status_hints": ["开放", "工作稿"], "text": "这里只是草稿，开放，待形式化。"},
        ],
    }
    good = {
        "verdict": "answered", "answer": "参数值见 E1（Zb999 §1）。", "status": "已证",
        "citations": [{"evidence": "E1", "doc": "Zb999", "section": "1", "lines": "10-20", "role": "判定"}],
        "quotes": ["判定：参数值 0.231164 由锚定给出，见 Zb999 §1。"],
    }
    chk(not hard_failures(verify(good, pack)), "合法回答通过")
    bad_num = dict(good, answer="参数值是 0.999999。")
    chk(any(c["name"] == "numbers" and not c["ok"] for c in verify(bad_num, pack)), "捏造数值被抓")
    bad_quote = dict(good, quotes=["这句话不在证据里"])
    chk(any(c["name"] == "quote[0]" and not c["ok"] for c in verify(bad_quote, pack)), "伪造 quote 被抓")
    bad_ev = dict(good, citations=[{"evidence": "E9"}])
    chk(any(c["name"] == "citation[0].evidence" and not c["ok"] for c in verify(bad_ev, pack)), "未知 evidence 被抓")
    draft_cert = {
        "verdict": "answered", "answer": "已证。", "status": "已证",
        "citations": [{"evidence": "E2"}], "quotes": ["这里只是草稿，开放，待形式化。"],
    }
    chk(any(c["name"] == "status_escalation" and not c["ok"] for c in verify(draft_cert, pack)),
        "只引草稿说已证被抓")
    ins_bad = {"verdict": "insufficient", "answer": "证据不足", "status": "无法判定",
               "citations": [{"evidence": "E1"}]}
    chk(any(c["name"] == "insufficient_citations" and not c["ok"] for c in verify(ins_bad, pack)),
        "insufficient 带引用被抓")
    print("全部通过" if not fails else f"失败 {len(fails)} 项")
    return 0 if not fails else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="Grounded QA 回答校验器")
    ap.add_argument("--pack", help="证据包 JSON 路径")
    ap.add_argument("--response", help="回答 JSON 路径")
    ap.add_argument("--json", action="store_true", help="输出 JSON 报告")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.pack or not a.response:
        ap.error("需要 --pack 与 --response（或 --selftest）")
    try:
        pack = json.loads(Path(a.pack).read_text(encoding="utf-8"))
        resp = json.loads(Path(a.response).read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        print(f"读取失败：{exc}", file=sys.stderr)
        return 2
    checks = verify(resp, pack)
    hard = hard_failures(checks)
    report = {"ok": not hard, "hard_failures": len(hard), "checks": checks}
    if a.json:
        print(json.dumps(report, ensure_ascii=False, indent=2))
    else:
        for c in checks:
            if c.get("ok"):
                print(f"  ok    {c['name']}")
            else:
                print(f"  {'FAIL' if c.get('hard', True) else 'warn'}  {c['name']}: {c.get('detail', '')}")
        print("PASS" if not hard else f"FAIL ({len(hard)} hard failures)")
    return 0 if not hard else 1


if __name__ == "__main__":
    raise SystemExit(main())
