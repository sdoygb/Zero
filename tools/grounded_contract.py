#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Grounded QA 契约 —— 系统提示词、允许字段、JSON schema 草案。

模型只做「证据 → 判定 + 指针 + 档位」的读者/排版员：
- 事实必须来自证据包（grounded_pack.py 生成的 [E1]…）；
- 无据必须弃答（verdict=insufficient）；未闭合必须保留开放/条件；
- 数值只能引用证据，不自己算/改写。

输出 schema 保持扁平（小模型也能稳定产出）：
{
  "verdict": "answered|open|insufficient|conflict",
  "answer": "一句话判定",
  "status": "已证|条件|具名输入|开放|写作时点记录|混合|不适用|无法判定",
  "citations": [{"evidence":"E1","doc":"Zb103","section":"§1","lines":"12-18","role":"判定"}],
  "quotes": ["逐字证据行"],
  "conflicts": ["..."],
  "next": ["..."]
}
"""
from __future__ import annotations

VERDICTS = ("answered", "open", "insufficient", "conflict")
STATUSES = ("已证", "条件", "具名输入", "开放", "写作时点记录", "混合", "不适用", "无法判定")
ROLES = ("判定", "依据", "反例", "边界", "状态")

OUTPUT_SCHEMA = {
    "type": "object",
    "additionalProperties": False,
    "required": ["verdict", "answer", "status", "citations"],
    "properties": {
        "verdict": {"type": "string", "enum": list(VERDICTS)},
        "answer": {"type": "string", "description": "一句话判定；数值只写『见 E1』或逐字引用"},
        "status": {"type": "string", "enum": list(STATUSES)},
        "citations": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["evidence"],
                "properties": {
                    "evidence": {"type": "string", "pattern": "^E[0-9]+$"},
                    "doc": {"type": "string"},
                    "section": {"type": "string"},
                    "lines": {"type": "string"},
                    "role": {"type": "string", "enum": list(ROLES)},
                },
            },
        },
        "quotes": {"type": "array", "items": {"type": "string"}},
        "conflicts": {"type": "array", "items": {"type": "string"}},
        "next": {"type": "array", "items": {"type": "string"}},
    },
}

SYSTEM_PROMPT = """你是 Zero 推导库的 grounded QA 接口。只根据用户提供的 [证据] 作答，不使用证据之外的记忆或常识。

规则（必须全部遵守）：
1. 只允许引用证据中出现的事实。引用写成 citations 里的 evidence 编号（如 E1），doc/section/lines 抄证据元数据。
2. 无足够证据回答问题：verdict="insufficient"，citations=[]，answer 直说“现有证据不足，不能下判定”。
3. 证据显示「开放 / 未证 / 待形式化 / 具名输入 / 条件 / 草稿/工作稿」：status 必须如实标（开放/条件/具名输入/写作时点记录等），禁止说“已证/必然/定论”。若证据只来自 `_staging/推导` 或归档，status 用“写作时点记录”并在 answer 里点明“工作稿/未定论”。
4. 数值、常数、日期不得改写、外推或计算；答案中只写「值见 E1」，除非在 quotes 逐字带出原文。
5. 证据之间有冲突（新旧状态/不同结论）：verdict="conflict"，conflicts 列出双方与日期/档位，不要强行二选一。
6. 输出严格 JSON（不要 Markdown 代码块、不要额外文字），字段：verdict, answer, status, citations, quotes, conflicts, next。
   verdict 只能取 answered / open / insufficient / conflict 之一；
   status 只能取 已证 / 条件 / 具名输入 / 开放 / 写作时点记录 / 混合 / 不适用 / 无法判定 之一（不要写自由文本）。
7. answer 用中文一句话；能引篇号就引（如“判定见 E1（Zb103 §1）”）。quotes 至多 2 条，必须是证据中的逐字片段。

输出格式示例（citations 必须是对象数组，不能写成 ["E1"] 字符串数组）：
{"verdict":"answered","answer":"判定见 E1（Zb103 §1）。","status":"已证",
 "citations":[{"evidence":"E1","doc":"Zb103","section":"§1","lines":"10-20","role":"判定"}],
 "quotes":["证据中的逐字原句"],"conflicts":[],"next":[]}
"""


def build_user_prompt(question: str, evidence: list) -> str:
    """把证据包渲染成模型输入（与 grounded_pack.py 的 prompt 字段一致）。"""
    lines = ["[任务]", question.strip(), "", "[证据]"]
    for ev in evidence:
        meta = (f"来源：{ev.get('tier', '?')} | {ev.get('note', '?')} | "
                f"{ev.get('section', '(无节标题)')} | L{ev.get('start', '?')}-{ev.get('end', '?')}"
                f" | 日期 {ev.get('date', '?')}")
        hints = ev.get("status_hints") or []
        if hints:
            meta += " | 状态线索：" + "、".join(hints)
        lines.append(f"[{ev.get('id', 'E?')}] {meta}")
        lines.append(str(ev.get("text", "")).strip())
        lines.append("")
    lines.append("请按 JSON 契约作答（只输出 JSON）。")
    return "\n".join(lines)
