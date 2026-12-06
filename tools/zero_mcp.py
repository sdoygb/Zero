#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zero_mcp.py —— 把 Zero 库包成 MCP server（stdio，零第三方依赖）

给 Claude Desktop / Cursor / 任何 MCP 客户端用：让模型自己来查这 293 篇，
而不是等人把文件贴进去。

三个工具：
  zero_search(query, k)   BM25 检索，返回篇号 + 标题 + 命中片段
  zero_read(id, offset)   读某篇正文（编号或篇名前缀，如 Zb072）
  zero_prior(query)       只看「定理/判定/开放/具名输入」这类判定行

用法（客户端配置）：
  {"mcpServers": {"zero": {"command": "python3",
    "args": ["/Users/oygb/Downloads/Zero/tools/zero_mcp.py"]}}}

自检：
  python3 tools/zero_mcp.py --selftest
"""
from __future__ import annotations

import json
import math
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PREFIXES = ("Zb", "Zc", "Zd", "Zs")
PROTO = "2024-11-05"
SERVER = {"name": "zero-vault", "version": "0.1.0"}

TOOLS = [
    {
        "name": "zero_search",
        "description": "在 Zero 库（293 篇中文推导稿）里做 BM25 检索。返回篇号、标题与命中片段。",
        "inputSchema": {
            "type": "object",
            "properties": {
                "query": {"type": "string", "description": "检索词，中文或英文"},
                "k": {"type": "integer", "description": "返回条数，默认 8", "default": 8},
            },
            "required": ["query"],
        },
    },
    {
        "name": "zero_read",
        "description": "读某一篇的正文。id 可给篇号（Zb072）或篇名前缀。",
        "inputSchema": {
            "type": "object",
            "properties": {
                "id": {"type": "string"},
                "offset": {"type": "integer", "description": "起始字符偏移，默认 0", "default": 0},
                "limit": {"type": "integer", "description": "最多返回字符数，默认 6000", "default": 6000},
            },
            "required": ["id"],
        },
    },
    {
        "name": "zero_prior",
        "description": "只看库里已有的判定行（定理／判定／开放／具名输入），回答「这件事以前判过没有」。",
        "inputSchema": {
            "type": "object",
            "properties": {
                "query": {"type": "string"},
                "k": {"type": "integer", "default": 6},
            },
            "required": ["query"],
        },
    },
]

DOCS: list[dict] = []
_DF: dict[str, int] = {}
_AVGDL = 0.0
_ZR = None   # zretrieval 模块（能导入就用它的两视图召回，质量比本地 BM25 好）


def _tokens(text: str) -> list[str]:
    text = text.lower()
    out = re.findall(r"[a-z0-9_]+", text)
    cjk = re.findall(r"[\u4e00-\u9fff]+", text)
    for run in cjk:
        if len(run) == 1:
            out.append(run)
        for i in range(len(run) - 1):
            out.append(run[i:i + 2])
    return out


def load() -> None:
    global _DF, _AVGDL, _ZR
    files = sorted(f for f in os.listdir(ROOT) if f.endswith(".md") and f[:2] in PREFIXES)
    for f in files:
        m = re.match(r"([A-Za-z]{2}\d{3})", f)
        if not m:
            continue
        text = open(os.path.join(ROOT, f), encoding="utf-8").read()
        title = text.splitlines()[0].lstrip("# ").strip() if text else f
        toks = _tokens(text)
        tf: dict[str, int] = {}
        for t in toks:
            tf[t] = tf.get(t, 0) + 1
        DOCS.append({"id": m.group(1), "file": f, "title": title,
                     "text": text, "tf": tf, "dl": max(len(toks), 1)})
    df: dict[str, int] = {}
    for d in DOCS:
        for t in d["tf"]:
            df[t] = df.get(t, 0) + 1
    _DF = df
    _AVGDL = sum(d["dl"] for d in DOCS) / max(len(DOCS), 1)
    try:
        sys.path.insert(0, os.path.join(ROOT, "tools"))
        import zretrieval as zr  # noqa: PLC0415
        zr.local_recall("warmup", 1)      # 建/载索引一次，之后查询很快
        _ZR = zr
    except Exception:  # noqa: BLE001
        _ZR = None


def bm25(query: str, k: int) -> list[tuple[float, dict]]:
    q = _tokens(query)
    n = len(DOCS)
    scored = []
    for d in DOCS:
        s = 0.0
        for t in q:
            f = d["tf"].get(t, 0)
            if not f:
                continue
            idf = math.log(1 + (n - _DF.get(t, 0) + 0.5) / (_DF.get(t, 0) + 0.5))
            s += idf * f * 2.2 / (f + 1.2 * (0.25 + 0.75 * d["dl"] / _AVGDL))
        if d["id"].lower() in query.lower():
            s += 20.0
        if s > 0:
            scored.append((s, d))
    scored.sort(key=lambda x: -x[0])
    return scored[:max(1, min(k, 30))]


def snippet(text: str, query: str, width: int = 220) -> str:
    for t in _tokens(query):
        i = text.lower().find(t)
        if i >= 0:
            a = max(0, i - width // 3)
            return re.sub(r"\s+", " ", text[a:a + width]).strip()
    return re.sub(r"\s+", " ", text[:width]).strip()


def recall(query: str, k: int) -> list[tuple[float, dict]]:
    """优先用 zretrieval 的两视图召回；失败退回本地 BM25。"""
    if _ZR is not None:
        by_id = {d["id"]: d for d in DOCS}
        out = []
        hits, _ = _ZR.local_recall(query, k)
        for note, score in hits:
            d = by_id.get(note)
            if d:
                out.append((float(score), d))
        if out:
            return out
    return bm25(query, k)


def call(name: str, args: dict) -> str:
    if name == "zero_search":
        q = str(args.get("query", "")).strip()
        hits = recall(q, int(args.get("k", 8)))
        if not hits:
            return "没有命中。换同义词再试，或直接用 zero_read 读某一篇。"
        lines = [f"命中 {len(hits)} 篇：", ""]
        for s, d in hits:
            lines.append(f"{d['id']}  {d['title']}")
            lines.append(f"  {snippet(d['text'], q)}")
            lines.append("")
        return "\n".join(lines)
    if name == "zero_read":
        key = str(args.get("id", "")).strip().upper()
        d = next((x for x in DOCS if x["id"].upper() == key), None) or \
            next((x for x in DOCS if key and key in x["id"].upper() or key in x["title"]), None)
        if not d:
            return f"找不到 {key}。用 zero_search 先找篇号。"
        off = max(0, int(args.get("offset", 0)))
        lim = max(200, min(int(args.get("limit", 6000)), 30000))
        body = d["text"][off:off + lim]
        tail = "" if off + lim >= len(d["text"]) else f"\n\n…（还有 {len(d['text']) - off - lim} 字符，用 offset={off + lim} 继续）"
        return f"# {d['id']} {d['title']}\n\n{body}{tail}"
    if name == "zero_prior":
        q = str(args.get("query", "")).strip()
        hits = recall(q, int(args.get("k", 6)))
        pat = re.compile(r"(定理|判定|开放|具名输入|命题|推论)")
        out = []
        for s, d in hits:
            rows = [ln.strip() for ln in d["text"].splitlines() if pat.search(ln) and len(ln.strip()) > 20]
            if rows:
                out.append(f"{d['id']}  {d['title']}")
                out.extend("  " + r[:240] for r in rows[:6])
                out.append("")
        return "\n".join(out) or "没有既有的判定行命中。"
    raise ValueError(f"unknown tool {name}")


def reply(obj: dict) -> None:
    sys.stdout.write(json.dumps(obj, ensure_ascii=False) + "\n")
    sys.stdout.flush()


def handle(msg: dict) -> None:
    mid = msg.get("id")
    method = msg.get("method", "")
    if method == "initialize":
        reply({"jsonrpc": "2.0", "id": mid, "result": {
            "protocolVersion": PROTO, "capabilities": {"tools": {}}, "serverInfo": SERVER}})
    elif method in ("notifications/initialized", "notifications/cancelled"):
        return
    elif method == "tools/list":
        reply({"jsonrpc": "2.0", "id": mid, "result": {"tools": TOOLS}})
    elif method == "tools/call":
        params = msg.get("params") or {}
        name = params.get("name", "")
        args = params.get("arguments") or {}
        try:
            text = call(name, args)
            reply({"jsonrpc": "2.0", "id": mid,
                   "result": {"content": [{"type": "text", "text": text}], "isError": False}})
        except Exception as exc:  # noqa: BLE001
            reply({"jsonrpc": "2.0", "id": mid,
                   "result": {"content": [{"type": "text", "text": f"error: {exc}"}], "isError": True}})
    elif method == "ping":
        reply({"jsonrpc": "2.0", "id": mid, "result": {}})
    else:
        if mid is not None:
            reply({"jsonrpc": "2.0", "id": mid,
                   "error": {"code": -32601, "message": f"method not found: {method}"}})


def serve() -> None:
    load()
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            msg = json.loads(line)
        except json.JSONDecodeError:
            continue
        handle(msg)


def selftest() -> int:
    load()
    print(f"docs={len(DOCS)} vocab={len(_DF)}")
    for q in ("选记录的行列式截断", "μ* 库仑赝势", "Tc 覆盖 1051"):
        hits = recall(q, 3)
        print(f"\n[{q}] ->", [(d['id'], d['title'][:24]) for _, d in hits])
    print("\nread:", call("zero_read", {"id": "Zb072", "limit": 120}).splitlines()[0])
    print("prior lines:", len(call("zero_prior", {"query": "库仑赝势", "k": 3}).splitlines()))
    return 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    serve()
