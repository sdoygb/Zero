#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zfind.py — Zero 库的检索器 ＋ 否定结论门 ＋ 写作机检。

为什么存在：库有 143 篇正式稿、500+ 篇文档/暂存。靠 grep 扫一两篇就下
"库里没有／不能导出"的结论，已经出过错（Z102 层间耦合、D87 连续极限）。
本工具把"查得够不够"变成可检查的条件，而不是靠记性。

子命令
  preflight                 开工卡 ＋ 库况 ＋ 台账（每会话第一条命令）
  search "词1 词2" --family obj|syn|pos|hist
                            查库；打印「必读（标题命中）」「正文命中」「片段＋行号」
  recall "用大白话问的问题"   第 0 步：全语料召回（本地两视图，含 `_staging` 与归档目录）
  prior "词"                库里关于该词的**既有判定**行（定理／判定／开放／具名输入）
  read Z117 Z120            登记已读（结论门据此判定）
  conclude --claim "…"      结论门：族不全／必读未读／已读<3 篇 ⟹ 拒绝（退出码 1）
  lint <篇>                 写作机检：断语／工作痕迹／悬空篇号／开放无背靠
  groups [--audit]          同义词族；--audit 列出库内 0 命中的死词
  selftest                  工具自检（改过本文件必跑）

查询族（family）的含义
  obj  = 对象名（要判定的东西）        syn = 同义／别名（换一套词再查）
  pos  = 正面形式（导出／定理／构造／已证）  hist = 既有判定（开放／判定／具名输入）
  否定性结论要求四族齐全；正面结论至少三族且必须含 obj＋syn。

退出码：0 = 通过；1 = 拒绝／有命中；2 = 用法错误。
"""
import argparse
import importlib.util
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# 篇号模式：`Z{可选小写前缀}{三位数}_` —— 既认 Z001，也认 Zb001（重写库的前缀）
NOTE_RE = re.compile(r"^Z([a-z]{0,2})(\d{3})_")
NOTE_ID_RE = re.compile(r"^Z([a-z]{0,2})(\d{3})$")
NOTE_GLOB = "Z*[0-9][0-9][0-9]_*.md"
REF_RE = re.compile(r"Z([a-z]{0,2})(\d{3})")


def note_id(name):
    """文件名／key → 篇号（`Zb001`）；不是篇则 None。"""
    stem = Path(str(name)).stem
    m = NOTE_RE.match(stem)
    return f"Z{m.group(1)}{int(m.group(2)):03d}" if m else None


def note_prefix_num(pid):
    """篇号 `Zb012` → (`Zb`, 12)。"""
    m = NOTE_ID_RE.match(pid or "")
    return (f"Z{m.group(1)}", int(m.group(2))) if m else (None, None)
DEFAULT_LEDGER = ROOT / "_staging" / "检索台账"
GROUPS_PATH = ROOT / "tools" / "zfind_groups.json"


def apply_vault(vault=None):
    """把检索根切到 vault（`--vault` 或环境变量 ZERO_VAULT）。

    用途：库改名／换库时，旧库仍要可查——只需传 vault 指向另一棵树，
    不动本脚本所在位置。未给则保持“本文件上两级目录”的默认行为。
    """
    global ROOT, DEFAULT_LEDGER, GROUPS_PATH
    if not vault:
        return
    new = Path(vault).expanduser().resolve()
    if not new.is_dir():
        raise SystemExit(f"--vault 不是目录：{new}")
    if not (new / "tools").is_dir():
        raise SystemExit(f"--vault 下没有 tools/，不像 Zero 库：{new}")
    ROOT = new
    DEFAULT_LEDGER = ROOT / "_staging" / "检索台账"
    GROUPS_PATH = ROOT / "tools" / "zfind_groups.json"

# 不参与检索的路径片段（快照会把同一篇复制多份，污染召回）
EXCLUDE = (
    ".git", "tools", "__pycache__", ".obsidian", ".DS_Store",
    "zenodo_tools", "zhihu_publish", "github_tools",
    "_snapshot", "移出_", "归档_",
    "pdf_src",  # _staging/pdf_src 是正式篇的导出源码副本，进语料会让同一篇命中两次
)
TIER_WEIGHT = {"篇": 1.25, "文档": 1.0, "暂存": 0.85, "旧稿": 0.6}
# 显示口径：与 zretrieval 的档位一致（内部键不变，只改展示）
TIER_LABEL = {"篇": "正式", "文档": "文档", "暂存": "暂存", "旧稿": "旧稿"}

# 第一阶段池 = 正式篇＋文档，另加用户声明的主文章区 `_staging/推导`。
# 其余暂存仍只在第一阶段 0 命中时降级或 `--staging` 强制时参与，
# 避免 4000+ 篇暂存（第三方项目/归档外工作稿）在词法上糊住正式篇。
ACTIVE_STAGING_PREFIX = "_staging/推导/"


def first_stage_pool(all_docs=None):
    """第一阶段检索池：篇＋文档＋`_staging/推导`（后者仍按暂存档低权重）。"""
    all_docs = docs() if all_docs is None else all_docs
    return [d for d in all_docs
            if d["tier"] in ("篇", "文档")
            or (d["tier"] == "暂存" and d.get("rel", "").startswith(ACTIVE_STAGING_PREFIX))]

# 判定型标记词：只用来找"既有判定"，不算对象名，也不触发必读（否则「导出」命中 50 篇标题）
MARKER = {"导出", "定理", "构造", "已证", "判定", "开放", "具名输入", "存在",
          "不能", "不可能", "排除", "缺", "没有", "证明", "定义"}

NEG_RE = re.compile(r"(不能|无法|不可|不可能|不存在|没有|排除|排除掉|不行|未导出|未证|缺|做不到|不成立)")
JUDGE_RE = re.compile(r"(定理|判定|开放|具名输入|已证|导出|构造|不能|不可能|排除|不存在|未)")
ASCII_TERM = re.compile(r"^[A-Za-z][A-Za-z0-9_.^+\-]*$")


# ─────────────────────────── 语料 ───────────────────────────

def _excluded(part: str) -> bool:
    return part in EXCLUDE or part.startswith(("移出_", "归档_", "_snapshot", "_backup"))


def tier_of(rel: Path):
    parts = rel.parts
    if len(parts) == 1:
        return "篇" if NOTE_RE.match(parts[0]) else None
    top = parts[0]
    if top == "_staging":
        return "暂存"
    if top == "paper":
        return "旧稿"
    if top == "QM":
        return "文档"
    if top in ("notes", "docs"):
        # 合并库（2026-11-24）：Zb/Zc/Zd/Zs 四类篇的笔记分别住在 notes/zb|zc|zd|zs。
        # 笔记是推导过程与反例的来源，按「文档」档进语料（权重低于正式篇）。
        return "文档"
    if top == "ZeroGPU" and ((len(parts) > 1 and parts[1] == "doc") or parts[-1] == "README.md"):
        return "文档"
    if top == "ZeroLean" and parts[-1] == "README.md":
        return "文档"
    return None


CORPUS_CACHE = "zfind_corpus_cache.pkl"
# 遍历时整棵剪掉的目录（15G 大件；里面没有可检索的正式篇/笔记）
PRUNE = {
    ".git", "tools", "__pycache__", ".obsidian", "zenodo_tools",
    "zhihu_publish", "github_tools", "pdf_export", "visual", "figures",
    "ZeroLean", "ZeroReal", "results",
}


def _corpus_files():
    """按固定顺序列出参与语料的文件；tier_of 决定档位。

    用 os.walk 剪枝而不是 rglob：15G 的库里 rglob 全部 md 要 1.5s，
    剪掉大件目录后只走真正放文档的分支。
    """
    out = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames
                             if not _excluded(d) and d not in PRUNE)
        for name in sorted(filenames):
            if not name.endswith(".md") or name == "README.md":
                continue
            p = Path(dirpath) / name
            try:
                rel = p.relative_to(ROOT)
            except ValueError:
                continue
            tier = tier_of(rel)
            if tier:
                out.append((p, rel, tier))
    return out


def _corpus_signature(files):
    """rel + mtime + size 的指纹；任一文件增删改都会换指纹。"""
    import hashlib
    h = hashlib.sha1()
    for p, rel, tier in files:
        try:
            st = p.stat()
        except OSError:
            continue
        h.update(f"{rel}|{st.st_mtime_ns}|{st.st_size}|{tier}\n".encode())
    return h.hexdigest()


def load_docs():
    """读全部语料；带 pickle 缓存（全库 4000 篇读全文约 2s，缓存后约 0.15s）。"""
    import pickle

    files = _corpus_files()
    sig = _corpus_signature(files)
    cache = ROOT / "ZeroReal" / "results" / CORPUS_CACHE
    if cache.exists():
        try:
            blob = pickle.loads(cache.read_bytes())
            if blob.get("sig") == sig and blob.get("vault") == str(ROOT):
                return blob["docs"]
        except Exception:  # noqa: BLE001 —— 坏缓存只该降级成重读
            pass

    docs = []
    for p, rel, tier in files:
        try:
            text = p.read_text(encoding="utf-8")
        except (UnicodeDecodeError, OSError):
            continue
        low = text.lower()
        heads = [ln.strip() for ln in text.split("\n") if ln.lstrip().startswith("#")]
        fname = p.name[:-3]
        docs.append({
            "name": p.name,
            "key": fname,
            "rel": str(rel),
            "tier": tier,
            "text": text,
            "low": low,
            "heads": "\n".join(heads),
            "heads_low": "\n".join(heads).lower(),
            "fname_low": fname.lower(),
        })
    try:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_bytes(pickle.dumps({"sig": sig, "vault": str(ROOT), "docs": docs}))
    except OSError:
        pass
    return docs

_LAZY = {"docs": None}


def docs():
    """惰性加载全部可检索文档；audit/lint 不需要它（省 ~1.5s）。"""
    if _LAZY["docs"] is None:
        _LAZY["docs"] = load_docs()
    return _LAZY["docs"]



def count(hay: str, term: str) -> int:
    """出现次数。纯 ASCII 词加字母边界（避免 GR 命中 graph）；CJK 直接数。"""
    t = term.lower()
    if ASCII_TERM.match(term):
        pat = r"(?<![A-Za-z])" + re.escape(t) + r"(?![A-Za-z])"
        return len(re.findall(pat, hay, re.IGNORECASE))
    return hay.count(t)


def split_terms(q: str):
    parts = re.split(r"[\s,，、;；|]+", q.strip())
    out = []
    for p in parts:
        p = p.strip(" \t\"'“”‘’()（）[]【】")
        if p:
            out.append(p)
    return out


def load_groups():
    try:
        data = json.loads(GROUPS_PATH.read_text(encoding="utf-8"))
        return [list(g) for g in data.get("groups", [])]
    except (OSError, json.JSONDecodeError):
        return []


def expand(terms, groups=None):
    groups = groups if groups is not None else load_groups()
    out = []
    for t in terms:
        for g in groups:
            if t in g or any(x.lower() == t.lower() for x in g):
                for x in g:
                    if x not in out:
                        out.append(x)
                break
        if t not in out:
            out.append(t)
    return out


# ─────────────────────────── 排名 ───────────────────────────

def rank(terms, expanded, pool=None):
    """对 pool（默认全语料）打分。

    两阶段检索用：先对「正式篇＋文档＋`_staging/推导`」打分，0 命中再对全库降级，
    这样常见查询不必扫 4000+ 篇其它暂存，又能让主文章区的推导稿与正式篇同场排序。
    """
    pool = docs() if pool is None else pool
    n = len(pool)
    # 判定型标记词（导出/定理/判定/开放…）只用来找既有判定，不参与打分：
    # 否则 pos/hist 查询会被「导出」这种高频词带成"命中 143 篇"。
    scored = [t for t in expanded if t not in MARKER] or expanded
    idf, df = {}, {}
    for t in scored:
        df[t] = sum(1 for d in pool
                    if count(d["fname_low"] + "\n" + d["heads_low"], t) or count(d["low"], t))
        idf[t] = math.log((n + 1) / (df[t] + 1)) + 1.0
    rows = []
    for d in pool:
        tb = sum(count(d["fname_low"] + "\n" + d["heads_low"], t) for t in scored)
        bb = {t: count(d["low"], t) for t in scored}
        total = sum(bb.values())
        if not total:
            continue
        score = 0.0
        for t in scored:
            c = bb[t]
            if c:
                score += idf[t] * (1.0 + math.log1p(c))
            ttl = count(d["fname_low"] + "\n" + d["heads_low"], t)
            if ttl:
                score += idf[t] * 5.0 * min(ttl, 3)
        score *= TIER_WEIGHT.get(d["tier"], 1.0)
        obj_terms = [t for t in terms if t not in MARKER] or terms
        primary_title = any(count(d["fname_low"] + "\n" + d["heads_low"], p) > 0 for p in obj_terms)
        rows.append({
            "doc": d["name"], "tier": d["tier"], "score": score,
            "primary_title": primary_title,
            "per": {t: bb[t] for t in scored if bb[t]},
            "tb": tb,
        })
    rows.sort(key=lambda r: -r["score"])
    return rows, df, idf


def doc_by_name(name):
    for d in docs():
        if d["name"] == name:
            return d
    return None


def snippet(d, terms, width=70):
    for t in terms:
        i = d["low"].find(t.lower())
        if i >= 0:
            line = d["text"].count("\n", 0, i) + 1
            s, e = max(0, i - width), min(len(d["text"]), i + width)
            frag = d["text"][s:e].replace("\n", " ")
            return f"L{line}: …{frag}…"
    return ""


# ─────────────────────────── 台账 ───────────────────────────

def L() -> Path:
    return Path(os.environ.get("ZFIND_LEDGER", str(DEFAULT_LEDGER)))


def window_path() -> Path:
    return L() / "current.json"


def load_window():
    p = window_path()
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return None


def save_window(w):
    L().mkdir(parents=True, exist_ok=True)
    window_path().write_text(json.dumps(w, ensure_ascii=False, indent=1), encoding="utf-8")


def new_window():
    return {"id": time.strftime("%Y-%m-%dT%H:%M:%S"), "queries": [], "reads": [], "concluded": None}


def append_jsonl(name, obj):
    L().mkdir(parents=True, exist_ok=True)
    with open(L() / name, "a", encoding="utf-8") as f:
        f.write(json.dumps(obj, ensure_ascii=False) + "\n")


def resolve_doc(s):
    s = s.strip()
    if s.endswith(".md"):
        s = s[:-3]
    hits = [d for d in docs() if d["key"] == s]
    if hits:
        return hits[0]
    if NOTE_ID_RE.fullmatch(s):             # 篇号：优先正式篇（Z001／Zb001）
        form = [d for d in docs() if d["tier"] == "篇" and d["key"].startswith(s + "_")]
        if len(form) == 1:
            return form[0]
        if len(form) > 1:
            raise SystemExit(f"「{s}」在正式篇里有 {len(form)} 篇同名号："
                             + ", ".join(d["key"][:30] for d in form))
    hits = [d for d in docs() if d["key"].startswith(s + "_")]
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        cand = ", ".join(d["key"][:30] for d in hits[:6])
        raise SystemExit(f"「{s}」有歧义：{cand}")
    # 召回层能送到归档/暂存稿（D50／D51 这类决定性反证不在 zfind 语料里），
    # 那些篇也必须能登记已读，否则门的"召回前 N 篇已读"永远补不上。
    if "/" not in s and "\\" not in s:
        found = []
        for pat in (f"{s}.md", f"{s}_*.md"):
            for p in sorted(ROOT.rglob(pat)):
                rel = p.relative_to(ROOT)
                if any(part.startswith(".") or part in ("node_modules", "tools")
                       for part in rel.parts[:-1]):
                    continue
                found.append((p, rel))
            if found:
                break
        if len(found) == 1:
            p, rel = found[0]
            return {"name": p.stem, "key": p.stem, "tier": tier_of(rel)}
        if len(found) > 1:
            raise SystemExit(f"「{s}」有歧义：" + ", ".join(p.stem[:40] for p, _ in found[:6]))
    return None


# ─────────────────────────── 命令 ───────────────────────────

def cmd_search(a):
    terms = split_terms(a.query)
    if not terms:
        print("用法：zfind.py search \"词1 词2\" --family obj")
        return 2
    expanded = expand(terms)
    # 两阶段：先扫「正式篇＋文档＋_staging/推导」；0 命中才降级扫全库（含其余暂存）。
    # 其它暂存会在词法上糊住正式篇（实测 ClimX 稿挤掉 MoB2 标定），也占 97% 的加载量；
    # `_staging/推导` 是用户声明的主文章区，按暂存档低权重进第一阶段。
    staged = bool(getattr(a, "staging", False))
    pool = None if staged else first_stage_pool()
    rows, df, _ = rank(terms, expanded, pool)
    escalated = False
    if pool is not None and not rows:
        rows, df, _ = rank(terms, expanded)
        escalated = True
    dead = [t for t in expanded if df.get(t, 0) == 0]
    # --prefix 只保留指定编号族（Zb/Zc/Zd/Zs）的篇：合并库后跨主题词会互相挤占必读席位
    prefixes = [x.strip() for x in (getattr(a, "prefix", "") or "").split(",") if x.strip()]
    if prefixes:
        rows = [r for r in rows
                if note_prefix_num(note_id(r["doc"]))[0] in prefixes]
    must = [r for r in rows if r["primary_title"] and r["tier"] == "篇"]
    refs = [r for r in rows if r["primary_title"] and r["tier"] != "篇"]
    formal = [r for r in rows if r["tier"] == "篇"]
    # 门要求的那一份（分数 >= 最高分 50%，至多 8 篇）；JSON 与文本都用它
    top_score = max((r["score"] for r in must), default=1.0) or 1.0
    kept_here = [r for r in must if r["score"] >= MUSTREAD_KEEP * top_score][:MUSTREAD_CAP]

    wide = a.family in ("obj", "syn") and len(must) > MUSTREAD_CAP
    if wide and not getattr(a, "json", False):
        print(f"⚠ 标题命中 {len(must)} 篇——词偏宽。建议加限定词或换同义词；"
              f"结论门只会要求其中分数前 {MUSTREAD_CAP} 且 >=最高分 {int(MUSTREAD_KEEP*100)}% 的。")

    w = load_window()
    if not w or w.get("concluded"):
        w = new_window()
    w["queries"].append({
        "family": a.family,
        "terms": terms,
        "expanded": expanded,
        "hits": [{"doc": r["doc"], "score": round(r["score"], 3),
                  "primary_title": r["primary_title"], "tier": r["tier"]} for r in rows[:400]],
    })
    save_window(w)

    hits = []
    for r in rows[:a.top]:
        d = doc_by_name(r["doc"])
        hits.append({
            "doc": r["doc"],
            "key": d["key"],
            "tier": r["tier"],
            "score": round(r["score"], 1),
            "per": " ".join(f"{t}×{c}" for t, c in sorted(r["per"].items(), key=lambda kv: -kv[1])[:4]),
            "snippet": snippet(d, terms),
        })
    data = {
        "ok": True,
        "family": a.family,
        "terms": terms,
        "expanded": expanded,
        "dead": dead,
        "total": len(rows),
        "formal": len(formal),
        "searchable": len(docs()),
        "must_read": [r["doc"] for r in must],
        "must_read_kept": sorted({r["doc"].split("_")[0] for r in kept_here}),
        "wide_terms": bool(wide),
        "refs": [r["doc"] for r in refs],
        "hits": hits,
    }
    if getattr(a, "json", False):
        print(json.dumps(data, ensure_ascii=False))
        return 0

    print(f"━━ 查询族 {a.family}｜词：{' '.join(terms)}")
    print(f"   同义扩展：{'、'.join(x for x in expanded if x not in terms) or '（无）'}")
    print(f"   可搜 {len(docs())} 篇（正式 {sum(1 for d in docs() if d['tier'] == '篇')}）；"
          f"第一阶段池 {len(pool) if pool is not None else len(docs())} 篇；本题命中 {len(rows)} 篇")
    if prefixes:
        print(f"   编号族过滤：{'、'.join(prefixes)}（其余前缀不参与排序与必读）")
    if escalated:
        print("   ⓘ 正式篇＋文档＋_staging/推导 0 命中，已降级扫全库（含其余暂存）")
    if dead:
        print(f"   ⚠ 库内 0 命中：{'、'.join(dead)}（拼写？该换说法？）")
    if must:
        kept_n, total_n = len(kept_here), len(must)
        shown = sorted(r["doc"].split("_")[0] for r in kept_here)
        if kept_n == total_n:
            print(f"   ★ 必读（正式篇标题命中，{len(must)} 篇）：{'  '.join(shown)}")
        else:
            print(f"   ★ 必读（门要求 {kept_n}/{total_n} 篇，按分截断）：{'  '.join(shown)}"
                  f"　（其余 {total_n - kept_n} 篇标题命中但分低）")
    else:
        print("   ★ 必读（正式篇标题命中）：无 —— 没有任何正式篇的标题含这个词，别据此说库里没有")
    if refs:
        print(f"   参考（暂存/文档标题命中，{len(refs)} 篇）："
              + "；".join(r["doc"][:36] for r in refs[:6]))
    for r in rows[:a.top]:
        d = doc_by_name(r["doc"])
        per = " ".join(f"{t}×{c}" for t, c in sorted(r["per"].items(), key=lambda kv: -kv[1])[:4])
        print(f"   [{TIER_LABEL.get(r['tier'], r['tier'])}] {d['key'][:44]:<44} score={r['score']:6.1f}  {per}")
        sn = snippet(d, terms)
        if sn:
            print(f"        {sn}")
    print(f"   正式篇命中 {len(formal)} 篇；正文命中明细见上（只列前 {a.top}，--top 可调）")
    print("   ⓘ zfind 的语料不含归档（归档_／移出_／快照）；要覆盖归档用 "
          "`zretrieval.py query ... --multi`")
    return 0


# ─────────────────────── 第 0 步：全语料召回 ───────────────────────

ZRETRIEVAL = Path(__file__).resolve().parent / "zretrieval.py"
RECALL_K = 8


def short_of(name: str) -> str:
    """篇名 → 短名。Z020_长时间演化 → Z020；零散文档（D51／zero_closure）原样。

    注意：文档名里可能带小数点（如 `CASMI榜首分析_0.550…`）。`Path.stem` 会把
    「0.550」的最后一个点当后缀分界、截成 `…_0`，与带 `.md` 的登记名对不上——
    先取 basename、按已知扩展名去尾，再匹配篇号。
    """
    base = Path(str(name)).name
    stem = re.sub(r"\.(md|markdown|txt|json|csv)$", "", base, flags=re.I)
    m = NOTE_RE.match(stem)
    return f"Z{m.group(1)}{int(m.group(2)):03d}" if m else stem


def recall_search(text: str, k: int = RECALL_K, timeout: int = 180) -> dict:
    """全语料召回（本地两视图，含归档目录）。失败抛 RuntimeError。"""
    if not ZRETRIEVAL.exists():
        raise RuntimeError(f"缺 {ZRETRIEVAL}")
    try:
        p = subprocess.run(
            [sys.executable, str(ZRETRIEVAL), "--vault", str(ROOT),
             "query", text, "--k", str(k), "--multi", "--json"],
            cwd=str(ROOT), capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"zretrieval 超时（>{timeout}s）")
    out = p.stdout or ""
    i = out.find("{")
    if i < 0:
        raise RuntimeError(((p.stderr or out).strip() or "无输出")[:400])
    try:
        return json.loads(out[i:])
    except json.JSONDecodeError as exc:
        raise RuntimeError(f"zretrieval JSON 解析失败：{exc}")


def cmd_recall(a):
    text = a.text.strip()
    if not text:
        print('用法：zfind.py recall "用大白话问的问题"')
        return 2
    k = max(1, min(int(a.k), 20))
    data: dict
    try:
        data = recall_search(text, k)
    except RuntimeError as exc:
        data = {"ok": False, "error": str(exc), "hits": [], "mode": ""}
    hits = data.get("hits") or []
    if data.get("ok"):
        w = load_window()
        if not w or w.get("concluded"):
            w = new_window()
        w.setdefault("queries", []).append({
            "family": "recall",
            "terms": [text],
            "expanded": [],
            "mode": data.get("mode", ""),
            "hits": [{"doc": h.get("note", ""), "score": h.get("score", 0.0),
                      "tier": h.get("tier", "?"), "primary_title": False} for h in hits],
        })
        save_window(w)
    payload = {"ok": bool(data.get("ok")), "text": text, "mode": data.get("mode", ""),
               "k": len(hits), "hits": hits, "error": data.get("error", "")}
    if getattr(a, "json", False):
        print(json.dumps(payload, ensure_ascii=False))
        return 0 if payload["ok"] else 1
    if not payload["ok"]:
        print(f"✗ 全语料召回失败：{payload['error']}")
        print('  退回词法：python3 tools/zfind.py search "关键词" --family obj')
        return 1
    if payload["mode"].startswith("local"):
        mode = "本地两视图（词二元组＋单字）"
    elif payload["mode"] == "multi":
        mode = "旧三路融合"
    else:
        mode = f"降级（{payload['mode']}）"
    print(f"━━ 全语料召回（{mode}）｜{text}")
    print(f"   语料＝正式篇＋notes/＋_staging 工作稿与推导/＋归档目录；返回前 {len(hits)} 条")
    for i, h in enumerate(hits, 1):
        print(f"   {i}. [{h.get('score', 0):.4f}] {h.get('note', '?'):26s} ({h.get('tier', '?')})")
    print("   召回层只把证据送到面前；下结论仍须 read 原文，再走四族＋conclude。")
    return 0


def cmd_prior(a):
    terms = split_terms(a.query)
    expanded = expand(terms)
    out = []
    for d in docs():
        found = []
        heading = ""
        lines = d["text"].split("\n")
        for i, ln in enumerate(lines, 1):
            if ln.lstrip().startswith("#"):
                heading = ln.strip("# ").strip()
            low = ln.lower()
            if any(t.lower() in low for t in expanded) and JUDGE_RE.search(ln):
                found.append((i, heading, ln.strip()))
        if found:
            out.append((d, found))
    out.sort(key=lambda x: (TIER_WEIGHT.get(x[0]["tier"], 0), len(x[1])), reverse=True)

    items = []
    for d, found in out[:a.top]:
        for i, heading, ln in found[:3]:
            items.append({"doc": d["name"], "key": d["key"], "tier": d["tier"],
                          "heading": heading[:60], "line": i, "text": ln[:150]})
    data = {"ok": True, "terms": terms, "expanded": expanded,
            "docs_hit": len(out), "items": items}
    if getattr(a, "json", False):
        print(json.dumps(data, ensure_ascii=False))
        return 0

    print(f"━━ 既有判定｜词：{' '.join(terms)}（扩展 {len(expanded)} 词）｜命中 {len(out)} 篇")
    for d, found in out[:a.top]:
        print(f"\n   [{TIER_LABEL.get(d['tier'], d['tier'])}] {d['key']}")
        for i, heading, ln in found[:3]:
            frag = ln[:150]
            print(f"      L{i:<5d} {('§' + heading[:28] + ' ') if heading else ''}{frag}")
    if not out:
        print("   （无）—— 没有篇把该词与『定理/判定/开放/具名输入』写在同一行；这不等于库里没有，")
        print("   只说明该词的判定散落在正文里，需换同义词再查或直接读标题命中篇。")
    return 0


def cmd_read(a):
    if not a.docs:
        print("用法：zfind.py read Z117 Z120 …")
        return 2
    w = load_window() or new_window()
    added = []
    for s in a.docs:
        d = resolve_doc(s)
        if not d:
            print(f"   ✗ 找不到篇：{s}")
            continue
        if d["name"] not in w["reads"]:
            w["reads"].append(d["name"])
            added.append(d["key"])
    save_window(w)
    data = {"ok": True, "added": added, "reads": w["reads"], "count": len(w["reads"])}
    if getattr(a, "json", False):
        print(json.dumps(data, ensure_ascii=False))
        return 0
    print(f"   登记已读 {len(added)} 篇：{'、'.join(added) or '（无新增）'}；本窗口共 {len(w['reads'])} 篇")
    return 0


MUSTREAD_KEEP = 0.5    # 标题命中里，分数 >= 最高分 50% 才算"真必读"
MUSTREAD_CAP = 8       # 上限；超过说明词太宽，该换词而不是硬读
RECALL_KEEP = 0.6      # 召回里分数紧贴最高分的（>=60%）必须读：承重篇常排第 4–5


def mustread_detail(w) -> tuple[set, int, int]:
    """返回 (必读篇号集合, 截断后篇数, 标题命中总篇数)。

    规则：obj／syn 族的标题命中按分数排序，只保留 >= 最高分 50% 的，且最多 8 篇。
    理由：常用词（修正/导出）会造成几十篇标题命中，全读不现实，也掩盖真正的必读。
    """
    scored: dict[str, float] = {}
    for q in (w.get("queries") or []):
        if q.get("family") not in ("obj", "syn"):
            continue
        for h in q.get("hits", []):
            if not h.get("primary_title"):
                continue
            d = doc_by_name(h["doc"])
            if d and d["tier"] == "篇":
                scored[h["doc"]] = max(scored.get(h["doc"], 0.0), h.get("score", 0.0))
    total = len(scored)
    if not scored:
        return set(), 0, 0
    top = max(scored.values()) or 1.0
    keep = [d for d, sc in sorted(scored.items(), key=lambda kv: -kv[1])
            if sc >= MUSTREAD_KEEP * top][:MUSTREAD_CAP]
    return {d.split("_")[0] for d in keep}, len(keep), total


def mustread_of(w) -> set:
    return mustread_detail(w)[0]


def gate_check(w, claim, reads=None):
    """返回 [(ok, 说明)]。规则见 AGENTS.md §1。"""
    reads = set(w.get("reads") or []) if reads is None else set(reads)
    read_short = {short_of(r) for r in reads}
    qs = w.get("queries") or []
    fams = {q["family"] for q in qs}
    neg = bool(NEG_RE.search(claim))
    checks = []

    # 第 0 步：全语料召回（含归档）。词法门的语料只有 639 篇，决定性反证常在归档里，
    # 而题面用词又常与库内用词不同 ⟹ 只跑四族会在"查过了"的表象下漏掉承重篇。
    recalls = [q for q in qs if q.get("family") == "recall"]
    if recalls:
        need: list[str] = []
        need_short: set[str] = set()
        all_docs: set[str] = set()
        for q in recalls:
            rh: dict[str, float] = {}
            for h in q.get("hits", []):
                if h.get("doc"):
                    all_docs.add(h["doc"])
                    rh[h["doc"]] = max(rh.get(h["doc"], 0.0), h.get("score", 0.0))
            if not rh:
                continue
            # 阈值按**每次召回**各算各的：窗口里换一句问法，分数不可跨查询比
            base = 3 if neg else 1
            cap = 5 if neg else 3
            top_sc = max(rh.values())
            ranked = [d for d, _ in sorted(rh.items(), key=lambda kv: -kv[1])]
            sel = ranked[:base]
            if top_sc > 0:                  # 分数紧贴本次最高分的也得读（Z020 这类排第 4 的承重篇）
                for d in ranked[base:]:
                    if rh[d] >= RECALL_KEEP * top_sc and len(sel) < cap:
                        sel.append(d)
            for d in sel:
                if short_of(d) not in need_short:
                    need.append(d)
                    need_short.add(short_of(d))
        miss_r = [short_of(d) for d in need if short_of(d) not in read_short]
        checks.append((not miss_r,
                       f"召回必读 {len(need)} 篇（每次召回的前 {3 if neg else 1} ＋ ≥该次最高分 "
                       f"{int(RECALL_KEEP * 100)}%）：{'已读' if not miss_r else '未读 ' + '、'.join(miss_r)}"
                       f"（共召回 {len(all_docs)} 篇）"))
    else:
        checks.append((not neg, "第 0 步全语料召回：未做（先 recall 原话；否定性结论必须做）"))

    missing = {"obj", "syn"} - fams
    if neg:
        missing |= {"pos", "hist"} - fams
    ok = not missing and len(fams - {"recall"}) >= 3
    checks.append((ok, f"查询族：已查 {sorted(fams - {'recall'}) or '无'}；"
                       f"{'缺 ' + '、'.join(sorted(missing)) if missing else '齐全'}"
                       + (f"（否定性结论要 obj/syn/pos/hist 四族）" if neg else "")))

    # 只对 obj／syn 族要求「标题命中全读」——pos/hist 是找既有判定的，不强制读
    must = mustread_of(w)
    unread = sorted(m for m in must if m not in read_short)
    kept, kept_n, total_n = mustread_detail(w)
    note = "" if kept_n == total_n else f"（标题命中 {total_n} 篇，按分截到 {kept_n}）"
    checks.append((not unread, f"标题命中必读：{'全部已读' if not unread else '未读 ' + '、'.join(unread)}{note}"))

    # 全部命中里得分前 3 的篇必须读过
    allhits = {}
    for q in qs:
        if q.get("family") not in ("obj", "syn"):
            continue
        for h in q.get("hits", []):
            allhits[h["doc"]] = max(allhits.get(h["doc"], 0), h.get("score", 0))
    top3 = [k for k, _ in sorted(allhits.items(), key=lambda kv: -kv[1])[:3]]
    miss3 = [short_of(k) for k in top3 if short_of(k) not in read_short]
    checks.append((not miss3, f"最高分 3 篇：{'已读' if not miss3 else '未读 ' + '、'.join(miss3)}"))

    formal = [r for r in reads if (doc_by_name(r) or {}).get("tier") == "篇"]
    checks.append((len(formal) >= 3, f"已读正式篇：{len(formal)} 篇（要求 ≥3）"))
    return checks


def short_name(name):
    d = doc_by_name(name)
    if not d:
        return Path(str(name)).stem
    pid = note_id(d["key"])
    return pid if pid else d["key"][:24]


def render_card(w, claim):
    qs = w.get("queries") or []
    fams = {}
    for q in qs:
        fams.setdefault(q["family"], []).append(q["terms"])
    recalls = [q for q in qs if q.get("family") == "recall"]
    rec_txt = "；".join(
        f"「{q['terms'][0]}」→ " + "、".join(
            f"{short_of(h['doc'])}[{h.get('tier', '?')}]" for h in (q.get("hits") or [])[:3])
        for q in recalls) or "未做"
    lines = [
        f"## 结论卡 · {claim}",
        f"- 判定性质：{'否定性' if NEG_RE.search(claim) else '正面'}",
        "- 查询族：" + "；".join(f"{k}「{' '.join(v[0])}」" for k, v in fams.items() if k != "recall"),
        f"- 全语料召回：{rec_txt}",
        f"- 已读篇（{len(w.get('reads') or [])}）：" + "、".join(sorted(short_name(x) for x in w.get("reads") or [])),
        "- 必读标题命中：已全部读过（见 search 输出）",
        "- 正文允许写法：正面部分照写；未证的连线写「开放（背靠 Zxxx 定理 n）」，点出背靠哪条定理",
        f"- 台账编号：{w.get('id')}",
    ]
    return "\n".join(lines)


def cmd_window(a):
    """检索窗口：`window` 看状态，`window --new` 开新窗口（按问题隔离）。"""
    if getattr(a, "new", False):
        save_window(new_window())
        w = load_window()
        print(f"✓ 已开新窗口：{w['id']}（四族检索与必读从此窗口重算）")
        return 0
    w = load_window()
    if not w:
        print("窗口：无（下一次 search 会自动新建）")
        return 0
    fams = sorted({q.get("family", "?") for q in w.get("queries", [])})
    must = mustread_of(w)
    reads = {r.split("_")[0] for r in (w.get("reads") or [])}
    print(f"窗口：{w.get('id')}")
    print(f"  查询 {len(w.get('queries', []))} 次（族 {'/'.join(fams) if fams else '无'}）"
          f"；必读 {len(must)} 篇；已读 {len(reads)} 篇")
    todo = sorted(must - reads)
    if todo:
        print(f"  未读必读：{' '.join(todo[:20])}{' …' if len(todo) > 20 else ''}")
    if w.get("concluded"):
        print(f"  已出结论：{w['concluded']['claim'][:60]}")
    return 0


def cmd_conclude(a):
    w = load_window()
    if not w or not w.get("queries"):
        if getattr(a, "json", False):
            print(json.dumps({"ok": False, "claim": a.claim, "checks": [],
                              "card": "", "error": "没有检索记录；先 search 四族再 conclude"}, ensure_ascii=False))
            return 2
        print("✗ 没有检索记录。先 search（obj/syn/pos/hist 四族），再 conclude。")
        return 2
    checks = gate_check(w, a.claim)
    ok = all(c[0] for c in checks)
    card = render_card(w, a.claim) if ok else ""
    if getattr(a, "json", False):
        print(json.dumps({"ok": ok, "claim": a.claim,
                          "checks": [{"ok": c[0], "msg": c[1]} for c in checks],
                          "card": card, "error": "" if ok else "有 FAIL 项"}, ensure_ascii=False))
        if ok:
            append_jsonl("conclusions.jsonl", {"ts": time.strftime("%Y-%m-%dT%H:%M:%S"),
                                               "claim": a.claim, "reads": w.get("reads"),
                                               "families": sorted({q["family"] for q in w["queries"]})})
            w["concluded"] = {"ts": time.strftime("%Y-%m-%dT%H:%M:%S"), "claim": a.claim}
            save_window(w)
        return 0 if ok else 1

    print(f"━━ 结论门｜{a.claim}")
    for c_ok, msg in checks:
        print(f"   {'PASS' if c_ok else 'FAIL'}  {msg}")
    if not ok:
        print("\n✗ 拒绝出结论。把上面的 FAIL 逐条补上（换同义词查／读标题命中篇），再跑一次。")
        return 1
    append_jsonl("conclusions.jsonl", {"ts": time.strftime("%Y-%m-%dT%H:%M:%S"),
                                       "claim": a.claim, "reads": w.get("reads"),
                                       "families": sorted({q["family"] for q in w["queries"]})})
    w["concluded"] = {"ts": time.strftime("%Y-%m-%dT%H:%M:%S"), "claim": a.claim}
    save_window(w)
    print("\nPASS —— 结论卡（贴进工作笔记/正文依据）：\n")
    print(card)
    print("\n提醒：否定性结论还需 ≥2 个独立角度复算（代数/实跑/统计/Jacobian）。")
    return 0


def _style_check():
    """体例机检模块。先找 `tools/style_check.py`（可移植，随工具走），
    再退回 `_staging/style_check.py`（旧库位置）。两处都没有 → FileNotFoundError。"""
    for p in (ROOT / "tools" / "style_check.py", ROOT / "_staging" / "style_check.py"):
        if p.exists():
            spec = importlib.util.spec_from_file_location("style_check", p)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return mod
    raise FileNotFoundError("体例机检器缺失（tools/style_check.py 或 _staging/style_check.py）")


def cmd_lint(a):
    p = Path(a.file)
    # 相对名先按 CWD 找，找不到再按检索根找——`--vault` 切库后，
    # 从别的目录调用也能 lint 目标库里的篇（否则会误报“文件不存在”）。
    if not p.exists() and not p.is_absolute():
        cand = ROOT / a.file
        if cand.exists():
            p = cand
    if not p.exists():
        if getattr(a, "json", False):
            print(json.dumps({"ok": False, "file": a.file, "issues": [],
                              "error": "文件不存在"}, ensure_ascii=False))
        else:
            print(f"✗ 文件不存在：{p}")
        return 2
    text = p.read_text(encoding="utf-8")
    issues = []

    try:
        sc = _style_check()
        for i, w, frag in sc.scan(p):
            issues.append((i, f"写作纪律[{w}]", frag))
    except Exception as e:  # noqa: BLE001
        issues.append((0, "style_check 无法运行", str(e)))

    have = {}                        # 前缀 → 已有的号集合
    for q in ROOT.glob(NOTE_GLOB):
        pid = note_id(q.name)
        if pid:
            pre, num = note_prefix_num(pid)
            have.setdefault(pre, set()).add(num)
    archived = {}                    # 前缀 → 缺号集合
    for pre, nums in have.items():
        archived[pre] = set(range(1, max(nums) + 1)) - nums
    own = note_id(p.name)
    for m in REF_RE.finditer(text):
        pre, n = f"Z{m.group(1)}", int(m.group(2))
        # 本篇自己的篇号不算引用（前言必写）；新库首篇时库里还没有它
        if n in have.get(pre, set()) or f"Z{m.group(1)}{int(m.group(2)):03d}" == own:
            continue
        line = text.count("\n", 0, m.start()) + 1
        tag = "缺号（已归档/撤号）" if n in archived.get(pre, set()) else "不存在的篇号"
        issues.append((line, f"悬空引用 Z{pre[1:]}{n:03d}：{tag}", ""))

    lines = text.split("\n")
    # 「开放」作为判定标记才要求点背靠；「开放系统／开放体系／开放量子系统」是术语（open system），不算
    OPEN_MARK_RE = re.compile(r"开放(?!\s*(系统|体系|量子|边界|腔))")
    for i, ln in enumerate(lines):
        if OPEN_MARK_RE.search(ln) and not REF_RE.search(ln):
            win = "\n".join(lines[max(0, i - 2):i + 3])
            if not REF_RE.search(win):
                issues.append((i + 1, "「开放」未点背靠定理", ln.strip()[:110]))

    # R1 证明不许外包：「证明见某篇」「由前篇得」= 跨篇引了证明，而纪律只许引定义
    for i, ln in enumerate(lines, 1):
        if REF_RE.search(ln) and re.search(r"(证明见|见\s*Z\S*\s*的?证明|由前篇得|证明参照|证明从略)", ln):
            issues.append((i, "[R1] 证明被外包到别的篇（要求篇内自足）", ln.strip()[:110]))

    # R2 每个「定理/命题/引理」之后应有「证明」或「论证」。只看以粗体标记开头的定理句，
    # 给 1400 字窗口；摘要、表格里的提及自然落空（各处只有一句）。
    for m in re.finditer(r"\*\*(定理|命题|引理)\s*[0-9Zzb]", text):
        window = text[m.start():m.start() + 1400]
        if not re.search(r"\*(证明|论证)\*|(证明|论证)[.．：]", window):
            line = text.count("\n", 0, m.start()) + 1
            issues.append((line, f"[R2] {m.group(1)}后 1400 字内没有「证明/论证」", ""))

    issues.sort()
    data = {"ok": not issues, "file": p.name,
            "issues": [{"line": i, "tag": tag, "frag": frag} for i, tag, frag in issues]}
    if getattr(a, "json", False):
        print(json.dumps(data, ensure_ascii=False))
        return 1 if issues else 0
    print(f"━━ lint｜{p.name}｜{len(issues)} 处")
    for i, tag, frag in issues:
        print(f"   L{i:<5d} [{tag}]  {frag}")
    if not issues:
        print("   干净。")
    return 1 if issues else 0


def cmd_groups(a):
    groups = load_groups()
    print(f"同义词族 {len(groups)} 组：")
    for g in groups:
        print("   " + "、".join(g))
    if a.audit:
        dead = []
        for g in groups:
            for t in g:
                df = sum(1 for d in docs() if count(d["fname_low"] + "\n" + d["heads_low"], t) or count(d["low"], t))
                if df == 0:
                    dead.append((g[0], t))
        print(f"\n库内 0 命中的词：{len(dead)} 个")
        for head, t in dead:
            print(f"   [{head}组] {t}")
    return 0


def audit_data():
    """快照：篇数/缺号/可搜篇数/README 漂移/体例基线/检索窗口（不加载正文，~0.3s）。"""
    notes = sorted(ROOT.glob(NOTE_GLOB))
    bypre = {}
    for q in notes:
        pid = note_id(q.name)
        if not pid:
            continue
        pre, num = note_prefix_num(pid)
        bypre.setdefault(pre, []).append(num)
    prefix = max(bypre, key=lambda k: len(bypre[k])) if bypre else "Z"
    nums = sorted(bypre.get(prefix, []))
    nmax = nums[-1] if nums else 0
    have = set(nums)
    missing = [n for n in range(1, nmax + 1) if n not in have]
    # 与 docs() 同一套语料口径（剪枝＋EXCLUDE），否则状态卡显示的可搜篇数会与实际检索不一致
    searchable = len(_corpus_files())
    dirty, hits = [], 0
    legacy_dirty, legacy_hits = [], 0
    try:
        sc = _style_check()
        for q in notes:
            hh = sc.scan(q)
            if not hh:
                continue
            # Zc／Zd／Zs 是 2026-11-24 合进来的存量篇（Zenodo 已发布），
            # 体例命中只作基线记录、不追溯改写；Zb 仍要求 0 处。
            pid = note_id(q.name)
            pre = note_prefix_num(pid)[0] if pid else ""
            if pre in ("Zc", "Zd", "Zs"):
                legacy_dirty.append(q.name.split("_")[0])
                legacy_hits += len(hh)
            else:
                dirty.append(q.name.split("_")[0])
                hits += len(hh)
    except Exception:  # noqa: BLE001
        pass
    drift = []
    rd = ROOT / "README.md"
    if rd.exists():
        rt = rd.read_text(encoding="utf-8")
        m1 = re.search(r"正式稿 \*\*(\d+) 篇\*\*", rt)
        m2 = re.search(r"下一篇 (?:编号 )?`?Zb(\d{3})`?", rt)
        if m1 and int(m1.group(1)) != len(notes):
            drift.append(f"README 写 {m1.group(1)} 篇，实测 {len(notes)} 篇")
        if m2 and int(m2.group(1)) != nmax + 1:
            drift.append(f"README 下一篇写 Zb{m2.group(1)}，应为 Zb{nmax + 1:03d}")
    w = load_window()
    window = None
    if w and w.get("queries"):
        window = {"families": sorted({q["family"] for q in w["queries"]}),
                  "reads": len(w.get("reads") or []),
                  "concluded": bool(w.get("concluded"))}
    return {"ok": True, "formal": len(notes), "max": nmax, "next": nmax + 1,
            "missing": missing, "searchable": searchable,
            "drift": drift, "style": {"dirty": dirty, "hits": hits},
            "legacy_style": {"dirty": legacy_dirty, "hits": legacy_hits},
            "window": window}


def cmd_audit(a):
    data = audit_data()
    if getattr(a, "json", False):
        print(json.dumps(data, ensure_ascii=False))
        return 0
    print(f"正式 {data['formal']} 篇（主前缀 Zb001–Zb{data['max']:03d}，缺 {len(data['missing'])} 个）；可搜 {data['searchable']} 篇")
    print("README 漂移：" + ("；".join(data["drift"]) if data["drift"] else "无"))
    lg = data.get("legacy_style") or {"dirty": [], "hits": 0}
    print(f"体例机检：{len(data['style']['dirty'])} 篇 / {data['style']['hits']} 处（Zb 口径）"
          f"；存量前缀 {len(lg['dirty'])} 篇 / {lg['hits']} 处（基线，不追溯）")
    return 0


def cmd_preflight(a):
    print("═" * 72)
    print(" Zero 开工卡（每会话第一条命令；正文口径以 AGENTS.md 为准）")
    print("═" * 72)
    agents = ROOT / "AGENTS.md"
    if agents.exists():
        t = agents.read_text(encoding="utf-8")
        m = re.search(r"<!-- CARD:BEGIN -->(.*?)<!-- CARD:END -->", t, re.S)
        print((m.group(1).strip() if m else t)[:4000])
    else:
        print("⚠ 缺 AGENTS.md（开工卡不在库里）")

    print("\n" + "─" * 72)
    formal = [d for d in docs() if d["tier"] == "篇"]
    bypre = {}
    for d in formal:
        pid = note_id(d["key"])
        if pid:
            bypre.setdefault(note_prefix_num(pid)[0], []).append(note_prefix_num(pid)[1])
    prefix = max(bypre, key=lambda k: len(bypre[k])) if bypre else "Z"
    nums = sorted(bypre.get(prefix, []))
    nmax = nums[-1] if nums else 0
    missing = [n for n in range(1, nmax + 1) if n not in set(nums)]
    if nums:
        print(f"库况：正式 {len(formal)} 篇（{prefix}{nums[0]:03d}–{prefix}{nmax:03d}，缺 {len(missing)} 个）；"
              f"可检索 {len(docs())} 篇")
    else:
        print(f"库况：**空库**（尚无正式篇；下一篇应为 {prefix}001）；可检索 {len(docs())} 篇")

    readme = ROOT / "README.md"
    if readme.exists():
        rt = readme.read_text(encoding="utf-8")
        m1 = re.search(r"正式稿 \*\*(\d+) 篇\*\*（Z(\d{3})–Z(\d{3})）", rt)
        m2 = re.search(r"下一篇编号 Z(\d{3})", rt)
        drift = []
        if m1 and (int(m1.group(1)) != len(formal) or int(m1.group(3)) != nmax):
            drift.append(f"篇数/区间写 {m1.group(1)} 篇 Z{m1.group(2)}–Z{m1.group(3)}，实测 {len(formal)} 篇 Z001–Z{nmax:03d}")
        if m2 and int(m2.group(1)) != nmax + 1:
            drift.append(f"下一篇写 Z{m2.group(1)}，实测应为 Z{nmax + 1:03d}")
        print("README 漂移：" + ("；".join(drift) if drift else "无"))

    # 检索索引是否过期（只读检查；缺 zretrieval 时静默跳过）
    try:
        r = subprocess.run([sys.executable, str(ROOT / "tools" / "zretrieval.py"),
                            "--vault", str(ROOT), "status"],
                           capture_output=True, text=True, timeout=20, cwd=str(ROOT))
        line = (r.stdout or "").strip().splitlines()
        if line:
            print(line[0])
            for extra in line[1:6]:
                print(extra)
    except Exception:  # noqa: BLE001
        pass

    try:
        sc = _style_check()
        dirty, hits = [], 0
        for q in sorted(ROOT.glob("Z*.md")):
            hh = sc.scan(q)
            if hh:
                dirty.append(q.name.split("_")[0])
                hits += len(hh)
        print(f"体例机检：{len(dirty)} 篇 / {hits} 处命中（要求 0）"
              + (f"；{'、'.join(dirty[:6])}" if dirty else ""))
    except FileNotFoundError:
        # 新库尚未建 `_staging/style_check.py`：全库回归暂不可用，单篇 lint 仍可用
        print("体例机检：跳过（无 `_staging/style_check.py`；单篇仍用 `lint`）")
    except Exception as e:  # noqa: BLE001
        print(f"体例机检：无法运行（{e}）")

    w = load_window()
    print("\n" + "─" * 72)
    if w and w.get("queries"):
        fams = sorted({q["family"] for q in w["queries"]})
        print(f"当前检索窗口：{w['id']}｜族 {fams}｜已读 {len(w.get('reads') or [])} 篇"
              f"｜{'已出结论' if w.get('concluded') else '未出结论'}")
    else:
        print("当前检索窗口：无")
    concl = L() / "conclusions.jsonl"
    if concl.exists():
        n = sum(1 for _ in concl.open(encoding="utf-8"))
        print(f"累计过门结论：{n} 条（{concl}）")
    print("\n开工三步：① 本命令 ② 判定类任务先进检索门（recall 原话 → search×4 族 → conclude） ③ 落盘前 lint")
    print("═" * 72)
    return 0


# ─────────────────────────── 自检 ───────────────────────────

def cmd_selftest(a):
    fails = []

    def chk(cond, msg):
        print(f"   {'ok  ' if cond else 'FAIL'}  {msg}")
        if not cond:
            fails.append(msg)

    fs_pool = first_stage_pool()
    fs_rels = {d["rel"] for d in fs_pool}
    deriv = [d for d in docs() if d["tier"] == "暂存" and d["rel"].startswith(ACTIVE_STAGING_PREFIX)]
    other_staging = [d for d in docs() if d["tier"] == "暂存" and not d["rel"].startswith(ACTIVE_STAGING_PREFIX)]
    chk({d["rel"] for d in deriv} <= fs_rels, f"第一阶段池含 _staging/推导（{len(deriv)} 篇）")
    chk(not (fs_rels & {d["rel"] for d in other_staging}),
        f"第一阶段池不含其它暂存（{len(other_staging)} 篇留待 0 命中降级／--staging）")

    formal = [d for d in docs() if d["tier"] == "篇"]
    # 语料回归项绑定“某个具体库”的内容（哪篇该被命中）。空库／新库上它们必然失败，
    # 但失败不说明工具坏了。故：库太小或篇号不是旧库风格（裸 Z 号）则跳过这些项，
    # 只跑与语料无关的逻辑项。合并库（Zb/Zc/Zd/Zs）走“新库”分支。
    def _pref(d):
        pid = note_id(d["key"])
        return note_prefix_num(pid)[0] if pid else None
    by_prefix = {}
    for d in formal:
        by_prefix[_pref(d)] = by_prefix.get(_pref(d), 0) + 1
    old_style = by_prefix.get("Z", 0) >= 140
    has_corpus = len(formal) >= 140 and old_style
    if not has_corpus:
        print(f"1) 语料\n   跳过  旧库语料回归项（正式篇 {len(formal)}，前缀 {sorted(k for k in by_prefix if k)}；"
              f"这些断言绑定旧库 Z 号，不适用于前缀库）")
    else:
        print("1) 语料")
        chk(len(formal) >= 140, f"正式篇 {len(formal)}（≥140）")
        chk(len(docs()) >= 200, f"可检索 {len(docs())}（≥200）")

    def title_hits(q):
        terms = split_terms(q)
        rows, _, _ = rank(terms, expand(terms))
        return [r["doc"].split("_")[0] for r in rows if r["primary_title"]]

    if has_corpus:
        print("2) 已知标题命中")
        h = title_hits("双缝")
        chk("Z117" in h, f"双缝 → 标题命中含 Z117（实际 {h[:8]}）")
        h = title_hits("精细结构")
        chk("Z164" in h, f"精细结构 → 含 Z164（实际 {h[:8]}）")
        h = title_hits("Koide")
        chk("Z019" in h or "Z082" in h, f"Koide → 含 Z019/Z082（实际 {h[:8]}）")
        h = title_hits("量纲锚")
        chk("Z153" in h, f"量纲锚 → 含 Z153（实际 {h[:8]}）")

        print("3) 同义扩展")
        e = expand(["Weinberg"])
        chk("弱混合角" in e, f"Weinberg → 扩展出弱混合角（{e}）")
        rows, _, _ = rank(["Weinberg"], e)
        chk(any("Z151" in r["doc"] for r in rows[:5]), "Weinberg → 前 5 命中含 Z151")
    elif len(formal) >= 140:
        print("2) 已知标题命中（前缀库）")
        h = title_hits("双缝")
        chk("Zb027" in h, f"双缝 → 标题命中含 Zb027（实际 {h[:8]}）")
        h = title_hits("精细结构")
        chk("Zb036" in h, f"精细结构 → 含 Zb036（实际 {h[:8]}）")
        print("3) 同义扩展")
        e = expand(["Weinberg"])
        chk("弱混合角" in e, f"Weinberg → 扩展出弱混合角（{e}）")
    else:
        print("3) 同义扩展")
        e = expand(["Weinberg"])
        chk("弱混合角" in e, f"Weinberg → 扩展出弱混合角（{e}）")

    if has_corpus:
        print("4) prior 视图")
        out = []
        for d in docs():
            for i, ln in enumerate(d["text"].split("\n"), 1):
                if "禁闭" in ln and JUDGE_RE.search(ln):
                    out.append(d["key"])
                    break
        chk(len(out) >= 3, f"禁闭 的既有判定行覆盖 {len(out)} 篇（≥3）")
    else:
        print("4) prior 视图\n   跳过  语料回归项（同上）")

    print("5) 结论门逻辑")
    # 有语料时用真实篇（这样“已读正式篇≥3”也真被验到）；空库用合成 doc 对象占位
    if has_corpus:
        d117 = resolve_doc("Z117")
        d120 = resolve_doc("Z120")
        d014 = resolve_doc("Z014")
        chk(all([d117, d120, d014]), "测试篇存在")
    elif len(formal) >= 3:
        d117, d120, d014 = formal[:3]
        chk(True, f"测试篇（真实前缀篇 {[d['name'][:8] for d in formal[:3]]}）")
    else:
        _F = [{"name": f"Z{n:03d}_测试.md"} for n in (1, 2, 3)]
        d117, d120, d014 = _F
        chk(True, "测试篇（合成，空库无真实篇）")

    def gate_all(c):
        """空库：跳过“已读正式篇≥3”（该条需真实正式篇），其余各项仍须全 ok。"""
        if has_corpus:
            return all(ok for ok, _ in c)
        return all(ok for ok, msg in c if not msg.startswith("已读正式篇"))

    def mk(fams, reads, docs, recall=None):
        qs = [{"family": f, "terms": ["双缝"], "expanded": ["双缝"],
               "hits": [{"doc": d["name"], "score": 10.0, "primary_title": True} for d in docs]}
              for f in fams]
        if recall:
            qs.append({"family": "recall", "terms": ["双缝条纹能不能在 L2 上产生"],
                       "expanded": [], "mode": "multi", "hits": [
                           {"doc": d["name"], "score": 10.0 - 2 * i, "tier": "篇",
                            "primary_title": False} for i, d in enumerate(recall)]})
        return {"id": "test", "queries": qs, "reads": [d["name"] for d in reads]}

    claim = "双缝条纹无法在 L2 上产生"
    w1 = mk(["obj"], [d117], [d117, d120, d014])
    c1 = gate_check(w1, claim)
    chk(not all(ok for ok, _ in c1), "只查 1 族 ⟹ 拒绝")
    w2 = mk(["obj", "syn", "pos", "hist"], [d117, d120, d014], [d117, d120, d014],
            recall=[d117, d120, d014])
    c2 = gate_check(w2, claim)
    chk(gate_all(c2), "四族全 ＋ 召回前 3 篇读 ＋ 必读全读 ⟹ 放行")
    w3 = mk(["obj", "syn", "pos", "hist"], [d117], [d117, d120, d014], recall=[d117, d120, d014])
    c3 = gate_check(w3, claim)
    chk(not all(ok for ok, _ in c3), "必读未读 ⟹ 拒绝")
    w4 = mk(["obj", "syn", "pos", "hist"], [d117, d120, d014], [d117, d120, d014])
    c4 = gate_check(w4, claim)
    chk(not all(ok for ok, _ in c4), "四族全但没做第 0 步召回 ⟹ 拒绝")
    w5 = mk(["obj", "syn", "pos", "hist"], [d117, d120], [d117, d120, d014],
            recall=[d014, d120, d117])
    c5 = gate_check(w5, claim)
    chk(not all(ok for ok, _ in c5), "召回第 1 名未读 ⟹ 拒绝")
    d039 = resolve_doc("Z039") if has_corpus else {"name": "Z039_测试.md"}
    w6 = mk(["obj", "syn", "pos", "hist"], [d117, d120, d014], [d117, d120, d014],
            recall=[d117, d120, d014, d039])
    c6 = gate_check(w6, claim)
    chk(gate_all(c6), "召回第 4 名分数 <最高分 60% ⟹ 不必读")
    card = render_card(w2, claim)
    chk("结论卡" in card and "开放" in card and "全语料召回" in card, "结论卡含标题、召回与写法提醒")

    print("6) lint")
    with tempfile.TemporaryDirectory() as td:
        clean = Path(td) / "Z999_干净.md"
        # 引自己的篇号（不引其它真实篇）：干净稿的判据与库内容无关，空库／满库都成立
        clean.write_text("# 标题\n\n已证：$a=b$（定理 1）。开放（背靠 Z999 定理 22）。\n", encoding="utf-8")
        dirty = Path(td) / "Z998_脏.md"
        dirty.write_text("# 标题\n\n本轮把结论收窄了。这不可能导出。开放。\n", encoding="utf-8")

        def run_lint(p):
            r = subprocess.run([sys.executable, str(Path(__file__).resolve()),
                                "--vault", str(ROOT), "lint", str(p)],
                               capture_output=True, text=True, cwd=str(ROOT))
            return r.returncode

        chk(run_lint(clean) == 0, "干净稿 → 0 命中")
        chk(run_lint(dirty) == 1, "脏稿 → 有命中")

    print("7) 死词审计")
    if not has_corpus:
        # 空库：词表里每个词都"0 命中"，审计无意义（会报 157 个假死词）
        print("   跳过  死词审计（空库无正文；词表随正文增长后再跑 groups --audit）")
    else:
        groups = load_groups()
        dead = []
        for g in groups:
            for t in g:
                df = sum(1 for d in docs() if count(d["low"], t))
                if df == 0:
                    dead.append(t)
        chk(not dead, f"同义词族无死词（{len(dead)}）" + (f"：{dead}" if dead else ""))

    print(f"\n{'全部通过' if not fails else '失败 %d 项' % len(fails)}")
    return 0 if not fails else 1


# ─────────────────────────── 入口 ───────────────────────────

def main():
    ap = argparse.ArgumentParser(description="Zero 库检索/结论门/写作机检")
    ap.add_argument("--vault", default=os.environ.get("ZERO_VAULT"),
                    help="检索根（默认=本脚本上两级；也可用环境变量 ZERO_VAULT）")
    sub = ap.add_subparsers(dest="cmd")

    s = sub.add_parser("search")
    s.add_argument("query")
    s.add_argument("--family", default="obj", choices=["obj", "syn", "pos", "hist"])
    s.add_argument("--top", type=int, default=10)
    s.add_argument("--prefix", default="",
                   help="只保留这些编号族，如 Zb,Zd（合并库后防跨主题挤占必读）")
    s.add_argument("--staging", action="store_true",
                   help="强制扫全库（含暂存）；默认先扫正式篇＋文档＋_staging/推导，0 命中才降级")
    s.add_argument("--json", action="store_true")
    s.set_defaults(fn=cmd_search)

    s = sub.add_parser("recall")
    s.add_argument("text")
    s.add_argument("--k", type=int, default=8)
    s.add_argument("--json", action="store_true")
    s.set_defaults(fn=cmd_recall)

    s = sub.add_parser("prior")
    s.add_argument("query")
    s.add_argument("--top", type=int, default=10)
    s.add_argument("--json", action="store_true")
    s.set_defaults(fn=cmd_prior)

    s = sub.add_parser("read")
    s.add_argument("docs", nargs="*")
    s.add_argument("--json", action="store_true")
    s.set_defaults(fn=cmd_read)

    s = sub.add_parser("window")
    s.add_argument("--new", action="store_true", help="开新窗口（按问题隔离）")
    s.set_defaults(fn=cmd_window)

    s = sub.add_parser("conclude")
    s.add_argument("--claim", required=True)
    s.add_argument("--json", action="store_true")
    s.set_defaults(fn=cmd_conclude)

    s = sub.add_parser("lint")
    s.add_argument("file")
    s.add_argument("--json", action="store_true")
    s.set_defaults(fn=cmd_lint)

    s = sub.add_parser("audit")
    s.add_argument("--json", action="store_true")
    s.set_defaults(fn=cmd_audit)

    s = sub.add_parser("groups")
    s.add_argument("--audit", action="store_true")
    s.set_defaults(fn=cmd_groups)

    s = sub.add_parser("preflight")
    s.set_defaults(fn=cmd_preflight)

    s = sub.add_parser("selftest")
    s.set_defaults(fn=cmd_selftest)

    a = ap.parse_args()
    apply_vault(a.vault)
    if not getattr(a, "fn", None):
        ap.print_help()
        return 2
    return a.fn(a)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:  # noqa: BLE001
        traceback.print_exc()
        sys.exit(2)
