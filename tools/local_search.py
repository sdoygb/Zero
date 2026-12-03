#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""local_search.py —— 纯本地检索器（无网络、无嵌入模型）。

背景：全语料召回原先靠 SiliconFlow 的 bge-m3／Qwen3-Embedding 接口，接口报 402 后
降级成单路 BM25——而那条 BM25 在问句上会被 `一`、`不`、`和` 这类跨词碎片刷分，
召回前几名与问题无关（"为什么格点上的点不能和层一一对应" 召回《黄道面与CMB》）。
本模块是它的替代：两视图（词二元组／单字）各自 BM25 排序，再按 RRF 融合。

四个为了中文问句而做的决定
--------------------------
1. **问句骨架先删**（Q_PHRASE）：`为什么／能不能／在哪一层…` 整段去掉再切词，
   否则词边界上会切出 `为什／么说／底做` 这种库内极稀见（idf 高）的碎片。
2. **成词度加权**（PMI）：二元组的「成词度」= 它在库内的点互信息。真词（因果／闭合／
   穴位）PMI 高，跨词碎片（水在／开时／位为）PMI 低 → 查询权重按 0.15–1.0 打折。
   稀见 ≠ 相关，这一步专治「idf 高就把垃圾碎片顶上去」。
3. **命中覆盖因子** cov^alpha：分数乘以命中词占查询 idf 质量的幂，长节里凑巧命中
   几个常见词不再能赢过真正覆盖问题的篇。
4. **两个视图**：词二元组视图管精确术语，单字视图管形态变体（针扎→针刺／针灸）。
   两路 RRF 融合比任一路单独用显著更稳（评测见 tools/eval_local.py）。

对外接口
--------
    searcher, mode = load_or_build(root)     # 有落盘缓存则秒开，否则建一次（≈25s）
    searcher.search("原话问题", k=8) -> [(note, score), …]

缓存住在 `<root>/ZeroReal/results/local_search/<sig>.pkl`；语料或参数一变就换签名。
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import pickle
import re
import sys
import time
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
GROUPS_PATH = ROOT / "tools" / "zfind_groups.json"
CACHE_SUBDIR = Path("ZeroReal") / "results" / "local_search"
ENGINE_VERSION = "v1-2view"

CJK_RE = re.compile(r"[\u4e00-\u9fff]+")
ASCII_RE = re.compile(r"[a-z][a-z0-9_.+\-^]*")
NUM_RE = re.compile(r"\d+(?:\.\d+)?")

# 问句骨架：整段删掉再切词（顺序从长到短）。
Q_PHRASE = re.compile(
    r"(为什么|为何|何以|是什么|什么样|做什么|干什么|有什么用|有何用|怎么回事|"
    r"怎么样|怎么(?:办|算|做|会|能|来)?|怎样|如何|究竟|到底|"
    r"是不是|能不能|可不可以|会不会|有没有|行不行|对不对|要不要|需不需要|该不该|能否|可否|是否|有无|"
    r"从哪(?:里|儿)?|在哪(?:里|儿|一)?|哪一(?:层|个|种|支|条|代|篇|步|句)?|哪些|哪个|哪里|哪儿|"
    r"多少|几个|几种|时候|的话|起来|出来|下来|一下|一样|等等|之类|"
    r"我们|你们|他们|这个|那个|这些|那些|那么|这样|那样|一个|一种|"
    r"说它|请问|问题)")

# 查询侧仍要丢的二元组（问句骨架删完后的残留）
Q_STOP = {"为什", "什么", "怎么", "怎样", "如何", "是不", "不是", "能不", "不能",
          "有没", "哪些", "哪个", "哪里", "多少", "是否", "可以", "需要",
          "应该", "这个", "那个", "我们", "他们", "你们", "以及", "还是", "或者"}

TIER_W = {"正式": 1.4, "文档": 1.0, "暂存": 0.8, "旧稿": 0.6}
DEFAULT_PARAMS = dict(k1=1.0, b=0.8, alpha=0.4, syn_w=0.6, head_w=2.0, title_w=3.0)
CHAR_PARAMS = dict(k1=1.0, b=0.8, alpha=0.4, syn_w=0.0, head_w=2.0, title_w=3.0)
RRF_K = 60


def is_cjk(ch: str) -> bool:
    return "\u4e00" <= ch <= "\u9fff"


def norm(s: str) -> str:
    s = unicodedata.normalize("NFKC", s).lower()
    return s.replace("$", " ").replace("\\", " ")


def analyze(text: str, char_only: bool = False) -> list[tuple[str, float]]:
    """文本 → [(term, weight)]。词视图：二元组为主、三元组提精度；字视图：逐字。"""
    s = norm(text)
    toks: list[tuple[str, float]] = []
    for m in ASCII_RE.finditer(s):
        toks.append((m.group(), 1.3))
    for m in NUM_RE.finditer(s):
        toks.append((m.group(), 0.9))
    for m in CJK_RE.finditer(s):
        run = m.group()
        n = len(run)
        if char_only:
            for ch in run:
                toks.append((ch, 1.0))
            continue
        for i in range(n - 1):
            toks.append((run[i:i + 2], 1.0))
        for i in range(n - 2):
            toks.append((run[i:i + 3], 0.45))
        if n == 1:
            toks.append((run, 0.6))     # 孤立单字（"熵，"）
    return toks


def load_groups() -> dict[str, set[str]]:
    try:
        d = json.loads(GROUPS_PATH.read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001
        return {}
    out: dict[str, set[str]] = {}
    for g in d.get("groups", []):
        g = [x.strip().lower() for x in g if x.strip()]
        for w in g:
            out.setdefault(w, set()).update(x for x in g if x != w)
    return out


def title_of(note: str, path: str) -> str:
    """篇名去掉编号：Zb039_质量的来源：… → 质量的来源：…。"""
    stem = Path(path).stem if path else note
    m = re.match(r"^[A-Za-z]{1,3}\d{3}_(.+)$", stem)
    return m.group(1) if m else stem


class LexIndex:
    """单视图倒排索引：BM25 × 覆盖因子，+ 同义扩展、标题字段、档位权重。"""

    def __init__(self, chunks, *, k1=1.0, b=0.8, alpha=0.4, syn_w=0.6,
                 head_w=2.0, title_w=3.0, char_only=False, verbose=False,
                 build_time=True):
        self.k1, self.b, self.alpha, self.syn_w = k1, b, alpha, syn_w
        self.head_w, self.title_w = head_w, title_w
        self.char_only = char_only
        self.n = len(chunks)
        self.tier = [c.tier for c in chunks]
        self.note = [c.note for c in chunks]
        self.post: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        self.dl = np.zeros(self.n, dtype=np.float32)
        self.df: Counter = Counter()
        t0 = time.time()
        acc: dict[str, list] = defaultdict(list)
        note_title: dict[str, list[str]] = {}
        for c in chunks:
            if c.note not in note_title:
                note_title[c.note] = [t for t, w in analyze(title_of(c.note, c.path),
                                                            char_only=char_only) if w >= 0.9]
        for i, c in enumerate(chunks):
            tf: Counter = Counter()
            for term, w in analyze(c.text, char_only=char_only):
                if w >= 0.9:
                    tf[term] += 1.0
                elif w >= 0.4:
                    tf[term] += w
            for term, w in analyze(c.heading, char_only=char_only):   # 节标题
                if w >= 0.9:
                    tf[term] += self.head_w
            for term in note_title.get(c.note, ()):                   # 篇标题字段
                tf[term] += self.title_w
            for term, cnt in tf.items():
                acc[term].append((i, cnt))
            self.dl[i] = sum(tf.values()) or 1.0
            self.df.update(tf.keys())
        for term, lst in acc.items():
            if len(lst) < 2:        # 只出现一次的词：查询命中率极低，留着只涨体积
                continue
            ids = np.fromiter((x[0] for x in lst), dtype=np.int32, count=len(lst))
            tfs = np.fromiter((x[1] for x in lst), dtype=np.float32, count=len(lst))
            self.post[term] = (ids, tfs)
        self.avgdl = float(self.dl.mean()) if self.n else 1.0
        self.N = self.n
        # 成词度：字符/二元组频次 → PMI
        cc: Counter = Counter()
        bc: Counter = Counter()
        for c in chunks:
            for m in CJK_RE.finditer(c.text + "\n" + c.heading):
                run = m.group()
                cc.update(run)
                for i in range(len(run) - 1):
                    bc[run[i:i + 2]] += 1
        tot_c = sum(cc.values()) or 1
        tot_b = sum(bc.values()) or 1
        self.pmi: dict[str, float] = {}
        for t, f in bc.items():
            if f >= 2:
                self.pmi[t] = math.log((f / tot_b) /
                                       ((cc[t[0]] / tot_c) * (cc[t[1]] / tot_c)))
        self.tiermap: dict[str, str] = {}
        self.notepath: dict[str, str] = {}
        for i, c in enumerate(chunks):
            self.tiermap.setdefault(c.note, c.tier)
            self.notepath.setdefault(c.note, c.path)
        tmap: dict[str, set[str]] = {}
        for c in chunks:
            if c.note not in tmap:
                tmap[c.note] = {t for t, _ in analyze(title_of(c.note, c.path),
                                                      char_only=char_only) if len(t) > 1}
        self.titletoks = tmap
        self.syn = load_groups() if syn_w > 0 else {}
        self.build_s = time.time() - t0
        if verbose:
            print(f"LexIndex(char={char_only}): {self.n} 块 / {len(self.post)} 词，"
                  f"{self.build_s:.1f}s", file=sys.stderr)

    # ---------- 打分 ----------
    def wordness(self, t: str) -> float:
        if len(t) != 2 or not is_cjk(t[0]):
            return 1.0
        p = self.pmi.get(t)
        if p is None:
            return 0.25
        if p >= 2.5:
            return 1.0
        if p >= 1.5:
            return 0.7
        if p >= 0.5:
            return 0.35
        return 0.15

    def _idf(self, term: str) -> float:
        df = self.df.get(term, 0)
        if df == 0:
            return 0.0
        return math.log(1.0 + (self.N - df + 0.5) / (df + 0.5))

    def _query_terms(self, q: str) -> dict[str, float]:
        base: dict[str, float] = {}
        for term, w in analyze(Q_PHRASE.sub(" ", q), char_only=self.char_only):
            if term in Q_STOP or term not in self.post:
                continue
            base[term] = max(base.get(term, 0.0), w * self.wordness(term))
        terms = dict(base)
        for term in list(base):
            for sib in self.syn.get(term, ()):
                for t, w in analyze(sib, char_only=self.char_only):
                    if t in Q_STOP or t not in self.post:
                        continue
                    terms[t] = max(terms.get(t, 0.0), w * self.syn_w)
        return terms

    def search(self, q: str, k: int = 10, pool: int = 300) -> list[tuple[str, float]]:
        terms = self._query_terms(q)
        if not terms:
            return []
        idf = {t: self._idf(t) for t in terms}
        total_need = sum(idf[t] * w for t, w in terms.items()) or 1.0
        score = np.zeros(self.n, dtype=np.float32)
        cov = np.zeros(self.n, dtype=np.float32)
        for t, w in terms.items():
            ids, tfs = self.post[t]
            idf_t = idf[t]
            if idf_t <= 0:
                continue
            dl = self.dl[ids]
            val = (idf_t * w) * tfs * (self.k1 + 1.0) / (
                tfs + self.k1 * (1.0 - self.b + self.b * dl / self.avgdl))
            score += np.bincount(ids, weights=val, minlength=self.n)[:self.n]
            cov += np.bincount(ids, weights=np.full(len(ids), idf_t * w, dtype=np.float32),
                               minlength=self.n)[:self.n]
        score *= np.power(np.clip(cov / total_need, 1e-6, 1.0), self.alpha)

        order = np.argsort(-score)[:max(pool, 50)]
        qterms = set(terms)
        best: dict[str, list[float]] = {}
        for i in order:
            s = float(score[i])
            if s <= 0:
                break
            best.setdefault(self.note[i], []).append(s)
        agg: dict[str, float] = {}
        for note, ss in best.items():
            v = ss[0] + (0.2 * ss[1] if len(ss) > 1 else 0.0)
            v *= TIER_W.get(self.tiermap.get(note, "正式"), 1.0)
            tl = self.titletoks.get(note, set())
            if tl & qterms:
                v *= 1.0 + 0.35 * len(tl & qterms) / max(len(tl), 1)
            agg[note] = v
        return sorted(agg.items(), key=lambda x: -x[1])[:k]

    # ---------- 落盘 ----------
    def state(self) -> dict:
        return {"post": self.post, "df": dict(self.df), "dl": self.dl, "avgdl": self.avgdl,
                "note": self.note, "tier": self.tier, "tiermap": self.tiermap,
                "notepath": self.notepath,
                "titletoks": self.titletoks, "pmi": self.pmi, "N": self.N,
                "char_only": self.char_only,
                "params": dict(k1=self.k1, b=self.b, alpha=self.alpha, syn_w=self.syn_w,
                               head_w=self.head_w, title_w=self.title_w)}

    @classmethod
    def from_state(cls, st: dict) -> "LexIndex":
        obj = cls.__new__(cls)
        obj.post, obj.df, obj.dl = st["post"], Counter(st["df"]), st["dl"]
        obj.avgdl, obj.note, obj.tier = st["avgdl"], st["note"], st["tier"]
        obj.tiermap, obj.titletoks, obj.pmi, obj.N = (st["tiermap"], st["titletoks"],
                                                      st["pmi"], st["N"])
        obj.notepath = st.get("notepath", {})
        p = st["params"]
        obj.k1, obj.b, obj.alpha, obj.syn_w = p["k1"], p["b"], p["alpha"], p["syn_w"]
        obj.head_w, obj.title_w = p["head_w"], p["title_w"]
        obj.char_only = st["char_only"]
        obj.n = st["N"]
        obj.syn = load_groups() if obj.syn_w > 0 else {}
        obj.build_s = 0.0
        return obj


class LocalSearch:
    """两视图（词二元组 + 单字）RRF 融合。"""

    def __init__(self, word: LexIndex, char: LexIndex):
        self.word, self.char = word, char

    def search(self, q: str, k: int = 8, pool: int = 40) -> list[tuple[str, float]]:
        lists = [self.word.search(q, pool), self.char.search(q, pool)]
        score: dict[str, float] = {}
        for lst in lists:
            for i, (n, _) in enumerate(lst, 1):
                if n.upper().startswith("README"):
                    continue
                score[n] = score.get(n, 0.0) + 1.0 / (RRF_K + i)
        return [(n, score[n]) for n in sorted(score, key=lambda x: -score[x])][:k]

    def save(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_bytes(pickle.dumps({"word": self.word.state(), "char": self.char.state(),
                                      "version": ENGINE_VERSION}, protocol=4))
        tmp.replace(path)

    @classmethod
    def load(cls, path: Path) -> "LocalSearch":
        blob = pickle.loads(path.read_bytes())
        return cls(LexIndex.from_state(blob["word"]), LexIndex.from_state(blob["char"]))

    @classmethod
    def build(cls, chunks, verbose=False) -> "LocalSearch":
        return cls(LexIndex(chunks, verbose=verbose, **DEFAULT_PARAMS),
                   LexIndex(chunks, char_only=True, syn_w=0.0, verbose=verbose,
                            **{k: v for k, v in CHAR_PARAMS.items() if k != "syn_w"}))


# ── 语料（zfind 覆盖面 ＋ 归档目录）──────────────────────────────
ARCHIVE_PARTS = ("归档_", "移出_")


def archived_files(root: Path) -> list[Path]:
    """zfind 明确排除、但召回层要收的历史目录（`归档_*`／`移出_*`）。

    检索门第 0 步存在的理由就是"决定性反证常在归档里"（D50/D51），
    所以这里不跟随 zfind 的排除口径。
    """
    out = []
    staging = Path(root) / "_staging"
    if not staging.is_dir():
        return out
    for d in sorted(staging.iterdir()):
        if not d.is_dir() or not d.name.startswith(ARCHIVE_PARTS):
            continue
        out.extend(sorted(d.rglob("*.md")))
    return out


STAGING_KEEP_SUB = ("推导",)   # `_staging/` 下只收这两类：根下工作稿 与 `推导/`


def corpus_files(root: Path | None = None):
    """召回语料的文件清单（zfind 覆盖面收窄 ＋ 归档目录）。

    `_staging/` 是工作区，里面住着第三方项目的大目录（qldpc-challenge 3000+ 篇、
    ECDSAAdd、pdf_batch…）。它们不是推导证据，收进来会占掉索引体积与建库时间
    （实测占 64% 的块），所以暂存层只收 `_staging/*.md` 与 `_staging/推导/**`。
    """
    root = Path(root or ROOT)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import zfind as zf
    if Path(zf.ROOT) != root:
        zf.apply_vault(str(root))
    out = []
    for p, rel, tier in zf._corpus_files():
        parts = rel.parts
        if parts and parts[0] == "_staging":
            if not (len(parts) == 2 or (len(parts) > 2 and parts[1] in STAGING_KEEP_SUB)):
                continue
        out.append((p, rel, tier))
    out += [(p, p.relative_to(root), "暂存") for p in archived_files(root)]
    return out


def load_all_chunks(root: Path | None = None, max_len: int = 1600, overlap: int = 160):
    """按 zfind 的语料口径切块（正式篇 + notes/ + _staging + 文档），并补上归档目录。"""
    root = Path(root or ROOT)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import zfind as zf
    import zretrieval as zr
    if Path(zf.ROOT) != root:
        zf.apply_vault(str(root))
    if Path(zr.ROOT) != root:
        zr.apply_vault(str(root))
    tier_map = {"篇": "正式", "文档": "文档", "暂存": "暂存", "旧稿": "旧稿"}
    items = corpus_files(root)
    out = []
    for p, rel, tier in items:
        try:
            text = p.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        m = zr.NOTE_RE.match(p.name)
        note = m.group(1) if m else p.stem
        for head, start, body in zr.split_sections(text):
            i = 0
            while i < len(body):
                piece = body[i:i + max_len]
                out.append(zr.Chunk(str(rel), note, head, start + body[:i].count("\n"),
                                    piece, tier_map.get(tier, "文档")))
                if i + max_len >= len(body):
                    break
                i += max_len - overlap
    return out


def corpus_signature(root: Path | None = None) -> tuple[str, int]:
    """语料指纹（rel+mtime+size）+ 文件数。只 stat，不读正文。"""
    root = Path(root or ROOT)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import zfind as zf
    if Path(zf.ROOT) != root:
        zf.apply_vault(str(root))
    h = hashlib.sha1(ENGINE_VERSION.encode())
    h.update(json.dumps({"word": DEFAULT_PARAMS, "char": CHAR_PARAMS,
                         "tier": TIER_W, "chunk": [1600, 160]}, sort_keys=True).encode())
    st = Path(__file__).stat()      # 引擎代码一改就换签名，避免旧索引悄悄生效
    h.update(f"|engine:{st.st_mtime_ns}:{st.st_size}".encode())
    files = corpus_files(root)
    for p, rel, _tier in files:
        try:
            st = p.stat()
        except OSError:
            continue
        h.update(f"{rel}|{st.st_mtime_ns}|{st.st_size}\n".encode())
    return h.hexdigest()[:16], len(files)


def cache_path(sig: str, root: Path | None = None) -> Path:
    return Path(root or ROOT) / CACHE_SUBDIR / f"{sig}.pkl"


def load_or_build(root: Path | None = None, *, rebuild: bool = False,
                  verbose: bool = True) -> tuple[LocalSearch, str]:
    """返回 (searcher, mode)。mode ∈ {"local-cache", "local-built"}。"""
    root = Path(root or ROOT)
    sig, nfiles = corpus_signature(root)
    path = cache_path(sig, root)
    if path.exists() and not rebuild:
        t = time.time()
        searcher = LocalSearch.load(path)
        if verbose:
            print(f"本地索引：{path.name}（{nfiles} 篇，载入 {time.time() - t:.1f}s）",
                  file=sys.stderr)
        return searcher, "local-cache"
    t = time.time()
    chunks = load_all_chunks(root)
    if verbose:
        print(f"本地索引：建库（{nfiles} 篇 / {len(chunks)} 块，约半分钟）…", file=sys.stderr)
    searcher = LocalSearch.build(chunks, verbose=verbose)
    searcher.save(path)
    # 旧缓存只留最近三份
    try:
        olds = sorted(path.parent.glob("*.pkl"), key=lambda p: p.stat().st_mtime)
        for p in olds[:-3]:
            p.unlink()
    except OSError:
        pass
    if verbose:
        print(f"本地索引：建好并落盘（{time.time() - t:.0f}s）", file=sys.stderr)
    return searcher, "local-built"


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    rebuild = "--rebuild" in sys.argv
    searcher, mode = load_or_build(rebuild=rebuild)
    q = " ".join(args) or "为什么格点上的点不能和层一一对应"
    print(f"[{mode}] {q}")
    for n, s in searcher.search(q, 8):
        print(f"  {s:.4f}  {n}")
