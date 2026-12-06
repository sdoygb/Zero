#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""build_site.py —— 把零库的 293 篇 markdown 建成静态站（GitHub Pages 用）

产物（默认写到 docs/）：
  docs/index.html            首页（分组目录 + 搜索）
  docs/<Zb072>/index.html    每篇一个稳定 URL
  docs/search.json           前端搜索用的轻量索引
  docs/sitemap.xml
  docs/llms.txt
  docs/.nojekyll

要点：
  · 命题/定理/引理/推论/定义/测量/判据 自动加锚点（#prop-11-5 / #thm-3-2 …）
  · 公式保留为 TeX，由 KaTeX 在前端渲染（\( \) 与 \[ \]）
  · 前言块（篇号/状态/前置/脚本/数据/登记日期）解析成元数据表，不进正文
  · 每页末尾给一个 @misc 引用块

用法：
  python3 tools/build_site.py --limit 20      # 只建 20 篇（验证用）
  python3 tools/build_site.py                 # 全量
  python3 tools/build_site.py --out /tmp/site # 换输出目录
"""
from __future__ import annotations

import argparse
import html
import json
import os
import re
import subprocess
import sys
from datetime import date

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PREFIXES = ("Zb", "Zc", "Zd", "Zs")
KIND = {
    "命题": "prop", "定理": "thm", "引理": "lem", "推论": "cor",
    "定义": "def", "测量": "meas", "判据": "crit", "命题组": "props",
}
SITE_URL = "https://sdoygb.github.io/Zero"
AUTHOR = "Ouyang, Guobin"

CSS = """
:root{--fg:#1a1a1a;--muted:#666;--line:#e3e3e3;--accent:#0b5cad;--bg:#fff}
*{box-sizing:border-box}
body{margin:0;font:16px/1.75 -apple-system,"PingFang SC","Noto Sans CJK SC",sans-serif;color:var(--fg);background:var(--bg)}
header.site{border-bottom:1px solid var(--line);padding:14px 20px;display:flex;gap:18px;align-items:baseline;flex-wrap:wrap}
header.site a{color:var(--fg);text-decoration:none;font-weight:600}
header.site nav a{font-weight:400;color:var(--muted);margin-right:14px}
main{max-width:820px;margin:0 auto;padding:28px 20px 80px}
h1{font-size:1.6em;line-height:1.35;margin:.2em 0 .5em}
h2{font-size:1.25em;margin-top:2em;border-bottom:1px solid var(--line);padding-bottom:.2em}
h3{font-size:1.08em;margin-top:1.6em}
blockquote{margin:1em 0;padding:.2em 1em;border-left:3px solid var(--line);color:#222;background:#fafafa}
blockquote p{margin:.45em 0}
code{background:#f4f4f4;padding:.1em .3em;border-radius:3px;font-size:.92em}
pre{background:#f7f7f7;padding:12px;overflow-x:auto;border-radius:4px}
pre code{background:none;padding:0}
table{border-collapse:collapse;margin:1em 0;font-size:.94em;display:block;overflow-x:auto}
th,td{border:1px solid var(--line);padding:.35em .6em;text-align:left}
th{background:#fafafa}
a{color:var(--accent)}
.meta{font-size:.88em;color:var(--muted);margin:.4em 0 1.4em}
.meta table{font-size:1em;margin:.4em 0}
.meta th{width:5.5em;white-space:nowrap}
.cite{background:#fafafa;border:1px solid var(--line);border-radius:6px;padding:12px 14px;margin:2.4em 0 0}
.cite pre{margin:.4em 0 0;background:none;padding:0;white-space:pre-wrap}
.nav{display:flex;justify-content:space-between;margin-top:2em;font-size:.9em;color:var(--muted)}
.list h3{margin:1.6em 0 .4em;font-size:1em;color:var(--muted);font-weight:600;letter-spacing:.04em}
ul.docs{list-style:none;padding:0;margin:0}
ul.docs li{padding:.35em 0;border-bottom:1px solid #f2f2f2;display:flex;gap:.6em;align-items:baseline}
ul.docs .id{font-variant-numeric:tabular-nums;color:var(--muted);font-size:.9em;min-width:4.6em}
ul.docs .st{font-size:.78em;color:#888;margin-left:auto;white-space:nowrap}
#q{width:100%;padding:10px 12px;font-size:1em;border:1px solid var(--line);border-radius:6px;margin:1em 0}
#hits{padding-left:0;list-style:none}
#hits li{padding:.3em 0}
.hero{color:var(--muted)}
"""

TEMPLATE = """<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title}</title>
<meta name="description" content="{desc}">
<link rel="stylesheet" href="{root}katex/katex.min.css">
<link rel="stylesheet" href="{root}style.css">
<script defer src="{root}katex/katex.min.js"></script>
<script defer src="{root}katex/auto-render.min.js"></script>
</head>
<body>
<header class="site"><a href="{root}index.html">Zero</a>
<nav><a href="{root}method/index.html">方法</a><a href="{root}index.html#Zb">Zb 理论</a><a href="{root}index.html#Zc">Zc 分子</a><a href="{root}index.html#Zd">Zd 超导</a><a href="{root}index.html#Zs">Zs 社会</a><a href="https://github.com/sdoygb/Zero">GitHub</a></nav></header>
<main>{body}</main>
<script>
document.addEventListener("DOMContentLoaded",function(){{
  if(window.renderMathInElement)renderMathInElement(document.body,{{delimiters:[
    {{left:"\\\\[",right:"\\\\]",display:true}},{{left:"\\\\(",right:"\\\\)",display:false}}],
    throwOnError:false}});
}});
</script>
</body></html>"""

INDEX_SCRIPT = """
<script>
let IDX=null;
async function load(){ IDX = await (await fetch('search.json')).json(); }
function run(){
  const q=document.getElementById('q').value.trim().toLowerCase();
  const ul=document.getElementById('hits'); ul.innerHTML='';
  if(!q||!IDX) return;
  const hits=IDX.map(d=>{
      const t=d.t.toLowerCase(), s=d.s.toLowerCase();
      let sc=0; if(t.includes(q))sc+=10; if(s.includes(q))sc+=1;
      return {d,sc};
  }).filter(x=>x.sc>0).sort((a,b)=>b.sc-a.sc).slice(0,40);
  for(const {d} of hits){
    const li=document.createElement('li');
    li.innerHTML='<a href="'+d.u+'">'+d.id+' · '+d.t+'</a>';
    ul.appendChild(li);
  }
  if(!hits.length) ul.innerHTML='<li>没有命中。</li>';
}
document.addEventListener('DOMContentLoaded',()=>{load();document.getElementById('q').addEventListener('input',run);});
</script>"""

ANCHOR_RE = re.compile(
    r"<p><strong>(命题|定理|引理|推论|定义|测量|判据)\s*([0-9]+(?:\.[0-9]+)*)([′']?)"
)


def slugify_num(num: str, prime: str) -> str:
    return num.replace(".", "-") + ("p" if prime else "")


def add_anchors(body: str) -> str:
    def repl(m: re.Match) -> str:
        kind, num, prime = m.group(1), m.group(2), m.group(3)
        return f'<p id="{KIND[kind]}-{slugify_num(num, prime)}"><strong>{kind} {num}{prime}'

    return ANCHOR_RE.sub(repl, body)


def md_to_html(path: str) -> str:
    out = subprocess.run(
        ["pandoc", path, "-f", "markdown", "-t", "html5", "--mathjax", "--wrap=none"],
        capture_output=True, text=True,
    )
    if out.returncode != 0:
        raise RuntimeError(out.stderr[:400])
    return out.stdout


def split_front(text: str):
    """返回 (h1, meta dict, body)。meta 只认标题后连续的 '> key：value' 行。"""
    lines = text.splitlines()
    h1 = ""
    i = 0
    while i < len(lines) and not lines[i].strip():
        i += 1
    if i < len(lines) and lines[i].startswith("# "):
        h1 = lines[i][2:].strip()
        i += 1
    meta = {}
    order = []
    while i < len(lines) and (lines[i].startswith(">") or not lines[i].strip()):
        line = lines[i]
        if line.startswith(">"):
            m = re.match(r">\s*([^：:]{2,8})[：:]\s*(.*)", line)
            if m:
                k, v = m.group(1).strip(), m.group(2).strip()
                meta[k] = v
                order.append(k)
            elif order:
                meta[order[-1]] += " " + line.lstrip("> ").strip()
        i += 1
    body = "\n".join(lines[i:])
    return h1, meta, body


def parse_article(path: str) -> dict:
    raw = open(path, encoding="utf-8").read()
    h1, meta, body_md = split_front(raw)
    m = re.match(r"([A-Za-z]{2})(\d{3})", os.path.basename(path))
    aid = m.group(0) if m else os.path.basename(path)[:5]
    title = h1
    if "·" in title:
        title = title.split("·", 1)[1].strip()
    tmp = os.path.join("/tmp", f"zero_site_{aid}.md")
    open(tmp, "w", encoding="utf-8").write(body_md)
    body_html = add_anchors(md_to_html(tmp))
    os.unlink(tmp)
    return {"id": aid, "prefix": aid[:2], "title": title, "h1": h1,
            "meta": meta, "html": body_html, "path": path}


def meta_table(meta: dict) -> str:
    rows = []
    for k in ("状态", "前置", "关联脚本", "数据", "可复跑包", "登记日期"):
        v = meta.get(k)
        if not v:
            continue
        if k in ("关联脚本", "数据", "可复跑包"):
            v = f"<details><summary>{len(v.split('、'))} 项</summary><div>{html.escape(v)}</div></details>"
        else:
            v = html.escape(v)
        rows.append(f"<tr><th>{k}</th><td>{v}</td></tr>")
    return f'<div class="meta"><table>{"".join(rows)}</table></div>' if rows else ""


def year_of(meta: dict) -> str:
    d = meta.get("登记日期", "")
    m = re.search(r"(20\d\d)", d)
    return m.group(1) if m else "2026"


def cite_block(a: dict) -> str:
    return f"""<div class="cite"><strong>引用</strong>
<pre>@misc{{zero_{a['id']},
  title  = {{{a['title']}}},
  author = {{{AUTHOR}}},
  year   = {{{year_of(a['meta'])}}},
  note   = {{Zero 库，篇号 {a['id']}}},
  url    = {{{SITE_URL}/{a['id']}/}}
}}</pre></div>"""


def build(limit: int | None, out_dir: str) -> None:
    files = sorted(f for f in os.listdir(ROOT)
                   if f.endswith(".md") and f[:2] in PREFIXES)
    if limit:
        files = files[:limit]
    arts = []
    for f in files:
        try:
            arts.append(parse_article(os.path.join(ROOT, f)))
        except Exception as exc:  # noqa: BLE001
            print(f"  skip {f}: {exc}", file=sys.stderr)
    arts.sort(key=lambda a: a["id"])
    os.makedirs(out_dir, exist_ok=True)
    katex_dir = os.path.join(out_dir, "katex")
    os.makedirs(katex_dir, exist_ok=True)
    open(os.path.join(out_dir, "style.css"), "w", encoding="utf-8").write(CSS)
    open(os.path.join(out_dir, ".nojekyll"), "w").write("")

    # 文章页
    for i, a in enumerate(arts):
        d = os.path.join(out_dir, a["id"])
        os.makedirs(d, exist_ok=True)
        prev_a = arts[i - 1] if i > 0 else None
        next_a = arts[i + 1] if i + 1 < len(arts) else None
        nav = '<div class="nav">'
        nav += f'<a href="../{prev_a["id"]}/">← {prev_a["id"]}</a>' if prev_a else "<span></span>"
        nav += f'<a href="../{next_a["id"]}/">{next_a["id"]} →</a>' if next_a else "<span></span>"
        nav += "</div>"
        body = (f'<h1>{html.escape(a["h1"])}</h1>'
                + meta_table(a["meta"]) + a["html"] + cite_block(a) + nav)
        html_out = TEMPLATE.format(title=html.escape(a["h1"]), desc=html.escape(a["title"]),
                                   root="../", body=body)
        open(os.path.join(d, "index.html"), "w", encoding="utf-8").write(html_out)

    # 首页
    groups = {}
    for a in arts:
        groups.setdefault(a["prefix"], []).append(a)
    parts = ['<h1>Zero</h1>',
             f'<p class="hero">一个可核验的中文推导库：<strong>{len(arts)}</strong> 篇，'
             '按篇号组织；每个命题/定理有独立锚点，可直接引用。<a href="method/index.html">这个库怎么维护</a>。'
             '数据集与工具见 <a href="https://github.com/sdoygb/Zero">GitHub</a>。</p>',
             '<input id="q" placeholder="搜索：篇号、标题、正文片段…" autocomplete="off">',
             '<ul id="hits"></ul>']
    names = {"Zb": "Zb 理论主库", "Zc": "Zc 分子·生物", "Zd": "Zd 超导", "Zs": "Zs 社会·政治场"}
    for p in PREFIXES:
        if p not in groups:
            continue
        parts.append(f'<div class="list" id="{p}"><h3>{names[p]}（{len(groups[p])}）</h3><ul class="docs">')
        for a in groups[p]:
            st = a["meta"].get("状态", "")
            parts.append(f'<li><span class="id">{a["id"]}</span>'
                         f'<a href="{a["id"]}/">{html.escape(a["title"])}</a>'
                         f'<span class="st">{html.escape(st)}</span></li>')
        parts.append("</ul></div>")
    parts.append(INDEX_SCRIPT)
    open(os.path.join(out_dir, "index.html"), "w", encoding="utf-8").write(
        TEMPLATE.format(title="Zero · 推导库", desc="Zero：可核验的中文推导库",
                        root="", body="\n".join(parts)))

    # 方法学文章（METHOD.md → /method/）
    method_src = os.path.join(ROOT, "METHOD.md")
    if os.path.exists(method_src):
        mdir = os.path.join(out_dir, "method")
        os.makedirs(mdir, exist_ok=True)
        mbody = add_anchors(md_to_html(method_src))
        open(os.path.join(mdir, "index.html"), "w", encoding="utf-8").write(
            TEMPLATE.format(title="Zero · 方法：293 篇推导库怎么维护",
                            desc="How the library is kept checkable", root="../", body=mbody))

    # 搜索索引
    idx = []
    for a in arts:
        text = re.sub(r"<[^>]+>", " ", a["html"])
        text = html.unescape(re.sub(r"\s+", " ", text))[:900]
        idx.append({"id": a["id"], "t": a["title"], "u": a["id"] + "/", "s": text})
    json.dump(idx, open(os.path.join(out_dir, "search.json"), "w", encoding="utf-8"),
              ensure_ascii=False)

    # sitemap / llms.txt
    urls = "".join(f"<url><loc>{SITE_URL}/{a['id']}/</loc></url>" for a in arts)
    open(os.path.join(out_dir, "sitemap.xml"), "w", encoding="utf-8").write(
        '<?xml version="1.0" encoding="UTF-8"?>'
        f'<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">'
        f"<url><loc>{SITE_URL}/</loc></url><url><loc>{SITE_URL}/method/</loc></url>{urls}</urlset>")
    lines = ["# Zero", "",
             "> 可核验的中文推导库；每篇一个 URL，命题/定理有锚点。", ""]
    for a in arts:
        lines.append(f"- [{a['id']} {a['title']}]({SITE_URL}/{a['id']}/)")
    open(os.path.join(out_dir, "llms.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")

    print(f"built {len(arts)} articles -> {out_dir}")
    if len(arts):
        print("sample:", f"{out_dir}/{arts[0]['id']}/index.html")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--out", default=os.path.join(ROOT, "docs"))
    args = ap.parse_args()
    build(args.limit, args.out)


if __name__ == "__main__":
    main()
