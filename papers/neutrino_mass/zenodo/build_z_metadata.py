#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""为未发布的 Z 篇生成 Zenodo metadata（标题/描述/关键词）与清单 CSV。

输入：库根 Z*.md（真目录）+ 已生成的 PDF（_staging/pdf_batch_20261129/pdf_export/）
输出：metadata_z/<KEY>.json、manifest_z.csv
"""
import csv, glob, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
VAULT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
PDFDIR = os.path.join(VAULT, "_staging", "pdf_batch_20261129", "pdf_export")
OUT = os.path.join(HERE, "metadata_z")
CREATOR = os.environ.get("ZENODO_CREATOR", "Ouyang, Guobin")


def parse(path):
    text = open(path, encoding="utf-8").read()
    lines = text.split("\n")
    title = None
    for l in lines[:3]:
        if l.startswith("# "):
            title = re.sub(r"^#\s*Z[bdsc]\d{3}\s*[·:：]?\s*", "", l).strip()
            break
    key = os.path.basename(path)[:5]
    if not title:
        title = os.path.basename(path)[6:-3].replace("_", " ")
    # 摘要：## 摘要 之后的首段；没有就取前言引用块之后的第一段
    m = re.search(r"^##\s*摘要\s*$(.*?)(?=^##\s)", text, re.S | re.M)
    body = m.group(1) if m else text
    paras = [p.strip() for p in re.split(r"\n\s*\n", body) if p.strip()]
    desc = next((p for p in paras if not p.startswith((">", "|", "$", "!", "-", "*"))), paras[0] if paras else "")
    desc = re.sub(r"\s+", " ", desc)[:1200]
    return key, title, desc


def keywords(title):
    toks = re.split(r"[：:，,、\s（）()]+", title)
    toks = [t for t in toks if len(t) >= 2][:5]
    return toks or ["Zero 推导库"]


def main():
    os.makedirs(OUT, exist_ok=True)
    recs = json.load(open(os.path.join(HERE, "..", "..", "..", "zenodo_tools",
                                       "account_records_live.json"), encoding="utf-8"))
    pat = re.compile(r"^(Z[bdsc])(\d{3})")
    published = {m.group(1) + m.group(2) for r in recs
                 for m in [pat.match(r.get("title") or "")] if m}
    rows = []
    for p in sorted(glob.glob(os.path.join(VAULT, "Z[bdsc][0-9][0-9][0-9]_*.md"))):
        key = os.path.basename(p)[:5]
        if key in published:
            continue
        pdf = os.path.join(PDFDIR, os.path.basename(p)[:-3] + ".pdf")
        k, title, desc = parse(p)
        meta = {"metadata": {
            "title": title,
            "upload_type": "publication",
            "publication_type": "preprint",
            "creators": [{"name": CREATOR}],
            "keywords": keywords(title),
            "license": "CC-BY-4.0",
            "access_right": "open",
            "language": "zho",
            "description": desc or title,
        }}
        json.dump(meta, open(os.path.join(OUT, f"{k}.json"), "w"),
                  ensure_ascii=False, indent=1)
        rows.append([k, title, os.path.basename(pdf), "yes" if os.path.exists(pdf) else "NO", len(desc)])
    with open(os.path.join(HERE, "manifest_z.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["key", "title", "pdf", "pdf_ok", "desc_chars"]); w.writerows(rows)
    print("生成 metadata:", len(rows), " 缺 PDF:", sum(1 for r in rows if r[3] != "yes"))
    print("→", OUT)


if __name__ == "__main__":
    main()
