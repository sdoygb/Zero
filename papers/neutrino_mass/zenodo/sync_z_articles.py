#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Z 篇的 Zenodo 同步（默认只盘点，不发）。

设计原则：**没有映射就不发**。旧记录用 Z###、当前用 Zb/Zc/Zd/Zs，标题也重写过，
按标题自动匹配不可靠（实测 230 篇里只有 1 篇相似度 > 0.55），盲发会造重复 DOI。

用法：
    python3 sync_z_articles.py                     # 盘点：列出每篇的状态与缺失
    python3 sync_z_articles.py --skeleton          # 生成 z_mapping.json 骨架（待填）
    python3 sync_z_articles.py --apply             # 按 z_mapping.json 执行（需人工填好）

z_mapping.json 格式：
{
  "Zc001": {"mode": "new"},                      # 新建记录
  "Zb001": {"mode": "version", "record_id": 23430202},   # 在旧记录上发新版本
  "Zb002": {"mode": "skip"}                      # 暂不发
}
未出现在映射里的篇：默认 skip，并在报告里列出。
"""
import argparse
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
VAULT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MAP = os.path.join(HERE, "z_mapping.json")
PDF_DIRS = [
    os.path.join(VAULT, "_staging", "pdf_src", "pdf_export"),
    os.path.join(VAULT, "pdf_export"),
]


def notes():
    out = []
    for p in sorted(glob.glob(os.path.join(VAULT, "Z[bdsc][0-9][0-9][0-9]_*.md"))):
        key = os.path.basename(p)[:5]
        out.append(key)
    return out


def pdf_for(key):
    for d in PDF_DIRS:
        hits = glob.glob(os.path.join(d, key + "_*.pdf"))
        if hits:
            return hits[0]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skeleton", action="store_true", help="生成 z_mapping.json 骨架")
    ap.add_argument("--apply", action="store_true", help="按映射执行（默认只盘点）")
    a = ap.parse_args()

    ks = notes()
    have_pdf = {k: pdf_for(k) for k in ks}
    print(f"当前篇数 {len(ks)}；有 PDF 的 {sum(1 for v in have_pdf.values() if v)} 篇")
    miss = [k for k, v in have_pdf.items() if not v]
    print(f"缺 PDF 的 {len(miss)} 篇：{', '.join(miss[:12])}{' …' if len(miss) > 12 else ''}")

    if a.skeleton:
        if os.path.exists(MAP):
            sys.exit(f"{MAP} 已存在，先移走再生成骨架")
        skel = {}
        for k in ks:
            skel[k] = {"mode": "new" if k.startswith(("Zc", "Zd", "Zs")) else "skip"}
        json.dump(skel, open(MAP, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        print("已生成骨架：", MAP, "（先人工核对 Zb 族的 mode/record_id）")
        return

    if not os.path.exists(MAP):
        print("\n没有 z_mapping.json：先 --skeleton，再人工填 Zb 族的 record_id。")
        return

    m = json.load(open(MAP, encoding="utf-8"))
    todo_new = [k for k, v in m.items() if v.get("mode") == "new"]
    todo_ver = [k for k, v in m.items() if v.get("mode") == "version"]
    skip = [k for k in ks if k not in m or m[k].get("mode") in (None, "skip")]
    no_pdf = [k for k in todo_new + todo_ver if not have_pdf.get(k)]
    print(f"\n新建 {len(todo_new)}；发新版本 {len(todo_ver)}；跳过 {len(skip)}；缺 PDF {len(no_pdf)}")

    if not a.apply:
        print("\n[dry-run] 未发任何东西。")
        return

    if no_pdf:
        sys.exit("有目标缺 PDF，先补 PDF 再 --apply：" + ", ".join(no_pdf[:10]))

    from deposit_paper import call, token, upload  # 复用同一套 API 封装

    tok = token()
    for k in todo_new:
        dep = call("POST", "/depositions", tok, payload={})
        upload(dep["links"]["bucket"], have_pdf[k], tok)
        call("PUT", f"/depositions/{dep['id']}", tok, payload=_meta(k, have_pdf[k]))
        print("新建 draft", k, "id=", dep["id"], "（未发布）")
    for k in todo_ver:
        rid = m[k]["record_id"]
        nv = call("POST", f"/depositions/{rid}/actions/newversion", tok, payload={})
        print("新版本 draft", k, "←", nv.get("links", {}).get("latest_draft", ""))
    print("\n注：本脚本只建 draft，不 publish；发布请在网页逐条确认。")


def _meta(key, pdf):
    title = os.path.basename(pdf)[:-4].replace("_", "：", 1)
    return {
        "metadata": {
            "title": title,
            "upload_type": "publication",
            "publication_type": "preprint",
            "creators": [{"name": "AUTHOR_NAME_TO_FILL"}],
            "license": "CC-BY-4.0",
            "access_right": "open",
            "language": "zho",
            "description": "Zero 推导库正文（模板描述，落盘前请替换为篇摘要首段）。",
        }
    }


if __name__ == "__main__":
    main()
