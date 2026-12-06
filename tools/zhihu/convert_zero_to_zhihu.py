#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把 Zero 库的正式篇（Zb/Zc/Zd/Zs）批量转成知乎草稿载荷（validate_out/）。

链路：md → zhihu_convert.convert() → validate_out/<篇号>.json
再由 create_drafts.py 读取，用浏览器登录态建**草稿**（不发布）。

用法：
  python3 convert_zero_to_zhihu.py --limit 3
  python3 convert_zero_to_zhihu.py --only Zb072
  python3 convert_zero_to_zhihu.py                 # 全部 293 篇
"""
import argparse
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))   # Zero/
sys.path.insert(0, HERE)
import zhihu_convert  # noqa: E402

OUT_DIR = os.path.join(HERE, "validate_out")
PAT = re.compile(r"^(Z[bcds])(\d{3})_")


def preprocess(text):
    """把 LaTeX 定界符统一成 zhihu_convert 能处理的 $..$ / $$..$$。

    原文里 $..$ 是主形式，但也混着 \(..\) 与 \[..\]：
    前者是真公式（丢掉会变成裸 LaTeX 文本），后者是块公式。
    先转成 $ 形式，再清掉残余的转义括号。
    """
    text = re.sub(r"\\\[(\d+(?:\.\d+)?(?:mm|pt|cm|em|ex|in))\]", r"\\", text)
    text = re.sub(r"\\\[(.+?)\\\]", r"$$\1$$", text, flags=re.S)
    text = re.sub(r"\\\((.+?)\\\)", r"$\1$", text, flags=re.S)
    for a, b in ((r"\\\(", "("), (r"\\\)", ")"), (r"\\\[", "["), (r"\\\]", "]"),
                 (r"\\\{", "{"), (r"\\\}", "}")):
        text = re.sub(a, b, text)
    return text


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--only", default="")
    args = ap.parse_args()

    os.makedirs(OUT_DIR, exist_ok=True)
    files = []
    for f in glob.glob(os.path.join(ROOT, "*.md")):
        if PAT.match(os.path.basename(f)):
            files.append(f)
    files.sort()
    if args.only:
        files = [f for f in files if args.only in os.path.basename(f)]
    if args.limit:
        files = files[:args.limit]
    print(f"待转换 {len(files)} 篇 → {OUT_DIR}", flush=True)

    ok = fail = 0
    for i, md in enumerate(files, 1):
        base = os.path.basename(md)
        m = PAT.match(base)
        code = m.group(1) + m.group(2)
        tmp = os.path.join(OUT_DIR, f"_tmp_{code}.md")
        try:
            open(tmp, "w", encoding="utf-8").write(preprocess(open(md, encoding="utf-8").read()))
            payload = zhihu_convert.convert(tmp)
            title = payload["title"]
            if code in title:
                payload["title"] = re.sub(rf"^{re.escape(code)}\s*[·:：]\s*", f"{code} ", title)
            else:
                payload["title"] = f"{code} {title}"
            # 标题单独给了，正文开头那个 H2 是重复的，去掉
            payload["body"] = re.sub(r"^\s*<h2[^>]*>.*?</h2>\s*", "",
                                     payload["body"], count=1, flags=re.S)
            payload.setdefault("_src", base)
            with open(os.path.join(OUT_DIR, f"{code}.json"), "w", encoding="utf-8") as fh:
                json.dump(payload, fh, ensure_ascii=False)
            print(f"  [{i}/{len(files)}] ✓ {code}  {payload['title'][:44]:46} body={len(payload['body'])}",
                  flush=True)
            ok += 1
        except Exception as exc:  # noqa: BLE001
            print(f"  [{i}/{len(files)}] ✗ {code} {base[:44]}: {str(exc)[:100]}", flush=True)
            fail += 1
        finally:
            if os.path.exists(tmp):
                os.remove(tmp)
    print(f"== 完成: 成功 {ok} 失败 {fail} ==", flush=True)


if __name__ == "__main__":
    main()
