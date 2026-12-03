#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把论文发到 Zenodo（InvenioRDM 新 API）。默认 dry-run，发布要显式 --publish。

    python3 deposit_paper.py                 # 只打印将提交的内容
    python3 deposit_paper.py --apply         # 建 draft + 传 PDF + 写元数据（不发布），打印 draft id
    python3 deposit_paper.py --apply --publish   # 同上并发布

凭据：环境变量 ZENODO_TOKEN，或 <vault>/zenodo_tools/.zenodo_token。
"""
import argparse
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
VAULT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
META = os.path.join(HERE, "metadata_paper.json")
PDF = os.path.join(HERE, "..", "mpla", "neutrino_mass_mpla.pdf")
API = "https://zenodo.org/api"
TODAY = "2026-11-29"


def token():
    t = os.environ.get("ZENODO_TOKEN", "").strip()
    p = os.path.join(VAULT, "zenodo_tools", ".zenodo_token")
    if not t and os.path.exists(p):
        t = open(p, encoding="utf-8").read().strip()
    if not t:
        sys.exit("缺 token：设 ZENODO_TOKEN 或放一份 zenodo_tools/.zenodo_token")
    return t


TOK = None


def call(method, url, payload=None, raw=None, ctype="application/json", tries=4):
    data = raw if raw is not None else (json.dumps(payload).encode() if payload is not None else None)
    headers = {"Authorization": "Bearer " + TOK, "Content-Type": ctype, "Accept": "application/json"}
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=headers,
                                                              method=method), timeout=300) as r:
                body = r.read()
                return r.status, (json.loads(body) if body.strip() else {})
        except urllib.error.HTTPError as e:
            return e.code, e.read(500)
        except Exception as e:                      # noqa: BLE001
            last = e
            time.sleep(2 + 2 * i)
    return "ERR", repr(last)[:200].encode()


def rdm(meta):
    m = dict(meta["metadata"])
    out = {
        "title": m["title"],
        "description": m["description"],
        "resource_type": {"id": "publication-preprint"},
        "creators": [{"person_or_org": {"type": "personal",
                                        "given_name": "Guobin", "family_name": "Ouyang"}}],
        "publication_date": TODAY,
        "publisher": "Zenodo",
        "languages": [{"id": "eng"}],
        "keywords": m.get("keywords", [])[:6],
        "rights": [{"id": "cc-by-4.0"}],
    }
    return {"metadata": out}


def main():
    global TOK
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--publish", action="store_true")
    a = ap.parse_args()

    meta = json.load(open(META, encoding="utf-8"))
    if not os.path.exists(PDF):
        sys.exit("找不到 PDF：" + PDF)
    print("=== 提交内容 ===")
    print("标题 :", meta["metadata"]["title"])
    print("类型 : publication / preprint")
    print("许可 : CC-BY-4.0")
    print("文件 :", os.path.basename(PDF), f"({os.path.getsize(PDF)/1048576:.2f} MB)")
    if not a.apply:
        print("\n[dry-run] 未做任何网络请求。加 --apply 建 draft。")
        return

    TOK = token()
    c, r = call("POST", f"{API}/records", {})
    if c not in (200, 201):
        sys.exit(f"建 draft 失败 {c}: {r[:200]}")
    did = r["id"]
    name = os.path.basename(PDF)
    q = urllib.parse.quote(name)
    print(f"\ndraft id={did}")
    print("init  :", call("POST", f"{API}/records/{did}/draft/files", [{"key": name}])[0])
    print("upload:", call("PUT", f"{API}/records/{did}/draft/files/{q}/content",
                          raw=open(PDF, "rb").read(), ctype="application/octet-stream")[0])
    print("commit:", call("POST", f"{API}/records/{did}/draft/files/{q}/commit", {})[0])
    print("meta  :", call("PUT", f"{API}/records/{did}/draft", rdm(meta))[0])

    if a.publish:
        c, r = call("POST", f"{API}/records/{did}/draft/actions/publish", {})
        print("publish:", c, r.get("doi") if isinstance(r, dict) else r[:200])
    else:
        print(f"\n未发布。预览 https://zenodo.org/records/{did}（draft），确认后：")
        print(f"  curl -X POST -H 'Authorization: Bearer $TOKEN' {API}/records/{did}/draft/actions/publish")


if __name__ == "__main__":
    main()
