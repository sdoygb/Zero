#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把未发布的 Z 篇发到 Zenodo（InvenioRDM 新 API）。

流程（每条）：
  1. POST /api/records                     建 draft
  2. POST /records/{id}/draft/files        [{"key": name}]
  3. PUT  /records/{id}/draft/files/{name}/content   (application/octet-stream)
  4. POST /records/{id}/draft/files/{name}/commit
  5. PUT  /records/{id}/draft              完整 metadata（PUT 是整体替换，不能只传一个字段）
  6. POST /records/{id}/draft/actions/publish

已有 draft 的篇直接复用（先补全 metadata 再发布），不重复建。
进度写 publish_log.json，可断点续跑。

用法：
  python3 publish_z_batch.py --list              # 只看要发哪些
  python3 publish_z_batch.py --apply            # 发全部未发的
  python3 publish_z_batch.py --apply --keys Zc004,Zd006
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
PDFDIR = os.path.join(VAULT, "_staging", "pdf_batch_20261129", "pdf_export")
METADIR = os.path.join(HERE, "metadata_z")
LOG = os.path.join(HERE, "publish_log.json")
API = "https://zenodo.org/api"
TODAY = "2026-11-29"


def token():
    t = os.environ.get("ZENODO_TOKEN", "").strip()
    p = os.path.join(VAULT, "zenodo_tools", ".zenodo_token")
    if not t and os.path.exists(p):
        t = open(p, encoding="utf-8").read().strip()
    if not t:
        sys.exit("缺 token")
    return t


TOK = None


def call(method, url, payload=None, raw=None, ctype="application/json", tries=4):
    data = raw if raw is not None else (json.dumps(payload).encode() if payload is not None else None)
    headers = {"Authorization": "Bearer " + TOK, "Content-Type": ctype, "Accept": "application/json"}
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers, method=method)
            with urllib.request.urlopen(req, timeout=180) as r:
                body = r.read()
                return r.status, (json.loads(body) if body.strip() else {})
        except urllib.error.HTTPError as e:
            return e.code, e.read(500)
        except Exception as e:                    # noqa: BLE001
            last = e
            time.sleep(2 + 2 * i)
    return "ERR", repr(last)[:200].encode()


def rdm_meta(key):
    legacy = json.load(open(os.path.join(METADIR, f"{key}.json"), encoding="utf-8"))["metadata"]
    return {"metadata": {
        "title": legacy["title"],
        "description": legacy.get("description") or legacy["title"],
        "resource_type": {"id": "publication-preprint"},
        "creators": [{"person_or_org": {"type": "personal",
                                        "given_name": "Guobin", "family_name": "Ouyang"}}],
        "publication_date": TODAY,
        "publisher": "Zenodo",
        "languages": [{"id": "zho"}],
        "keywords": legacy.get("keywords", [])[:5],
        "rights": [{"id": "cc-by-4.0"}],
    }}


def upload(did, path):
    name = os.path.basename(path)
    q = urllib.parse.quote(name)
    c, r = call("POST", f"{API}/records/{did}/draft/files", [{"key": name}])
    if c >= 300 and c != 400:
        return False, f"init {c}"
    c, r = call("PUT", f"{API}/records/{did}/draft/files/{q}/content",
                raw=open(path, "rb").read(), ctype="application/octet-stream")
    if c >= 300:
        return False, f"content {c}"
    c, r = call("POST", f"{API}/records/{did}/draft/files/{q}/commit", {})
    if c >= 300:
        return False, f"commit {c}"
    return True, "ok"


def publish_one(key, draft_id=None, log=None):
    pdf = os.path.join(PDFDIR, next((f for f in os.listdir(PDFDIR) if f.startswith(key + "_")), ""))
    if not os.path.exists(pdf):
        return None, "缺 PDF"
    if draft_id is None:
        c, r = call("POST", f"{API}/records", {})
        if c not in (200, 201):
            return None, f"create {c}"
        draft_id = r["id"]
    if draft_id:
        ok, msg = upload(draft_id, pdf)
        if not ok:
            return draft_id, msg
    c, r = call("PUT", f"{API}/records/{draft_id}/draft", rdm_meta(key))
    if c >= 300:
        return draft_id, f"meta {c}: {r[:120]}"
    c, r = call("POST", f"{API}/records/{draft_id}/draft/actions/publish", {})
    if c in (200, 201, 202):
        return draft_id, f"published {r.get('doi')}"
    return draft_id, f"publish {c}: {r[:150]}"


def main():
    global TOK
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--keys")
    a = ap.parse_args()
    TOK = token()

    recs = json.load(open(os.path.join(VAULT, "zenodo_tools", "account_records_live.json"), encoding="utf-8"))
    import re
    pat = re.compile(r"^(Z[bdsc])(\d{3})")
    pub = {m.group(1) + m.group(2) for r in recs for m in [pat.match(r.get("title") or "")] if m}
    todo = []
    for f in sorted(os.listdir(METADIR)):
        if not f.endswith(".json"):
            continue
        key = f[:-5]
        if key in pub:
            continue
        if a.keys and key not in a.keys.split(","):
            continue
        done = {}
        if os.path.exists(LOG):
            done = json.load(open(LOG, encoding="utf-8"))
        if key in done and str(done[key].get("result", "")).startswith("published"):
            continue
        todo.append(key)

    # 已有 draft 的复用
    drafts = {}
    c, lst = call("GET", f"{API}/deposit/depositions?size=100")
    if isinstance(lst, list):
        for d in lst:
            m = pat.match(((d.get("metadata") or {}).get("title") or ""))
            if m:
                drafts.setdefault(m.group(1) + m.group(2), d["id"])

    print(f"待发 {len(todo)} 篇；其中已有 draft 的 {sum(1 for k in todo if k in drafts)} 篇")
    if not a.apply:
        for k in todo:
            print(f"  {k} {'(复用 draft %d)' % drafts[k] if k in drafts else '(新建)'}")
        return

    log = json.load(open(LOG, encoding="utf-8")) if os.path.exists(LOG) else {}
    for i, k in enumerate(todo, 1):
        did, msg = publish_one(k, drafts.get(k))
        log[k] = {"draft": did, "result": msg, "time": time.strftime("%Y-%m-%d %H:%M:%S")}
        json.dump(log, open(LOG, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        print(f"[{i}/{len(todo)}] {k}: {msg}", flush=True)
        time.sleep(1)
    ok = sum(1 for v in log.values() if str(v["result"]).startswith("published"))
    print(f"\n完成：成功 {ok} / {len(log)}")


if __name__ == "__main__":
    main()
