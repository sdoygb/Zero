#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""修正本轮 71 条记录的标题：重复的删掉，其余删掉后带编号重建。

- 7 条与既有记录重复（Zb011/Zb029/Zb101/Zc004/Zd006/Zd025/Zd030）：删掉我新建的那条，
  原记录（带编号）保留，不动。
- 其余 64 条：删掉无编号的那条，用 "ZbXXX · 原标题" 重建并发布。
"""
import json, os, re, time, urllib.error, urllib.parse, urllib.request

HERE=os.path.dirname(os.path.abspath(__file__))
VAULT=os.path.abspath(os.path.join(HERE,"..","..",".."))
PDFDIR=os.path.join(VAULT,"_staging","pdf_batch_20261129","pdf_export")
METADIR=os.path.join(HERE,"metadata_z")
LOG=os.path.join(HERE,"publish_log.json")
API="https://zenodo.org/api"
TODAY="2026-11-29"
DUPS={"Zb011","Zb029","Zb101","Zc004","Zd006","Zd025","Zd030"}

TOK=open(os.path.join(VAULT,"zenodo_tools",".zenodo_token"),encoding="utf-8").read().strip()

def call(m,u,p=None,raw=None,ct="application/json",tries=4):
    d=raw if raw is not None else (json.dumps(p).encode() if p is not None else None)
    h={"Authorization":"Bearer "+TOK,"Content-Type":ct,"Accept":"application/json"}
    last=None
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u,data=d,headers=h,method=m), timeout=180) as r:
                b=r.read(); return r.status,(json.loads(b) if b.strip() else {})
        except urllib.error.HTTPError as e:
            return e.code, e.read(400)
        except Exception as e:
            last=e; time.sleep(2+2*i)
    return "ERR", repr(last)[:150].encode()

def delete(rid, reason, comment):
    return call("POST", f"{API}/records/{rid}/request-deletion", {"reason":reason,"comment":comment})[0]

def make(key):
    meta=json.load(open(os.path.join(METADIR,f"{key}.json"),encoding="utf-8"))["metadata"]
    pdf=next(f for f in os.listdir(PDFDIR) if f.startswith(key+"_"))
    c,r=call("POST", f"{API}/records", {})
    if c not in (200,201): return None, f"create {c}"
    did=r["id"]; name=pdf; q=urllib.parse.quote(name)
    call("POST", f"{API}/records/{did}/draft/files", [{"key":name}])
    call("PUT", f"{API}/records/{did}/draft/files/{q}/content",
         raw=open(os.path.join(PDFDIR,name),"rb").read(), ct="application/octet-stream")
    call("POST", f"{API}/records/{did}/draft/files/{q}/commit", {})
    meta2={"metadata":{
        "title": f"{key} · {meta['title']}",
        "description": meta.get("description") or meta["title"],
        "resource_type":{"id":"publication-preprint"},
        "creators":[{"person_or_org":{"type":"personal","given_name":"Guobin","family_name":"Ouyang"}}],
        "publication_date":TODAY, "publisher":"Zenodo",
        "languages":[{"id":"zho"}], "keywords": meta.get("keywords",[])[:5],
        "rights":[{"id":"cc-by-4.0"}]}}
    c,r=call("PUT", f"{API}/records/{did}/draft", meta2)
    if c>=300: return did, f"meta {c}"
    c,r=call("POST", f"{API}/records/{did}/draft/actions/publish", {})
    if c in (200,201,202): return did, f"published {r.get('doi')}"
    return did, f"publish {c}: {r[:120]}"

def main():
    log=json.load(open(LOG,encoding="utf-8"))
    for k,v in log.items():
        m=str(v.get("result","")).split()[-1]
        if not m.startswith("10.5281"): continue
        rid=int(m.split(".")[-1])
        if k in DUPS:
            if v.get("deleted"): continue
            c=delete(rid, "duplicate", f"Duplicate of an existing numbered record for {k}; created by an automated run whose census of published records was incomplete.")
            v["deleted"]=c; v["result"]=f"deleted(dup) {m}"
            print(f"{k}: 删重复 {rid} → {c}", flush=True)
        else:
            if v.get("rebuilt"): continue
            c=delete(rid, "replaced", f"Title lacked the {k} number; this record is re-created with the numbered title.")
            did,msg=make(k)
            v["rebuild"]={"old_id":rid,"new_draft":did,"result":msg}
            v["result"]=msg
            print(f"{k}: 删 {rid} → {c}；重建 → {msg}", flush=True)
        json.dump(log, open(LOG,"w",encoding="utf-8"), ensure_ascii=False, indent=1)
        time.sleep(1)
    ok=sum(1 for v in log.values() if str(v.get("result","")).startswith("published"))
    print("完成，published 计数:",ok)

if __name__=="__main__":
    main()
