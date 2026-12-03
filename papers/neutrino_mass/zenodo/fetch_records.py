#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""拉取账户全部记录到 account_records_live.json（按 owners 搜索，25 条/页）。"""
import json, os, sys, time, urllib.request, urllib.error

OWNER = os.environ.get("ZENODO_OWNER_ID", "1620026")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..",
                   "zenodo_tools", "account_records_live.json")


def main():
    out, page, total = [], 1, None
    while True:
        url = (f"https://zenodo.org/api/records?q=owners%3A{OWNER}"
               f"&size=25&page={page}")
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=45) as r:
                    d = json.load(r)
                break
            except Exception as e:            # noqa: BLE001
                print(f"page {page} attempt {attempt+1}: {e}", flush=True)
                time.sleep(3)
        else:
            page += 1
            if page > 60:
                break
            continue
        hits, total = d["hits"]["hits"], d["hits"]["total"]
        if not hits:
            break
        for h in hits:
            m = h.get("metadata", {})
            out.append({"id": h["id"], "conceptdoi": h.get("conceptdoi"),
                        "title": m.get("title", ""), "date": m.get("publication_date"),
                        "version": m.get("version")})
        json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
        if page % 5 == 0:
            print(f"page {page}: {len(out)}/{total}", flush=True)
        if len(out) >= total:
            break
        page += 1
    print("done", len(out), "of", total)
    print("→", os.path.normpath(OUT))


if __name__ == "__main__":
    main()
