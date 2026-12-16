#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd039_window_ad.py — 300 K 窗口在完整 Allen–Dynes 下的 λ 依赖。

输出 `data/zd039_window_ad.json`：
  · boundary：R(λ)=T_c/ω_log 与 ω_req(λ)（r=ω2/ω_log = 1.00/1.06/1.17，μ*=0.10）
  · jarvis：1058 条 JARVIS 的复扫（λ、ω_log 用表值，ω2 由原始 α²F 算，μ* 用表值）
  · mp：7678 条 MP 的复扫（λ、ω_log 用表值，r 取 1.00 与 1.17 两端，μ*=0.10）

口径：
  T_c = f1 f2 (ω_log/1.2) exp[-1.04(1+λ)/(λ - μ*(1+0.62λ))]
  f1 = [1+(λ/Λ1)^{3/2}]^{1/3}, Λ1=2.46(1+3.8μ*)
  f2 = 1 + (r-1) λ²/(λ²+Λ2²), Λ2=1.82(1+6.3μ*) r
  r = ω2/ω_log, ω2 = [(2/λ)∫α²F ω dω]^{1/2}
"""
from __future__ import annotations

import csv
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))  # /Users/oygb/Downloads/Zero
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd039_window_ad.json")

MEV_K = 11.604518  # 1 meV in K
MU = 0.10
RS = (1.00, 1.06, 1.17)
LAMS = (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0)


def f1f2(lam: float, ms: float, r: float) -> tuple[float, float]:
    d1 = 2.46 * (1.0 + 3.8 * ms)
    d2 = 1.82 * (1.0 + 6.3 * ms) * r
    f1 = (1.0 + (lam / d1) ** 1.5) ** (1.0 / 3.0)
    f2 = 1.0 + (r - 1.0) * lam * lam / (lam * lam + d2 * d2)
    return f1, f2


def ratio(lam: float, ms: float, r: float) -> float:
    """T_c / ω_log（K/K），完整 AD。"""
    den = lam - ms * (1.0 + 0.62 * lam)
    if den <= 0:
        return float("nan")
    f1, f2 = f1f2(lam, ms, r)
    return (1.0 / 1.2) * math.exp(-1.04 * (1.0 + lam) / den) * f1 * f2


def tc_ad(lam: float, wlog: float, ms: float, r: float) -> float:
    q = ratio(lam, ms, r)
    return float("nan") if not np.isfinite(q) else q * wlog


def omega2_from_a2f(x, y) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = x > 1e-6
    x, y = x[m], y[m]
    if x.size < 3:
        return float("nan")
    lam = 2.0 * np.trapezoid(y / x, x)
    if lam <= 0:
        return float("nan")
    s = 2.0 * np.trapezoid(y * x, x) / lam
    return math.sqrt(s) * MEV_K if s > 0 else float("nan")


def boundary() -> dict:
    rows = []
    for lam in LAMS:
        row = {"lambda": lam}
        for r in RS:
            q = ratio(lam, MU, r)
            row[f"R_{r:.2f}"] = round(q, 6) if np.isfinite(q) else None
            row[f"wreq_{r:.2f}"] = round(300.0 / q, 1) if np.isfinite(q) and q > 0 else None
        rows.append(row)
    return {"mu": MU, "r_values": list(RS), "rows": rows}


def jarvis_scan() -> dict:
    table = list(csv.DictReader(open(os.path.join(ZERO, "_staging/批量Tc_全表.csv"))))
    spec = {r["jid"]: r for r in json.load(open(os.path.join(ZERO, "_staging/材料库/jarvis_epc_data_figshare_1058.json")))}
    out = []
    skipped = 0
    for rec in table:
        jid = rec.get("jid", "")
        s = spec.get(jid)
        if s is None:
            skipped += 1
            continue
        try:
            lam = float(rec["lam"])
            wlog = float(rec["wlog_K"])
            ms = float(rec["mustar"])
        except (KeyError, ValueError):
            skipped += 1
            continue
        w2 = omega2_from_a2f(s.get("a2F_original_x", []), s.get("a2F_original_y", []))
        r_act = w2 / wlog if np.isfinite(w2) and wlog > 0 else float("nan")
        tcs = {r: tc_ad(lam, wlog, ms, r) for r in (1.0, 1.17, 2.0)}
        if not all(np.isfinite(v) for v in tcs.values()):
            skipped += 1
            continue
        out.append({"jid": jid, "formula": rec.get("formula", ""), "lam": lam,
                    "wlog_K": wlog, "mustar": ms,
                    "r_actual": round(r_act, 4) if np.isfinite(r_act) else None,
                    "Tc_r100": round(tcs[1.0], 2),
                    "Tc_r117": round(tcs[1.17], 2),
                    "Tc_r200": round(tcs[2.0], 2)})
    top = []
    seen = set()
    for z in sorted(out, key=lambda z: -z["Tc_r117"]):
        if z["formula"] in seen:
            continue
        seen.add(z["formula"])
        top.append(z)
        if len(top) == 5:
            break
    return {"n_table": len(table), "n_valid": len(out), "skipped": skipped,
            "n_300_r100": sum(1 for z in out if z["Tc_r100"] >= 300.0),
            "n_300_r117": sum(1 for z in out if z["Tc_r117"] >= 300.0),
            "n_300_r200": sum(1 for z in out if z["Tc_r200"] >= 300.0),
            "max_Tc_r117": top[0]["Tc_r117"] if top else None,
            "top5_r117": top,
            "r_quantiles": _q([z["r_actual"] for z in out if z["r_actual"] is not None])}


def mp_scan() -> dict:
    table = list(csv.DictReader(open(os.path.join(ZERO, "_staging/MP_声子_分档_全表.csv"))))
    counts = {1.0: 0, 1.17: 0}
    valid = 0
    skipped = 0
    best = {1.0: (-1.0, None), 1.17: (-1.0, None)}
    for rec in table:
        try:
            lam = float(rec["lam"])
            wlog = float(rec["wlog_K"])
        except (KeyError, ValueError):
            skipped += 1
            continue
        if lam <= 0 or wlog <= 0:
            skipped += 1
            continue
        q0 = ratio(lam, MU, 1.0)
        if not np.isfinite(q0):
            skipped += 1
            continue
        valid += 1
        for r in counts:
            tc = tc_ad(lam, wlog, MU, r)
            if tc >= 300.0:
                counts[r] += 1
            if tc > best[r][0]:
                best[r] = (tc, {"formula": rec.get("formula", ""), "mpid": rec.get("mpid", ""),
                                "lam": lam, "wlog_K": wlog, "r": r})
    return {"n_table": len(table), "n_valid": valid, "skipped": skipped,
            "n_300_r1": counts[1.0], "n_300_r117": counts[1.17],
            "max_r1": round(best[1.0][0], 2) if best[1.0][1] else None,
            "max_r117": round(best[1.17][0], 2) if best[1.17][1] else None,
            "argmax_r117": best[1.17][1]}


def _q(v):
    v = sorted(x for x in v if np.isfinite(x))
    if not v:
        return None
    n = len(v)
    return {"n": n, "min": round(v[0], 3), "q25": round(v[n // 4], 3),
            "median": round(v[n // 2], 3), "q75": round(v[3 * n // 4], 3),
            "max": round(v[-1], 3)}


def main() -> None:
    out = {"meta": {"mu": MU, "r_values": list(RS), "t_target": 300,
                    "formula": "AD1975 with f1,f2", "mev_K": MEV_K},
           "boundary": boundary(),
           "jarvis": jarvis_scan(),
           "mp": mp_scan()}
    json.dump(out, open(OUT, "w"), ensure_ascii=False, indent=1)
    b = out["boundary"]["rows"]
    print("lam   wreq(r=1.00) wreq(1.06) wreq(1.17)")
    for row in b:
        print(f"{row['lambda']:5.1f} {row['wreq_1.00']:12.1f} {row['wreq_1.06']:12.1f} {row['wreq_1.17']:12.1f}")
    j = out["jarvis"]
    print(f"\nJARVIS: n={j['n_valid']}/{j['n_table']}  >=300K r=1.0:{j['n_300_r100']} r=1.17:{j['n_300_r117']} r=2.0:{j['n_300_r200']}  max(r=1.17)={j['max_Tc_r117']} K  r={j['r_quantiles']}")
    print("  top:", [(z["formula"], z["Tc_r117"], z["lam"], z["wlog_K"]) for z in j["top5_r117"]])
    m = out["mp"]
    print(f"MP: n={m['n_valid']}/{m['n_table']}  >=300K r=1.0:{m['n_300_r1']}  r=1.17:{m['n_300_r117']}  max={m['max_r117']} K")
    print("saved", OUT)


if __name__ == "__main__":
    main()
