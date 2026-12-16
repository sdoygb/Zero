#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""vdp_analysis.py — Ni-W/C 实验包：van der Pauw + FTO 并联修正。

输入 CSV（模板见 results/vdp_template.csv）：
  sample,T_K,RA,RB,RA_sub,RB_sub,note
  RA/RB        = 样品的两组 van der Pauw 电阻（V/I, ohm）
  RA_sub/RB_sub= 同片参考条（裸 FTO）的两组电阻（ohm）
输出：每样品在 300 K 与 195 K 的 R_sheet、R_film（并联修正）、跌落分数、连续性闸门。

用法：python3 vdp_analysis.py <csv> [--out json]
自检：python3 vdp_analysis.py --selftest
"""
import argparse, csv, json, math, sys

LN2 = math.log(2.0)

def rs_vdp(RA, RB):
    """正方形 van der Pauw：R_s = (pi/ln2)(R_A+R_B)/2，f=1。"""
    return math.pi / LN2 * (RA + RB) / 2.0

def r_film(rtot, rsub):
    """并联修正：1/R_film = 1/R_total - 1/R_sub。"""
    if rtot <= 0 or rsub <= 0:
        return float("inf")
    g = 1.0 / rtot - 1.0 / rsub
    return 1.0 / g if g > 0 else float("inf")

def drop(r195, r300):
    if r300 is None or r195 is None or r300 <= 0:
        return None
    return 1.0 - r195 / r300

def analyze(rows):
    by = {}
    for r in rows:
        by.setdefault(r["sample"], []).append(r)
    out = {}
    for s, rr in by.items():
        rr.sort(key=lambda x: float(x["T_K"]))
        r300 = min(rr, key=lambda x: abs(float(x["T_K"]) - 300.0))
        r195 = min(rr, key=lambda x: abs(float(x["T_K"]) - 195.0))
        res = {}
        for tag, row in (("300", r300), ("195", r195)):
            rt = rs_vdp(float(row["RA"]), float(row["RB"]))
            rsub = rs_vdp(float(row["RA_sub"]), float(row["RB_sub"]))
            rf = r_film(rt, rsub)
            res[tag] = {"T": float(row["T_K"]), "R_total": rt, "R_sub": rsub, "R_film": rf}
        res["f_meas"] = drop(res["195"]["R_total"], res["300"]["R_total"])
        res["f_film"] = drop(res["195"]["R_film"], res["300"]["R_film"])
        res["gate_continuous"] = res["300"]["R_total"] <= 0.5 * res["300"]["R_sub"]
        out[s] = res
    return out

def selftest():
    # 合成：膜 300K 0.5 -> 195K 0.05；基底 12 -> 18；并联总
    def par(a, b): return 1.0 / (1.0 / a + 1.0 / b)
    c = LN2 / math.pi   # RA = RB = R_s * ln2/pi
    rows = [
        {"sample": "S2", "T_K": "300", "RA": str(par(0.5, 12) * c), "RB": str(par(0.5, 12) * c),
         "RA_sub": str(12 * c), "RB_sub": str(12 * c), "note": "synth"},
        {"sample": "S2", "T_K": "195", "RA": str(par(0.05, 18) * c), "RB": str(par(0.05, 18) * c),
         "RA_sub": str(18 * c), "RB_sub": str(18 * c), "note": "synth"},
    ]
    # RA/RB = R_s *LN2/pi （两组相同）→ rs_vdp 复原 R_s
    out = analyze(rows)
    r = out["S2"]
    ok = (abs(r["300"]["R_total"] - par(0.5, 12)) < 1e-9
          and abs(r["300"]["R_film"] - 0.5) < 1e-9
          and abs(r["195"]["R_film"] - 0.05) < 1e-9
          and abs(r["f_film"] - 0.9) < 1e-9)
    print("selftest:", "PASS" if ok else "FAIL", json.dumps(r, indent=1))
    return 0 if ok else 1

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="?")
    ap.add_argument("--out", default=None)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    with open(a.csv, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    out = analyze(rows)
    for s, r in out.items():
        print("%-8s 300K: Rtot=%.3f Rfilm=%.3f | 195K: Rtot=%.3f Rfilm=%.3f | f_meas=%.1f%% f_film=%.1f%% | 连续=%s"
              % (s, r["300"]["R_total"], r["300"]["R_film"], r["195"]["R_total"], r["195"]["R_film"],
                 100 * (r["f_meas"] or 0), 100 * (r["f_film"] or 0), r["gate_continuous"]))
    if a.out:
        json.dump(out, open(a.out, "w"), ensure_ascii=False, indent=2)
        print("saved", a.out)

if __name__ == "__main__":
    main()
