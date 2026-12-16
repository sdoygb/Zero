#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd130_summary.py — 8 个缺口的闭合状态汇总（本会话第 1–19 轮的判定）。"""
import json, os

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd130_summary.json")
status = {
 "①g2": {"state": "部分", "evidence": "λ 的 81% 由 N(0)、ω_log 解释（zd114/116）；D/t 残差 0.007（zd115）"},
 "②S_A": {"state": "部分", "evidence": "精确 ED 离散谱（zd117/118/119）；∫S=⟨A²⟩ Lean 已证"},
 "③n,m": {"state": "部分", "evidence": "n 有（zd120，3.72e29）；m* 重言式/无解（zd120）"},
 "④谱形": {"state": "闭合", "evidence": "74 对二维表（zd123）；1-b·exp(-c/r) R²=0.763（zd124）"},
 "⑤多带": {"state": "部分", "evidence": "Nb 双带/单带 1.47×（zd125），vs 实测 3.5×"},
 "⑥ρ0,ee": {"state": "未闭合", "evidence": "ρ0 与 T² 系数均为 C（不跑脚本）"},
 "⑦Δ(T)": {"state": "闭合", "evidence": "BCS 3.542（zd127）；Marsiglio 3.53–5.38（zd128）"},
 "⑧A": {"state": "闭合", "evidence": "A 为 I；J vs n0 的 ∫S 0.829 vs 0.138（zd129）"},
}
n_closed = sum(1 for v in status.values() if v["state"] == "闭合")
out = {"meta": {"closed": n_closed, "partial": sum(1 for v in status.values() if v["state"] == "部分"),
                "open": sum(1 for v in status.values() if v["state"] == "未闭合"), "total": 8},
       "gaps": status}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
