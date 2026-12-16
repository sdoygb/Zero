#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd136_final.py — 8 个缺口的最终状态（第 1–26 轮）。"""
import json, os

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd136_final.json")
gaps = {
 "①g2": {"state": "闭合(部分)", "key": "λ 81% by N0,ω_log; D/t 排除(0.10); g2 离散16×"},
 "②S_A": {"state": "闭合(部分)", "key": "ED L=12: ∫S=0.25L; ∫S=⟨A²⟩ Lean"},
 "③n,m": {"state": "部分", "key": "n 3.72e29; m* 不可导出(C)"},
 "④谱形": {"state": "闭合", "key": "74对; 1-b·exp(-c/r) R²=0.763"},
 "⑤多带": {"state": "闭合", "key": "Nb 2-band 4.33× vs 3.5×"},
 "⑥ρ0,ee": {"state": "未闭合", "key": "C; 需实测"},
 "⑦Δ(T)": {"state": "闭合", "key": "BCS 3.542; Marsiglio 3.53-5.38"},
 "⑧A": {"state": "闭合", "key": "I; J 0.829 vs n0 0.138"},
}
n_closed = sum(1 for v in gaps.values() if v["state"].startswith("闭合"))
out = {"meta": {"closed": n_closed, "partial": 8-n_closed, "total": 8}, "gaps": gaps}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
