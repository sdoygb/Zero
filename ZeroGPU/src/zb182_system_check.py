#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb182：集成系统码的接口——把各层定义式拼成一张红绿灯表.

读取 Zb174/176/179/180 的 JSON，按外部阈值（F）判每条约束。
阈值全是外部（F），本脚本只做"各层数是否自洽"的检查，不做优化。
输出：ZeroGPU/results/zb182_system_check.json
"""
import json

OUT = "ZeroGPU/results/zb182_system_check.json"

with open("_staging/fusion_challenges.json", encoding="utf-8") as f:
    fus = json.load(f)["machines"]
with open("ZeroGPU/results/zb176_mhd_window.json", encoding="utf-8") as f:
    mhd = json.load(f)
with open("ZeroGPU/results/zb179_neutron_wall.json", encoding="utf-8") as f:
    nw = json.load(f)
with open("ZeroGPU/results/zb180_dpa.json", encoding="utf-8") as f:
    dpa = json.load(f)

TH = dict(Q_min={"ITER": 10.0, "SPARC": 2.0, "DEMO": 30.0},
          n_over_nGW_max=1.0,
          wall_max=5.0,
          tritium_max=20.0,   # 全球民用库存约 20 kg（示意上限）
          dpa_max=50.0)        # 材料实验窗口（示意）

res = {}
for name in ("ITER", "SPARC", "DEMO"):
    q = fus[name]["Q"]
    row = {
        "Q": q,
        "Q_ok": q >= TH["Q_min"][name],
        "n_over_nGW": mhd[name]["n_over_nGW"],
        "density_ok": mhd[name]["n_over_nGW"] < TH["n_over_nGW_max"],
        "wall_load_MWm2": nw[name]["wall_load_MWm2"],
        "wall_ok": nw[name]["wall_load_MWm2"] < TH["wall_max"],
        "tritium_kg_yr": nw[name]["tritium_duty_kg_yr"],
        "tritium_ok": nw[name]["tritium_duty_kg_yr"] < TH["tritium_max"],
    }
    dpa_key = "DEMO" if name == "DEMO" else "ITER"
    row["dpa"] = dpa[dpa_key]["dpa"] if name != "SPARC" else None
    row["dpa_ok"] = (dpa[dpa_key]["dpa"] < TH["dpa_max"]) if name != "SPARC" else None
    res[name] = row

print("=" * 78)
print("Zb182：系统账红绿灯（阈值全是外部 F）")
print(f"{'装置':6s} {'Q':>7s} {'n/nGW':>6s} {'壁负载':>7s} {'氚耗':>7s} {'dpa':>6s}  约束")
for name, r in res.items():
    flags = [r["Q_ok"], r["density_ok"], r["wall_ok"], r["tritium_ok"]]
    if r["dpa_ok"] is not None:
        flags.append(r["dpa_ok"])
    txt = "".join("✓" if f else "✗" for f in flags)
    dpa_s = f"{r['dpa']:.0f}" if r["dpa"] is not None else "—"
    print(f"{name:6s} {r['Q']:7.2f} {r['n_over_nGW']:6.2f} {r['wall_load_MWm2']:7.2f} "
          f"{r['tritium_kg_yr']:7.1f} {dpa_s:>6s}  {txt}")
print("=" * 78)
print("判据：Q≥目标、n/n_GW<1、壁负载<5 MW/m²、氚耗<20 kg/yr、dpa<50。")
print("判定：逐条可查；集成优化（成本、可用性、裕度）不在本表。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump({"thresholds": TH, "rows": res}, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
