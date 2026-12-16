#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb178：α 粒子慢化的临界能量（外部公式 F）.

E_c = 14.8 T_e (A_i/A_alpha)^(2/3) (Z_alpha^2/Z_i^2)^(2/3)  [keV]
D-T：A_i=2.5、Z_i=1、A_alpha=4、Z_alpha=2；
alpha 初始能量 3.52 MeV（Zb065 的 D-T 分解）。
输出：ZeroGPU/results/zb178_alpha_slowing.json
"""
import json

OUT = "ZeroGPU/results/zb178_alpha_slowing.json"

E_alpha = 3.52e3  # keV
machines = {
    "ITER": dict(Te=8.8),
    "SPARC": dict(Te=10.0),
    "DEMO": dict(Te=12.0),
}
Ai, Zi, Aa, Za = 2.5, 1.0, 4.0, 2.0
factor = (Ai / Aa) ** (2.0 / 3.0) * (Za ** 2 / Zi ** 2) ** (2.0 / 3.0)

res = {"factor": factor, "machines": {}}
for name, m in machines.items():
    Ec = 14.8 * m["Te"] * factor
    res["machines"][name] = dict(Te_keV=m["Te"], Ec_keV=Ec, ratio=E_alpha / Ec)

print("=" * 60)
print("Zb178：α 慢化的临界能量（D-T 因子 = %.2f）" % factor)
for name, m in res["machines"].items():
    print(f"  {name:6s} T_e={m['Te_keV']:4.1f} keV  E_c={m['Ec_keV']:6.1f} keV  "
          f"E_alpha/E_c={m['ratio']:5.1f}")
print("=" * 60)
print("读法：E_alpha=3.52 MeV ≫ E_c，α 先在电子侧慢化；E_c 以下转入离子侧。")
print("公式与系数是 F；库内无快离子输运。")

with open(OUT, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
