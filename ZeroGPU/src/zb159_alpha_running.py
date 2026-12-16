#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zb159_alpha_running.py —— Zb159 的数值核验。
口径：本篇是判定篇，没有要报的否定判定；脚本只给「跑动的量级」与「Zero 的常数」对照。
"""
import json, math, pathlib, sys
RESULT = pathlib.Path(__file__).resolve().parent.parent / "results" / "zb159_alpha_running.json"
PASS = []
def check(name, cond, detail=""):
    PASS.append((name, bool(cond), detail)); print(f"[{'PASS' if cond else 'FAIL'}] {name}  {detail}")

print("="*72)
print("组 1｜QED 的一圈跑动 vs Zero 的常数")
alpha0 = 1/137.03599914
me = 0.51099895e-3      # GeV
mz = 91.1876            # GeV
lnq = math.log((mz/me)**2)
alpha_mz_lepton = alpha0/(1 - alpha0/(3*math.pi)*lnq)
inv_lepton = 1/alpha_mz_lepton
check("ln(M_Z/m_e)² ≈ 24.2", abs(lnq-24.2) < 0.2, f"{lnq:.3f}")
check("一圈轻子跑动给 α⁻¹(M_Z) ≈ 134.5", abs(inv_lepton-134.5) < 1.0, f"{inv_lepton:.2f}")
check("Zero 的常数 α⁻¹ = 137.036", abs(1/alpha0-137.03599914) < 1e-6, f"{1/alpha0:.6f}")
rel = (1/alpha0 - inv_lepton)/(1/alpha0)
check("Zero 常数与跑动值差 ≈1.9%", abs(rel-0.0186) < 0.004, f"{rel*100:.2f}%")

print("="*72)
print("组 2｜库内替代物的「跑动」对象")
# 屏蔽长度随密度变（Zc062 的 κ² = 4π e² D(ε_F)），不是随能标
def kappa(n):   # 原子单位，D(εF)=3n/(2εF), εF=(3π²n)^{2/3}/2
    epsF = (3*math.pi**2*n)**(2/3)/2
    D = 3*n/(2*epsF)
    return math.sqrt(4*math.pi*D)
for n in (1e-4, 1e-3, 1e-2):
    print(f"  n={n:g}  κ={kappa(n):.4f}  1/κ={1/kappa(n):.4f}")
check("κ 随 n 变（密度依赖，不是能标依赖）", kappa(1e-2)/kappa(1e-4) > 2,
      f"比值 {kappa(1e-2)/kappa(1e-4):.2f}")

out = {"alpha_inv_zero": 1/alpha0, "alpha_inv_mz_lepton": inv_lepton,
       "rel_diff": rel, "kappa_ratio": kappa(1e-2)/kappa(1e-4),
       "checks": [{"name": n, "pass": p, "detail": d} for n, p, d in PASS],
       "n_fail": sum(1 for _, p, _ in PASS if not p)}
RESULT.parent.mkdir(parents=True, exist_ok=True)
RESULT.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
print("="*72); print(f"合计 {len(PASS)} 项：PASS {len(PASS)-out['n_fail']} / FAIL {out['n_fail']}")
print(f"→ 写出 {RESULT}")
sys.exit(0 if out["n_fail"]==0 else 1)
