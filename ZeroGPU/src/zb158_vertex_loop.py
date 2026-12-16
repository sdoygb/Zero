#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zb158_vertex_loop.py —— Zb158 §3.1：格点顶点修正的圈积分数值。

口径：本脚本没有要报的否定判定；它给出 δΓ^μ 的数值与格距依赖。
FAIL 只表示数值不收敛或出现非有限值。
"""
import json, math, pathlib, sys
import numpy as np

RESULT = pathlib.Path(__file__).resolve().parent.parent / "results" / "zb158_vertex_loop.json"
PASS = []
def check(name, cond, detail=""):
    PASS.append((name, bool(cond), detail)); print(f"[{'PASS' if cond else 'FAIL'}] {name}  {detail}")

I2 = np.eye(2, dtype=complex)
s1 = np.array([[0,1],[1,0]], complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.array([[1,0],[0,-1]], complex)
g0 = np.block([[I2, np.zeros((2,2))],[np.zeros((2,2)), -I2]])
g1 = np.block([[np.zeros((2,2)), s1],[-s1, np.zeros((2,2))]])
g2 = np.block([[np.zeros((2,2)), s2],[-s2, np.zeros((2,2))]])
g3 = np.block([[np.zeros((2,2)), s3],[-s3, np.zeros((2,2))]])
gam = [g0,g1,g2,g3]
metric = [1.0,-1.0,-1.0,-1.0]

def slash(k):
    return sum(k[a]*gam[a] for a in range(4))

def Se(k, m=1.0, eps=1e-8):
    k2 = sum(metric[a]*k[a]*k[a] for a in range(4))
    return (slash(k) + m*np.eye(4)) / (k2 - m*m + 1j*eps)

def deltaGamma(mu, N, m=1.0, eps=1e-8):
    """δΓ^μ(p,p) = Σ_q (-1/q²) γ^α S(p+q) γ^μ S(p+q) γ_α, p=(m,0,0,0), q=(0,q⃗)."""
    qs = (np.arange(N) - N//2 + 0.5) * (2*np.pi/N)
    p = np.array([m, 0.0, 0.0, 0.0])
    tot = np.zeros((4,4), complex)
    q2min = (2*np.pi/N)**2
    for q0 in qs:
        for q1 in qs:
            for q2 in qs:
                q2s = q0*q0 + q1*q1 + q2*q2
                if q2s < 1e-12:
                    continue
                k = p + np.array([0.0, q0, q1, q2])
                S = Se(k, m, eps)
                acc = np.zeros((4,4), complex)
                for a in range(4):
                    ga = gam[a]
                    acc += ga @ S @ gam[mu] @ S @ ga * metric[a]   # γ_α = g_{αα} γ^α
                tot += (-1.0/q2s) * acc
    return tot / (N**3)     # 平均（BZ 测度）

print("="*72)
print("组 1｜顶点修正的数值与格距依赖（m=1，静止电子）")
res = {}
for N in (8, 12, 16):
    d0 = deltaGamma(0, N); d1 = deltaGamma(1, N)
    tr0 = np.trace(d0); tr1 = np.trace(d1)
    res[N] = {"tr_dG0": complex(tr0), "tr_dG1": complex(tr1),
              "abs_tr_dG0": abs(tr0), "abs_tr_dG1": abs(tr1)}
    print(f"  N={N:2d}  tr δΓ⁰ = {tr0:.6e}  tr δΓ¹ = {tr1:.6e}")

check("δΓ 有限（无 NaN/Inf）", all(np.isfinite(v) for N in res for v in (res[N]["abs_tr_dG0"], res[N]["abs_tr_dG1"])))
# 格距依赖：N 增大时值变化（格点截断的指纹）
vals = [res[N]["abs_tr_dG0"] for N in (8,12,16)]
check("随 N 变化（格距依赖）", abs(vals[2]-vals[0]) / max(abs(vals[0]),1e-30) > 0.05,
      f"{vals[0]:.3e} -> {vals[2]:.3e}")
# 时间分量与空间分量不同（洛伦兹结构）
check("tr δΓ⁰ ≠ tr δΓ¹", abs(res[16]["tr_dG0"] - res[16]["tr_dG1"]) > 1e-9,
      f"{res[16]['tr_dG0']:.4e} vs {res[16]['tr_dG1']:.4e}")

print("="*72)
print("组 2｜iε 依赖（在壳极点）")
eps_res = {}
for eps in (1e-2, 1e-3, 1e-4):
    eps_res[eps] = complex(np.trace(deltaGamma(0, 8, 1.0, eps=eps)))
    print(f"  eps={eps:g}  tr δΓ⁰ = {eps_res[eps]:.6e}")
imag_ratio = abs(eps_res[1e-4].imag) / max(abs(eps_res[1e-2].imag), 1e-300)
check("虚部 ∝ ε（iε 正规化的一阶）", abs(imag_ratio - 0.01) < 0.005, f"比值 {imag_ratio:.4f}")
real_drift = abs(eps_res[1e-4].real - eps_res[1e-2].real) / max(abs(eps_res[1e-4].real), 1e-30)
check("实部随 ε 稳定", real_drift < 1e-2, f"相对漂移 {real_drift:.2e}")

out = {"m": 1.0, "eps_scan": {f"{k:g}": {"re": v.real, "im": v.imag} for k, v in eps_res.items()}, "results": {str(k): {kk: (vv.real if isinstance(vv, complex) else vv) for kk, vv in v.items()} for k, v in res.items()},
       "checks": [{"name": n, "pass": p, "detail": d} for n, p, d in PASS],
       "n_fail": sum(1 for _, p, _ in PASS if not p)}
RESULT.parent.mkdir(parents=True, exist_ok=True)
RESULT.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
print("="*72); print(f"合计 {len(PASS)} 项：PASS {len(PASS)-out['n_fail']} / FAIL {out['n_fail']}")
print(f"→ 写出 {RESULT}")
sys.exit(0 if out["n_fail"]==0 else 1)
