#!/usr/bin/env python3
"""Zb293 · 标量扇区的源映射与张量耦合核验（条件推导篇）。

FAIL == 本篇要报告的判定（条件边界），不是工具错误。
判据组：
  S1  最小标量应力张量的散度 = (□φ)∂φ（现场守恒）
  S2  φ=ax 给出非零、无迹、无散的空间应力；TT 投影非零
  S3  TT 投影算符：幂等、无迹、横向
  E1  线性化 Einstein 张量在 TT 规范下 G_ij = 1/2(∂t²-∇²)h_ij
  E2  带源方程 (∂t²-∇²)h^TT_ij = 16πG T^TT_ij 的系数
"""
import json
from pathlib import Path

import numpy as np
import sympy as sp

out = {}
ok = True


def check(name, cond, value):
    global ok
    out[name] = {"pass": bool(cond), "value": value}
    if not cond:
        ok = False
    print(("PASS " if cond else "FAIL ") + name, value)


# ---------- S1: divergence of minimal scalar stress ----------
t, x, y, z = sp.symbols("t x y z")
phi = sp.Function("phi")(t, x, y, z)
coords = [t, x, y, z]
eta = [-1, 1, 1, 1]
dsq = sum(eta[i] * sp.diff(phi, coords[i]) ** 2 for i in range(4))
T = [[sp.diff(phi, coords[a]) * sp.diff(phi, coords[b])
      - (sp.Rational(1, 2) * eta[a] if a == b else 0) * dsq
      for b in range(4)] for a in range(4)]
kg = sum(eta[a] * sp.diff(phi, coords[a], 2) for a in range(4))
div = [sp.simplify(sum(eta[a] * sp.diff(T[a][b], coords[a]) for a in range(4))
                   - sp.diff(phi, coords[b]) * kg) for b in range(4)]
check("S1_stress_divergence", all(d == 0 for d in div),
      {"div_minus_KG_phi": [str(d) for d in div]})

# ---------- S2: phi = a*x source ----------
amp = sp.symbols("amp", positive=True)
ph = amp * x
dd = [sp.diff(ph, c) for c in coords]
dsq0 = sum(eta[i] * dd[i] ** 2 for i in range(4))
Tm = np.array([[(float((sp.diff(ph, coords[ai]) * sp.diff(ph, coords[bi])
                         - (sp.Rational(1, 2) * eta[ai] if ai == bi else 0) * dsq0)
                        .subs(amp, 1)))
               for bi in range(4)] for ai in range(4)], float)
tij = Tm[1:, 1:]
# propagation along z: projector P = diag(1,1,0)
P = np.diag([1.0, 1.0, 0.0])
tP = P @ tij @ P
tt = tP - 0.5 * np.trace(tP) * P
Py = np.diag([1.0, 0.0, 1.0])
Px = np.diag([0.0, 1.0, 1.0])
tPy = Py @ tij @ Py
tty = tPy - 0.5 * np.trace(tPy) * Py
tPx = Px @ tij @ Px
ttx = tPx - 0.5 * np.trace(tPx) * Px
check("S2_ax_source_TT",
      np.allclose(tt, np.diag([0.5, -0.5, 0.0])) and np.max(np.abs(tt)) > 0
      and np.allclose(tty, np.diag([0.5, 0.0, -0.5])) and np.allclose(ttx, 0),
      {"Tij": tij.tolist(), "Tij_TT_kz": tt.tolist(),
       "Tij_TT_ky": tty.tolist(), "Tij_TT_kx": ttx.tolist(),
       "T_00": float(Tm[0, 0])})


# ---------- S4: oscillating standing plane-wave scalar source ----------
kk = sp.symbols("k", positive=True)
phw = x * sp.cos(kk * z - kk * t)
dsw = [sp.diff(phw, c) for c in coords]
kgw = sp.simplify(sum(eta[i] * sp.diff(phw, coords[i], 2) for i in range(4)))
dsqw = sum(eta[i] * dsw[i] ** 2 for i in range(4))
Tw = sp.Matrix(4, 4, lambda i, j: sp.diff(phw, coords[i]) * sp.diff(phw, coords[j])
               - (sp.Rational(1, 2) * eta[i] if i == j else 0) * dsqw)
Tijw = Tw[1:, 1:]
Pw = sp.diag(1, 1, 0)
tPw = Pw * Tijw * Pw
TTw = (tPw - sp.Rational(1, 2) * sp.trace(tPw) * Pw).applyfunc(sp.simplify)
expected_TT = sp.diag(sp.Rational(1, 2) * sp.cos(kk * z - kk * t) ** 2,
                      -sp.Rational(1, 2) * sp.cos(kk * z - kk * t) ** 2, 0)
check("S4_wave_source_TT",
      kgw == 0 and sp.simplify(TTw - expected_TT) == sp.zeros(3, 3)
      and sp.simplify(sp.diff(expected_TT[0, 0], t)) != 0,
      {"KG": str(kgw), "Tij_TT_x": str(sp.factor(TTw[0, 0])),
       "time_dependent": True})

# ---------- S3: TT projector ----------
k = np.array([0.0, 0.0, 1.0])
Pk = np.eye(3) - np.outer(k, k)


def proj(M):
    p = Pk @ M @ Pk
    return p - 0.5 * np.trace(p) * Pk


rng = np.random.default_rng(293)
Ms = [rng.normal(size=(3, 3)) for _ in range(5)]
Ms = [0.5 * (m + m.T) for m in Ms]
idem = all(np.allclose(proj(proj(m)), proj(m)) for m in Ms)
trfree = all(abs(np.trace(proj(m))) < 1e-12 for m in Ms)
trans = all(np.allclose(proj(m) @ k, 0, atol=1e-12) for m in Ms)
check("S3_TT_projector", idem and trfree and trans,
      {"idempotent": idem, "traceless": trfree, "transverse": trans})

# ---------- E1: linearized Einstein in TT gauge ----------
# g = diag(-1, 1+eps*A(t,z), 1-eps*A(t,z), 1)
eps = sp.symbols("eps")
A = sp.Function("A")(t, z)
g = sp.Matrix([[-1, 0, 0, 0],
               [0, 1 + eps * A, 0, 0],
               [0, 0, 1 - eps * A, 0],
               [0, 0, 0, 1]])
cc = [t, x, y, z]
n = 4
Ginv = g.inv()
Gam = [[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)]
for al in range(n):
    for be in range(n):
        for ga in range(n):
            val = 0
            for de in range(n):
                val += Ginv[al, de] * (sp.diff(g[de, be], cc[ga]) +
                                       sp.diff(g[de, ga], cc[be]) -
                                       sp.diff(g[be, ga], cc[de]))
            Gam[al][be][ga] = sp.simplify(val / 2)
Ric = sp.zeros(n)
for al in range(n):
    for be in range(n):
        val = 0
        for ga in range(n):
            val += sp.diff(Gam[ga][al][be], cc[ga]) - sp.diff(Gam[ga][al][ga], cc[be])
            for de in range(n):
                val += Gam[ga][al][be] * Gam[de][ga][de] - Gam[de][al][ga] * Gam[ga][be][de]
        Ric[al, be] = val
G1 = [[sp.simplify(sp.diff(Ric[i, j], eps).subs(eps, 0)) for j in range(n)] for i in range(n)]
wave = sp.simplify(sp.Rational(1, 2) * (sp.diff(A, t, 2) - sp.diff(A, z, 2)))
check("E1_linearized_TT_equation",
      all(sp.simplify(G1[i][j]) == 0 for i in range(4) for j in range(4)
          if (i, j) not in [(1, 1), (2, 2)]) and
      sp.simplify(G1[1][1] - wave) == 0 and sp.simplify(G1[2][2] + wave) == 0,
      {"G_xx": str(G1[1][1]), "wave_operator": "(1/2)(d_t^2-d_z^2)A"})

# ---------- E2: source coefficient ----------
Gconst, rho = sp.symbols("G rho", positive=True)
# G_ij = 8 pi G T_ij  and G_ij = 1/2 (box_op) h_ij  ->  box_op h_ij = 16 pi G T_ij
coef = sp.solve(sp.Rational(1, 2) * sp.Symbol("W") - 8 * sp.pi * Gconst * rho,
                sp.Symbol("W"))[0]
check("E2_source_coefficient", sp.simplify(coef - 16 * sp.pi * Gconst * rho) == 0,
      {"W_equals": str(coef)})

out["all_pass"] = ok
outdir = Path(__file__).resolve().parents[1] / "results"
outdir.mkdir(parents=True, exist_ok=True)
with open(outdir / "zb293_source_tt.json", "w") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print("PASS" if ok else "FAIL")
raise SystemExit(0 if ok else 1)
