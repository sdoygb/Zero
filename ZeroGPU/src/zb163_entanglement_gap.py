#!/usr/bin/env python3
"""Zb163 纠缠的来处：三条判据的数值核验。

口径：FAIL ＝ 本篇要报的判定（不是质量指标）。
  · 判据组 PASS：恒等式与数值（应为全过）。
  · 判定组 CANDIDATE：预期形态（间隙非零、零和相关无 CHSH 力）——本来就是「被报的判定」。

数值口径：Pauli 基；CHSH 用 Horodecki 判据 S_max = 2√(λ1+λ2)（Zb022 定理 5.1 用的同一条），
并用角度网格独立复算一次，防止公式与实现同错。
"""

import itertools
import json
import math
import os

import numpy as np

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = [SX, SY, SZ]

out = {"criteria": [], "verdicts": []}


def crit(name, ok, detail):
    out["criteria"].append({"name": name, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def verdict(name, detail):
    out["verdicts"].append({"name": name, "detail": detail})
    print(f"[判定] {name}: {detail}")


def kron(a, b):
    return np.kron(a, b)


def psi_minus():
    v = np.zeros(4, dtype=complex)
    v[1] = 1 / math.sqrt(2)
    v[2] = -1 / math.sqrt(2)
    return np.outer(v, v.conj())


def werner(p):
    return p * psi_minus() + (1 - p) * np.eye(4, dtype=complex) / 4


def horodecki_Smax(rho):
    """S_max = 2√(λ1+λ2)，T_ij = tr(ρ σ_i⊗σ_j)。"""
    T = np.zeros((3, 3))
    for i, j in itertools.product(range(3), repeat=2):
        T[i, j] = np.real(np.trace(rho @ kron(PAULI[i], PAULI[j])))
    ev = np.linalg.eigvalsh(T.T @ T)
    ev = np.sort(ev)[::-1]
    return 2 * math.sqrt(max(ev[0], 0) + max(ev[1], 0))


def chsh_by_angles(rho, angles):
    """在 x–z 平面取测量，S = tr(ρ (A1⊗(B1+B2) + A2⊗(B1-B2)))。"""
    a1, a2, b1, b2 = angles

    def m(th):
        return math.cos(th) * SZ + math.sin(th) * SX

    A1, A2, B1, B2 = m(a1), m(a2), m(b1), m(b2)
    op = kron(A1, B1 + B2) + kron(A2, B1 - B2)
    return float(np.real(np.trace(rho @ op)))


# ---------------------------------------------------------------- §1 两条界
sing = psi_minus()
S_sing = horodecki_Smax(sing)
# 标准角度独立复算：a=(0,π/2), b=(π/4,-π/4)
S_sing_ang = abs(chsh_by_angles(sing, (0.0, math.pi / 2, math.pi / 4, -math.pi / 4)))
crit("单态 CHSH = 2√2（两条独立算法）",
     abs(S_sing - 2 * math.sqrt(2)) < 1e-9 and abs(S_sing_ang - 2 * math.sqrt(2)) < 1e-9,
     f"Horodecki {S_sing:.10f}；角度复算 {S_sing_ang:.10f}；2√2 = {2*math.sqrt(2):.10f}")

# 乘积态：随机采样，最大 CHSH 不超过 2
rng = np.random.default_rng(20261208)
worst = -1e9
for _ in range(20000):
    v1 = rng.normal(size=2) + 1j * rng.normal(size=2)
    v2 = rng.normal(size=2) + 1j * rng.normal(size=2)
    v1 /= np.linalg.norm(v1)
    v2 /= np.linalg.norm(v2)
    rho = np.outer(np.kron(v1, v2), np.kron(v1, v2).conj())
    worst = max(worst, horodecki_Smax(rho))
crit("乘积态的 CHSH 上界 2（随机 2×10⁴）", worst <= 2 + 1e-9,
     f"随机最大 S = {worst:.8f} ≤ 2")

# ---------------------------------------------------------------- §2 扇区：标签是经典的
# (a) 电荷相关的经典态：ρ = (|00⟩⟨00| + |11⟩⟨11|)/2，总电荷恒为 0
rho_corr = np.zeros((4, 4), dtype=complex)
rho_corr[0, 0] = 0.5
rho_corr[3, 3] = 0.5
T_c = np.zeros((3, 3))
for i, j in itertools.product(range(3), repeat=2):
    T_c[i, j] = np.real(np.trace(rho_corr @ kron(PAULI[i], PAULI[j])))
S_corr = horodecki_Smax(rho_corr)
crit("经典电荷相关：S_max 恰为 2（量子超出 0）",
     abs(S_corr - 2.0) < 1e-9,
     f"T_zz = {T_c[2,2]:.1f}；S_max = {S_corr:.10f}；超出 = {S_corr-2:.1e}")
verdict("扇区标签不带量子力",
        f"ρ = (|00⟩⟨00|+|11⟩⟨11|)/2 的 S_max = {S_corr:.6f}，正好压在上界 2 上")

# (b) 同一扇区（总电荷 0）里的 Bell 态：纠缠不被扇区标签抹掉
phi_plus = np.zeros(4, dtype=complex)
phi_plus[0] = 1 / math.sqrt(2)
phi_plus[3] = 1 / math.sqrt(2)
rho_bell = np.outer(phi_plus, phi_plus.conj())
S_bell = horodecki_Smax(rho_bell)
crit("q=0 扇区内的 Bell 态仍给 2√2", abs(S_bell - 2 * math.sqrt(2)) < 1e-9,
     f"S_max = {S_bell:.10f}；（|00⟩ 与 |11⟩ 的总电荷都是 0）")

# 零和约束的余维：m=6、a=3 的割，双侧中性的态构成 H_Q 的余维 1 子空间
m, a = 6, 3
dim_HQ = m - 1
dim_neutral_both = (a - 1) + (m - a - 1)
crit("双侧中性是 H_Q 的余维 1 子空间",
     dim_HQ - dim_neutral_both == 1,
     f"dim H_Q = {dim_HQ}；双侧中性 = {dim_neutral_both}；余维 = {dim_HQ-dim_neutral_both}")

# ---------------------------------------------------------------- §3 Werner 带
ps = np.linspace(0.0, 1.0, 2001)
S_formula = np.array([horodecki_Smax(werner(p)) for p in ps])
crit("Werner 态 S_max = 2√2·p（逐点）",
     np.max(np.abs(S_formula - 2 * math.sqrt(2) * ps)) < 1e-9,
     f"max 偏差 = {np.max(np.abs(S_formula - 2*math.sqrt(2)*ps)):.2e}")

# 独立复算：在标准角度上直接算（不走 Horodecki 公式）
for p in (0.25, 0.6, 0.9):
    S_ang = abs(chsh_by_angles(werner(p), (0.0, math.pi / 2, math.pi / 4, -math.pi / 4)))
    S_hor = float(horodecki_Smax(werner(p)))
    crit(f"p={p} 的 CHSH：角度直算对上 Horodecki",
         abs(S_ang - S_hor) < 1e-9,
         f"角度 {S_ang:.6f}；Horodecki {S_hor:.6f}；2√2p = {2*math.sqrt(2)*p:.6f}")

p_ent = 1 / 3
p_bell = 1 / math.sqrt(2)
S_at_06 = float(horodecki_Smax(werner(0.6)))
crit("p=3/5 落在带内（纠缠、不违反 CHSH）",
     S_at_06 > 2 * 0.0 and S_at_06 < 2 and 0.6 > p_ent,
     f"p=0.6 > 1/3 ⟹ 纠缠；S = {S_at_06:.7f} < 2 ⟹ 不违反；6√2/5 = {6*math.sqrt(2)/5:.7f}")

gap_p = p_bell - p_ent
S_gap = 2 * math.sqrt(2) - 2
verdict("Werner 带的宽度",
        f"p ∈ (1/3, 1/√2] 宽 {gap_p:.4f}；对应 S 从 2 到 2√2 的间隙 {S_gap:.4f}")

# ---------------------------------------------------------------- 汇总
n_pass = sum(1 for c in out["criteria"] if c["pass"])
n_fail = len(out["criteria"]) - n_pass
out["constants"] = {
    "S_singlet": S_sing,
    "S_singlet_angles": S_sing_ang,
    "p_ent_threshold": p_ent,
    "p_bell_threshold": p_bell,
    "gap_p": gap_p,
    "S_at_p_0.6": S_at_06,
    "dim_HQ": dim_HQ,
    "dim_neutral_both": dim_neutral_both,
}
out["summary"] = {"criteria_pass": n_pass, "criteria_total": len(out["criteria"]),
                  "verdicts": len(out["verdicts"])}
print(f"\n判据组：PASS {n_pass} / {len(out['criteria'])}；FAIL {n_fail}")
print(f"判定组：{len(out['verdicts'])} 条（预期形态不成立＝本篇要报的判定）")

dst = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "results", "zb163_entanglement_gap.json")
os.makedirs(os.path.dirname(dst), exist_ok=True)
with open(dst, "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print(f"写出 {dst}")
raise SystemExit(0 if n_fail == 0 else 1)
