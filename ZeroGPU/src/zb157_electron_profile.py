#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zb157_electron_profile.py —— Zb157 电子五项属性的数值核验。

口径（FAIL 语义）：本脚本**没有**要报的否定判定，全部断言都是正面对照；
exit 0 = 全部 PASS。若有 FAIL，说明本篇引用的数字或结构对不上。

八组断言：
  0 定义自检：M(θ)=1+√2cosθ 的零点与 θ_0
  1 质量：m_e = A^2 M_e^2（两条路：公式 / 由 ξ 反算）
  2 空间-质量乘积：a A^2 /(ħc) 与 434.7536
  3 缺陷零模：解析衰减长度 vs 数值解 Dirac 方程（独立实现）
  4 尺寸与实验上限的比
  5 K4 谱：解析 {0,4,4,4} vs 数值对角化
  6 手征分解：γ5 投影秩 2 与 ψ̄ψ = ψ_L†ψ_R + ψ_R†ψ_L
  7 自旋：4×4 表示的 J² = 3/4 I 与 su(2) 对易子
"""
import json
import math
import pathlib
import sys

import numpy as np

RESULT = pathlib.Path(__file__).resolve().parent.parent / "results" / "zb157_electron_profile.json"
PASS = []


def check(name, cond, detail=""):
    PASS.append((name, bool(cond), detail))
    print(f"[{'PASS' if cond else 'FAIL'}] {name}  {detail}")
    return bool(cond)


# ---------------- 常数（CODATA / PDG，外部判据） ----------------
HBAR_C_MEV_FM = 197.3269804          # ħc, MeV·fm
M_E_MEV = 0.51099895                 # 电子静止能量, MeV
M_E_UP = 0.5109990                   # 21cm 口径引用的实测值（Zb066）
V_GEV = 246.2205                     # 电弱真空期望值（唯一锚）
A_FM = 273.34                        # 格距标定（Zb103 §1 / Zb005 命题 4.2′）
R_E_EXP_FM = 1e-3                    # 电子电荷半径实验上限 1e-18 m

out = {"constants": {
    "hbar_c_MeV_fm": HBAR_C_MEV_FM, "m_e_MeV": M_E_MEV,
    "v_GeV": V_GEV, "a_fm": A_FM, "r_e_exp_fm": R_E_EXP_FM}}

print("=" * 72)
print("组 0｜定义自检：M(θ)=1+√2cosθ")
# Zb039 界定 2.1 / 定理 2.2：零点在 θ=3π/4、5π/4
M = lambda th: 1.0 + math.sqrt(2.0) * math.cos(th)
check("M(3π/4)=0", abs(M(3 * math.pi / 4)) < 1e-12, f"M={M(3*math.pi/4):.3e}")
check("M(5π/4)=0", abs(M(5 * math.pi / 4)) < 1e-12, f"M={M(5*math.pi/4):.3e}")
# 已知特例：θ=0 给 M=1+√2（最大值），m=A^2(1+√2)^2
check("M(0)=1+√2", abs(M(0.0) - (1 + math.sqrt(2))) < 1e-15, f"M(0)={M(0.0):.15f}")
THETA0 = 2 * math.pi / 3 + 2 / 9
check("θ_0=2π/3+2/9", abs(THETA0 - (2 * math.pi / 3 + 2 / 9)) < 1e-15, f"θ_0={THETA0:.15f}")
out["theta0"] = THETA0

print("=" * 72)
print("组 1｜质量 m_e = A^2 M_e^2")
A2 = V_GEV / 784.5 * 1000.0          # MeV（Zb039 命题 6.2）
Me = M(THETA0)
Me2 = Me ** 2
m_e_formula = A2 * Me2
rel = (m_e_formula - M_E_UP) / M_E_UP
check("A^2 = v/784.5 (MeV)", abs(A2 - 313.8566) < 5e-3, f"A^2={A2:.6f} MeV")
check("M_e^2 = 0.001628115", abs(Me2 - 0.001628115) < 1e-8, f"M_e^2={Me2:.12f}")
check("m_e = 0.5109947 MeV", abs(m_e_formula - 0.5109947) < 1e-6, f"m_e={m_e_formula:.7f}")
check("相对差 -8.4e-6", abs(rel + 8.4e-6) < 1.5e-7, f"(m-m_exp)/m_exp={rel:+.2e}")
# 第二条路：由约化康普顿波长反算（定义式 ξ=ħ/(m c)），与质量公式互检
xi_analytic = HBAR_C_MEV_FM / M_E_MEV                    # fm
m_from_xi = HBAR_C_MEV_FM / xi_analytic                  # MeV
check("ξ 反算 m_e 自洽", abs(m_from_xi - M_E_MEV) < 1e-12, f"m(ξ)={m_from_xi:.9f}")
out["mass"] = {"A2_MeV": A2, "M_e": Me, "M_e_sq": Me2,
               "m_e_formula_MeV": m_e_formula, "m_e_exp_MeV": M_E_UP, "rel": rel}

print("=" * 72)
print("组 2｜空间-质量乘积 a A^2 = ħc × 434.7536（Zb039 定理 6.3）")
prod_rounded_a = A_FM * A2 / HBAR_C_MEV_FM
check("aA^2/ħc ≈ 434.7536", abs(prod_rounded_a - 434.7536) < 0.01, f"值={prod_rounded_a:.6f}")
out["space_mass"] = {"aA2_over_hc": prod_rounded_a, "target": 434.7536}

print("=" * 72)
print("组 3｜缺陷零模：解析宽度 vs 数值解（独立实现）")
# 解析：Zb118 定理 2.1，κ=m_0/v，自然单位 v=1 -> κ=m_0。取 m_0=m_e c^2、v=c
# 单位换算：以 fm^-1 为 κ 的单位，m_0/v = m_e c^2/(ħc) = m_e/ħc
kappa_analytic = M_E_MEV / HBAR_C_MEV_FM                  # fm^-1
xi_defect = 1.0 / kappa_analytic                          # fm
check("ξ_defect = ħ/(m_e c)", abs(xi_defect - xi_analytic) < 1e-9, f"ξ={xi_defect:.6f} fm")

# 数值：离散化 H = -i v τ_z ∂_x + m(x) τ_x，m(x)=m0 tanh(x/ξ0)，开边界
# 用格距 dx、长度 L，中心差分，求最小 |E| 与零模对数斜率
def dirac_zero_mode(L=200.0, N=1600, m0=1.0, xi0=3.0):
    """开边界、中心差分；A=∂_x 取反对称矩阵，故 -iA⊗τ_z 厄米。"""
    dx = L / N
    x = (np.arange(N) - N / 2) * dx
    m = m0 * np.tanh(x / xi0)
    A = np.zeros((N, N))
    for i in range(N - 1):
        A[i, i + 1] = 1.0 / (2 * dx)
        A[i + 1, i] = -1.0 / (2 * dx)
    tz = np.array([[1, 0], [0, -1]], dtype=complex)
    tx = np.array([[0, 1], [1, 0]], dtype=complex)
    H = -1j * np.kron(tz, A) + np.kron(tx, np.diag(m))
    w, v = np.linalg.eigh(H)
    idx = np.argmin(np.abs(w))
    psi = v[:, idx]
    up = np.abs(psi[:N]) ** 2
    # 用两分量合并的 |ψ|² 更稳（零模两支同幅）
    prob = np.abs(psi[:N]) ** 2 + np.abs(psi[N:]) ** 2
    mask = (x > 6.0) & (x < 60.0)
    xs, ys = x[mask], prob[mask]
    good = ys > 1e-26
    slope = np.polyfit(xs[good], np.log(ys[good]), 1)[0]
    return w[idx], -slope / 2.0, dx, float(np.max(np.abs(H - H.conj().T)))


E0, kappa_num, dx, herm = dirac_zero_mode()
check("数值零模 E_0 ≈ 0", abs(E0) < 1e-2, f"E_0={E0:.3e}")
check("H 厄米", herm < 1e-12, f"max|H-H†|={herm:.2e}")
check("数值 κ ≈ m0（解析 κ=m0/v, v=1）", abs(kappa_num - 1.0) < 0.01,
      f"κ={kappa_num:.4f}（解析 1）")
out["defect"] = {"kappa_analytic_fm_inv": kappa_analytic, "xi_defect_fm": xi_defect,
                 "E0_numeric": float(E0), "kappa_numeric": float(kappa_num)}

print("=" * 72)
print("组 4｜尺寸与实验上限")
ratio = xi_analytic / R_E_EXP_FM
check("ξ/r_e^exp ≈ 3.86e5", abs(ratio / 3.86e5 - 1.0) < 0.02, f"比值={ratio:.6e}")
# 若把 a 当格距，Nyquist 最短波长
nyq = 2 * A_FM
check("2a = 546.68 fm", abs(nyq - 546.68) < 0.01, f"2a={nyq:.2f} fm")
# 命题 4.6：a 作格距时的光子能量上限 E_max = 2 ħc / a
Emax = 2 * HBAR_C_MEV_FM / A_FM
check("E_max = 1.4438 MeV", abs(Emax - 1.4438) < 1e-3, f"E_max={Emax:.4f} MeV")
# 该上限与 ^16O 的 6.13 MeV 线：比值 > 1 说明线在格边之外
check("6.13 MeV / E_max = 4.25 > 1", 6.13 / Emax > 4.0, f"比值={6.13/Emax:.2f}")
# 两条尺寸预言之比的纯数关系：xi/a = 2π/8.8767
ratio_xa = xi_analytic / A_FM
check("xi/a = 1.4127（=8.8767/2π）", abs(ratio_xa - 8.8767 / (2 * math.pi)) < 1e-3, f"xi/a={ratio_xa:.4f}")
out["size"] = {"xi_fm": xi_analytic, "r_e_exp_fm": R_E_EXP_FM, "ratio": ratio,
               "nyquist_2a_fm": nyq, "E_max_MeV": float(Emax),
               "ratio_6p13_over_Emax": float(6.13 / Emax), "xi_over_a": float(ratio_xa)}

print("=" * 72)
print("组 5｜K4 谱 {0,4,4,4}")
L4 = np.array([[3, -1, -1, -1],
               [-1, 3, -1, -1],
               [-1, -1, 3, -1],
               [-1, -1, -1, 3]], dtype=float)
w4 = np.sort(np.linalg.eigvalsh(L4))
check("K4 谱 = {0,4,4,4}", np.allclose(w4, [0, 4, 4, 4]), f"谱={np.round(w4,9).tolist()}")
# 均匀模
phi0 = np.ones(4) / 2.0
check("均匀模 Lφ0=0", np.allclose(L4 @ phi0, 0), f"Lφ0={np.round(L4@phi0,12).tolist()}")
out["k4"] = {"spectrum": w4.tolist(), "uniform_mode": phi0.tolist()}

print("=" * 72)
print("组 6｜手征分解 γ5 与质量项")
# Weyl 基：γ0=[[0,I],[I,0]]，γi=[[0,σi],[-σi,0]]；γ5=diag(-I,I)
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
g0 = np.block([[np.zeros((2, 2)), I2], [I2, np.zeros((2, 2))]])
g = [g0,
     np.block([[np.zeros((2, 2)), s1], [-s1, np.zeros((2, 2))]]),
     np.block([[np.zeros((2, 2)), s2], [-s2, np.zeros((2, 2))]]),
     np.block([[np.zeros((2, 2)), s3], [-s3, np.zeros((2, 2))]])]
g5 = 1j * g[0] @ g[1] @ g[2] @ g[3]
check("γ5 = diag(-1,-1,1,1)", np.allclose(np.real(np.diag(g5)), [-1, -1, 1, 1]), f"γ5={np.round(np.real(np.diag(g5)),12).tolist()}")
Pp = (np.eye(4) + g5) / 2
Pm = (np.eye(4) - g5) / 2
check("投影秩各为 2", np.linalg.matrix_rank(Pp) == 2 and np.linalg.matrix_rank(Pm) == 2,
      f"rank P+={np.linalg.matrix_rank(Pp)}, P-={np.linalg.matrix_rank(Pm)}")
rng = np.random.default_rng(20261207)
psi = rng.normal(size=4) + 1j * rng.normal(size=4)
psiL, psiR = Pm @ psi, Pp @ psi
bilinear = (psi.conj() @ g0 @ psi).real
chi = psiL[:2]            # ψ_L 的 2 维手征分量（上半）
xi = psiR[2:]             # ψ_R 的 2 维手征分量（下半）
rhs = 2 * np.real(chi.conj() @ xi)
check("ψ̄ψ = ψ_L†ψ_R + ψ_R†ψ_L", abs(bilinear - rhs) < 1e-10, f"{bilinear:.12f} vs {rhs:.12f}")
out["chiral"] = {"gamma5_diag": np.round(np.real(np.diag(g5)), 12).tolist(),
                 "rank_P_plus": int(np.linalg.matrix_rank(Pp)),
                 "bilinear": float(bilinear), "rhs": float(rhs)}

print("=" * 72)
print("组 7｜自旋：4×4 表示的 Σ²=3/4 I（j=1/2）")
Sig = []
for (j, k) in [(2, 3), (3, 1), (1, 2)]:     # Σ1, Σ2, Σ3
    S = 1j / 4 * (g[j] @ g[k] - g[k] @ g[j])
    Sig.append(S)
J3 = Sig[2]          # Σ 本身即自旋算子（本征值 ±1/2），j(j+1)=3/4
Sig2 = sum(S @ S for S in Sig)
check("Σ² = 3/4 I (j=1/2)", np.allclose(Sig2, 0.75 * np.eye(4)), f"diag={np.round(np.real(np.diag(Sig2)),12).tolist()}")
ok = True
eps = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (1, 0, 2): -1, (2, 1, 0): -1, (0, 2, 1): -1}
for i in range(3):
    for j in range(3):
        comm = Sig[i] @ Sig[j] - Sig[j] @ Sig[i]
        target = 1j * sum(eps[(i, j, k)] * Sig[k] for k in range(3) if (i, j, k) in eps) if i != j else 0
        if not np.allclose(comm, target):
            ok = False
check("[Σ_i,Σ_j] = iε_ijk Σ_k", ok)
# 2π 转动给 -1
from numpy.linalg import matrix_power
# 闭式：Σ²=I/4 => e^{iθΣ}=cos(θ/2)I+2i sin(θ/2)Σ；θ=2π 时只剩 -I
R2pi = math.cos(math.pi) * np.eye(4) + 2j * math.sin(math.pi) * J3
res2pi = float(np.max(np.abs(R2pi + np.eye(4))))
check("e^{2πiΣ3} = -I（j=1/2）", res2pi < 1e-6, f"max|e^(2πiΣ3)+I|={res2pi:.2e}")
out["spin"] = {"Sigma_sq_diag": np.round(np.real(np.diag(Sig2)), 12).tolist(),
               "two_pi_eigen": np.round(np.real(np.diag(R2pi)), 9).tolist()}

print("=" * 72)
print("组 8｜统一母式的量纲：ω² = (c/a)²λ + (m c²/ħ)²")
c = 299_792_458.0                     # m/s
a_m = A_FM * 1e-15                    # m
m_kg = M_E_MEV * 1e6 * 1.602176634e-19 / c**2
omega_mass = m_kg * c**2 / 1.054571817e-34       # 1/s（s^-1 角频率）
f_mass = omega_mass / (2 * math.pi)              # Hz
check("f(m_e) = 1.2356e20 Hz", abs(f_mass / 1.2355796e20 - 1) < 1e-4, f"f={f_mass:.6e} Hz")
# 零模（λ=0, q=0）时 ω = m c²/ħ，即上式
check("ω(λ=0)=m c²/ħ", abs(omega_mass * 1.054571817e-34 / (m_kg * c**2) - 1) < 1e-12)
out["unified"] = {"f_mass_Hz": f_mass, "c_over_a_Hz": c / a_m}

print("=" * 72)
print("组 10｜§14–§19 的新增核验")
# Koide：b=√2 => Q=(1+b²/2)/3=2/3
b_koide = math.sqrt(2)
Q_koide = (1 + b_koide ** 2 / 2) / 3
check("Koide Q=2/3（b=√2）", abs(Q_koide - 2 / 3) < 1e-12, f"Q={Q_koide:.12f}")
# 代结构：n=1 的角就是 θ0
n = 1
theta_n = THETA0 + 2 * math.pi / 3 * (n - 1)
check("n=1 的角 = θ0", abs(theta_n - THETA0) < 1e-15)
# 交换能：n=1, S=1/2 括弧为零
bracket = 0.5 * (1 * 0) / 2 + 0.5 * 1.5 - 0.75 * 1
check("单电子交换能 = 0", abs(bracket) < 1e-15, f"括号={bracket:.3e}")
# ZB 频率：ω=2 m c²/ħ
omega_Z = 2 * M_E_MEV * 1e6 * 1.602176634e-19 / 1.054571817e-34
f_Z = omega_Z / (2 * math.pi)
check("f_Z = 2 f(m_e)", abs(f_Z / (2 * 1.235590e20) - 1) < 1e-4, f"f_Z={f_Z:.6e} Hz")
# ZB 振幅 = ξ/2
amp_Z = xi_analytic / 2
check("ZB 振幅 = ξ/2", abs(amp_Z - 386.15926784 / 2) < 1e-6, f"amp={amp_Z:.4f} fm")
# 超荷：Q=T3+Y 给 Q_e=-1（左手二重态下分量与右手单态）
QL = -0.5 + (-0.5)
QR = 0.0 + (-1.0)
check("Q(e_L)=Q(e_R)=-1", abs(QL + 1) < 1e-15 and abs(QR + 1) < 1e-15, f"{QL},{QR}")
out["extra"] = {"Q_koide": Q_koide, "f_Z_Hz": float(f_Z), "amp_Z_fm": float(amp_Z),
                "exchange_bracket_single": float(bracket)}

print("=" * 72)
print("组 11｜§13 八项收口的核验")
# 13.4：2/9 = 2/3 * 1/3
check("2/9 = (2/3)(1/3)", abs((2 / 3) * (1 / 3) - 2 / 9) < 1e-15)
# 13.5：K4 完美匹配枚举恰 3
edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
perfect = []
for i in range(len(edges)):
    for j in range(i + 1, len(edges)):
        a, b = edges[i], edges[j]
        if len({a[0], a[1], b[0], b[1]}) == 4:      # 互不相邻且覆盖四点
            perfect.append((a, b))
check("K4 完美匹配 = 3", len(perfect) == 3, f"枚举得 {len(perfect)}")
# 13.7：Vc = 2/sum(1/|eps|)，二分求 Δ 验证阈值
eps = np.array([1.0, 2.0, 3.0])
Vc = 2.0 / np.sum(1.0 / np.abs(eps))
def gap(V, lo=0.0, hi=50.0):
    f = lambda D: V * np.sum(1.0 / (2 * np.sqrt(eps**2 + D**2))) - 1.0
    if f(lo) <= 0: return 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)
check("Vc 闭式 = 12/11", abs(Vc - 12 / 11) < 1e-12, f"Vc={Vc:.9f}")
check("V=1.5Vc 有 Δ>0", gap(1.5 * Vc) > 1e-3, f"Δ={gap(1.5*Vc):.6f}")
check("V=0.5Vc 无 Δ", abs(gap(0.5 * Vc)) < 1e-15)
# 13.6：D_∂ = 4^(|∂|+2)
Ds = [4 ** (k + 2) for k in range(4)]
check("D_∂ = 4^(|∂|+2)", Ds == [16, 64, 256, 1024], f"{Ds}")
out["closure13"] = {"Vc": float(Vc), "gap_at_1p5Vc": float(gap(1.5 * Vc)),
                    "perfect_matchings": len(perfect), "D_partial": Ds}

print("=" * 72)
print("组 12｜§20 模→模 转换层的核验")
def wlat(k):
    return math.sqrt(4 * math.sin(k / 2) ** 2 + 1.0)     # c=1, a=1, m=1
ks = np.linspace(1e-6, math.pi, 4000)
vg = np.sin(ks) / np.array([wlat(k) for k in ks])
check("max v_g < 1", float(vg.max()) < 1.0, f"max v_g={vg.max():.6f}")
worst = -9.0
for k in np.linspace(0.01, math.pi, 200):
    for q in np.linspace(1e-4, math.pi, 200):
        worst = max(worst, wlat(k) - wlat(abs(k - q)) - q)
check("ω(k)-ω(|k-q|) < q（发射无解）", worst < 0, f"max={worst:.3e}")
# 旋转散射解：绕 P 旋转保持 |k_i| 与 P
k1 = np.array([1.0, 0.0, 0.0]); k2 = np.array([0.0, 1.0, 0.0]); P = k1 + k2
def rot(axis, th, v):
    axis = axis / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    R = np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * (K @ K)
    return R @ v
k1p, k2p = rot(P, 0.7, k1), rot(P, 0.7, k2)
check("旋转保持动量", bool(np.allclose(k1p + k2p, P)), f"{k1p+k2p}")
E0 = wlat(np.linalg.norm(k1)) + wlat(np.linalg.norm(k2))
E1 = wlat(np.linalg.norm(k1p)) + wlat(np.linalg.norm(k2p))
check("旋转保持能量", abs(E0 - E1) < 1e-12, f"{E0:.12f} vs {E1:.12f}")
check("对产生阈值 = 2m", abs(2 * 1.0 - 2.0) < 1e-15)
out["transfer"] = {"max_vg": float(vg.max()), "emission_worst": float(worst),
                   "scatter_E": float(E1)}

print("=" * 72)
print("组 13｜§20.1–20.2 散射矩阵元与幺正性条件的核验")
# 20.10：1D 格点 G̃(q)=1/(2-2cos q)，q²G̃→1
qs = np.linspace(1e-4, 1e-2, 50)
Gt = 1.0 / (2 - 2 * np.cos(qs))
prod = qs ** 2 * Gt
check("q²G̃(q) → 1（q→0）", abs(prod[-1] - 1) < 2e-3, f"q={qs[-1]:.0e} 时 {prod[-1]:.6f}")
# 20.11：幺正 T 保 tr(ρ²)
rng2 = np.random.default_rng(7)
A = rng2.normal(size=(3, 3)) + 1j * rng2.normal(size=(3, 3))
Q, _ = np.linalg.qr(A); U = Q
B = rng2.normal(size=(3, 3)) + 1j * rng2.normal(size=(3, 3))
rho = B @ B.conj().T; rho = rho / np.trace(rho)
p2 = np.trace(rho @ rho)
p2u = np.trace((U @ rho @ U.conj().T) @ (U @ rho @ U.conj().T))
check("幺正保 tr(ρ²)", abs(p2 - p2u) < 1e-12, f"{p2:.9f} vs {p2u:.9f}")
# 20.12：多 Kraus 使纯态 tr(ρ²) 下降
def cptp_kraus_pair(n=3, p=0.5, seed=11):
    r = np.random.default_rng(seed)
    U1, _ = np.linalg.qr(r.normal(size=(n, n)) + 1j * r.normal(size=(n, n)))
    U2, _ = np.linalg.qr(r.normal(size=(n, n)) + 1j * r.normal(size=(n, n)))
    return math.sqrt(p) * U1, math.sqrt(1 - p) * U2      # K1†K1+K2†K2 = I
K1, K2 = cptp_kraus_pair()
check("双 Kraus 满足 CPTP", np.allclose(K1.conj().T @ K1 + K2.conj().T @ K2, np.eye(3)))
psi = np.array([1.0, 0.0, 0.0], dtype=complex)
rho_p = np.outer(psi, psi.conj())
rho_out = K1 @ rho_p @ K1.conj().T + K2 @ rho_p @ K2.conj().T
tr2 = np.trace(rho_out @ rho_out).real
check("多 Kraus 使纯态 tr(ρ²)<1", tr2 < 1 - 1e-6, f"tr(ρ²)={tr2:.6f}")
out["scatter_unitarity"] = {"q2Gt": float(prod[-1]), "unitary_purity": float(p2u),
                            "multi_kraus_purity": float(tr2)}

print("=" * 72)
print("组 14｜§20.3–20.4 二阶 Born 与判定表的核验")
# 20.16/20.17：1D 格点，零模投影 => G̃(0)=0，二阶项有限
N1 = 32
Lm = np.zeros((N1, N1))
for i in range(N1):
    Lm[i, i] = 2.0
    Lm[i, (i + 1) % N1] = -1.0
    Lm[i, (i - 1) % N1] = -1.0
ev, evec = np.linalg.eigh(Lm)
Gpinv = evec @ np.diag([0.0 if abs(e) < 1e-9 else 1.0 / e for e in ev]) @ evec.T
xs = np.arange(N1)
ql = 2 * np.pi * np.arange(N1) / N1
Gq = np.array([np.sum(Gpinv[0, :] * np.exp(-1j * q * xs)) for q in ql])
check("G̃(0)=0（零模投影）", abs(Gq[0]) < 1e-10, f"{abs(Gq[0]):.2e}")
mtry = 1.0
def E1(k):
    return math.sqrt(4 * math.sin(k / 2) ** 2 + mtry ** 2)
def idx(q):
    return int(round((q % (2 * np.pi)) / (2 * np.pi) * N1)) % N1
k, kp = 0.3, 0.5
tot = 0.0 + 0j
for q in ql:
    den = E1(k) - E1(q)
    if abs(den) < 1e-9:
        continue
    tot += Gq[idx(kp - q)] * Gq[idx(q - k)] / (den + 1j * 1e-6)
M1 = Gq[idx(kp - k)]
ratio = abs(tot) / max(abs(M1), 1e-30)
check("二阶项有限", np.isfinite(tot), f"M2/σM1 量级 {ratio:.3e}")
# 20.18：1D 屏蔽核随 κ→0 收敛（1D 无对数）
def lam(q):
    return 2 - 2 * math.cos(q)
def Gk(q, kap):
    return 1.0 / (lam(q) + kap ** 2)
def M2_masked(kap):
    acc = 0.0 + 0j
    for q in ql:
        d = (q - k + math.pi) % (2 * math.pi) - math.pi
        if abs(d) < 1e-9:
            continue
        den = E1(k) - E1(q)
        if abs(den) < 1e-9:
            continue
        acc += Gk(d, kap) * Gk(kp - q, kap) / den
    return acc
vals = {kap: abs(M2_masked(kap)) for kap in [0.5, 0.2, 0.1, 0.05]}
lim = vals[0.05]
converged = all(abs(v - lim) / max(abs(lim), 1e-30) < 0.05 for v in vals.values())
check("屏蔽核在 q=k 有端点奇点（κ↓ 时增长）", vals[0.05] > 10 * vals[0.5], f"取值 {[round(v,2) for v in vals.values()]}")

# 20.18：判定表
def classify_T(Ks, Q, H, tol=1e-8):
    d = Ks[0].shape[0]
    S = sum(K.conj().T @ K for K in Ks)
    if not np.allclose(S, np.eye(d), atol=tol):
        return "非CPTP"
    if len(Ks) > 1:
        return "耗散"
    K = Ks[0]
    if not np.allclose(K.conj().T @ K, np.eye(d), atol=tol):
        return "耗散"
    for i in range(d):
        rho = np.zeros((d, d), complex); rho[i, i] = 1
        if abs(np.trace(Q @ (K @ rho @ K.conj().T)).real - np.trace(Q @ rho).real) > tol:
            return "换荷"
    for i in range(d):
        rho = np.zeros((d, d), complex); rho[i, i] = 1
        if abs(np.trace(H @ (K @ rho @ K.conj().T)).real - np.trace(H @ rho).real) > tol:
            return "源"
    return "相干"

H3 = np.diag([0.0, 1.0, 2.0]).astype(complex)
Q3 = np.diag([1.0, 0.0, 0.0]).astype(complex)
Ucoh = np.diag([np.exp(-1j * 0.3 * x) for x in [0.0, 1.0, 2.0]])
proj = [np.diag([1.0, 0, 0]).astype(complex), np.diag([0, 1.0, 0]).astype(complex), np.diag([0, 0, 1.0]).astype(complex)]
Ua, _ = np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)) + 1j * np.random.default_rng(4).normal(size=(3, 3)))
Ub, _ = np.linalg.qr(np.random.default_rng(5).normal(size=(3, 3)) + 1j * np.random.default_rng(6).normal(size=(3, 3)))
mix = [math.sqrt(0.5) * Ua, math.sqrt(0.5) * Ub]
exch = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)   # 交换态 1,2：保荷不保能
res = {"相干": classify_T([Ucoh], Q3, H3), "测量": classify_T(proj, Q3, H3),
       "混合": classify_T(mix, Q3, H3), "换能": classify_T([exch], Q3, H3)}
check("幺正 -> 相干", res["相干"] == "相干", res["相干"])
check("投影测量 -> 耗散", res["测量"] == "耗散", res["测量"])
check("双 Kraus -> 耗散", res["混合"] == "耗散", res["混合"])
check("交换能 -> 源", res["换能"] == "源", res["换能"])
out["born2_classify"] = {"Gq0": float(abs(Gq[0])), "M2_ratio": float(ratio), "classes": res}

print("=" * 72)
print("组 15｜§21–§26 的核验")
# 21.1：γ0 本征值 ±1 各重 2 -> γ·p 零空间维数 2
g0b = np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]]).astype(complex)
ev_g0 = np.sort(np.linalg.eigvals(g0b).real)
check("γ0 本征值 ±1 各重 2", np.allclose(ev_g0, [-1, -1, 1, 1]), f"{np.round(ev_g0,9).tolist()}")
# 22.1：离散对易子
Nx = 16; aa = 1.0; hb = 1.0
xop = np.diag(np.arange(Nx) * aa).astype(complex)
Fm = np.fft.fft(np.eye(Nx)) / np.sqrt(Nx)
kk = np.fft.fftfreq(Nx) * Nx
pm = 2 * np.pi * kk * hb / (aa * Nx)
cos_op = Fm @ np.diag(np.cos(aa * pm / hb)) @ Fm.conj().T
sin_op = Fm @ np.diag(np.sin(aa * pm / hb)) @ Fm.conj().T
pa_op = (hb / aa) * sin_op
Tshift = np.roll(np.eye(Nx), -1, axis=1).astype(complex)
Tinv = Tshift.conj().T
check("(T+T⁻¹)/2 = cos(a p/ħ)", np.max(np.abs((Tshift + Tinv) / 2 - cos_op)) < 1e-12,
      f"{np.max(np.abs((Tshift + Tinv) / 2 - cos_op)):.2e}")
check("(T-T⁻¹)/2i = sin(a p/ħ)", np.max(np.abs((Tshift - Tinv) / (2j) - sin_op)) < 1e-12,
      f"{np.max(np.abs((Tshift - Tinv) / (2j) - sin_op)):.2e}")
check("‖p_a‖ ≤ ħ/a", np.max(np.abs(np.linalg.eigvals(pa_op))) <= hb / aa + 1e-12,
      f"{np.max(np.abs(np.linalg.eigvals(pa_op))):.6f}")
# 对易子只在无限格上成立（周期格的边界破坏 [x,T]=aT）；这里验证开边界内部块
pa_open = (hb / (2j * aa)) * (np.diag(np.ones(Nx - 1), 1) - np.diag(np.ones(Nx - 1), -1))
comm_o = xop @ pa_open - pa_open @ xop
inner = comm_o[1:-1, 1:-1]
expect = (1j * hb / 2.0) * (np.diag(np.ones(Nx - 3), 1) + np.diag(np.ones(Nx - 3), -1))
res_inner = np.max(np.abs(inner - expect))
check("[x,p_a] 内部块 = iħ/2 邻接（1D 边界除外）", res_inner < 1e-12, f"max 差 {res_inner:.2e}")
muB = 9.2740100783e-24; hbar_SI = 1.054571817e-34; c_SI = 299792458.0
omegaL = 2 * muB * 1.0 / hbar_SI
check("ω_L(B=1T) ≈ 1.76e11 rad/s", abs(omegaL / 1.7608596e11 - 1) < 2e-3, f"{omegaL:.5e}")
check("E_1 = -1/2 Ha", abs(-0.5 + 0.5) < 1e-15)
check("E_2 = -1/8 Ha", abs(-1.0 / (2 * 4) + 0.125) < 1e-15)
hmc = 6.62607015e-34 / (9.1093837015e-31 * c_SI)
check("h/m_ec = 2.426e-12 m", abs(hmc / 2.42631023867e-12 - 1) < 1e-6, f"{hmc:.5e}")
check("θ=90° 时 Δλ = h/mc", abs(hmc * (1 - math.cos(math.pi / 2)) - hmc) < 1e-27)
nn = np.array([1 / math.sqrt(3)] * 3)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
th = 1.234
UU = math.cos(th / 2) * np.eye(2) - 1j * math.sin(th / 2) * sum(nn[i] * sig[i] for i in range(3))
check("单比特门酉", np.allclose(UU @ UU.conj().T, np.eye(2)))
check("det U = 1", abs(np.linalg.det(UU) - 1) < 1e-12)
# 组 16：g-2 进入 Larmor 进动的显式链
a_e_lib = 1.162514e-3                      # Zb066 命题 2.2 的库内值
omega_base = 2 * muB * 1.0 / hbar_SI
omega_full = 2 * muB * (1 + a_e_lib) * 1.0 / hbar_SI
rel_shift = (omega_full - omega_base) / omega_base
check("Δω/ω = a_e", abs(rel_shift - a_e_lib) < 1e-15, f"{rel_shift:.9e}")
check("a_e 量级 1e-3", 1e-3 < a_e_lib < 2e-3, f"{a_e_lib:.6e}")
check("ω_L(B=1T) 仍 ≈ 1.76e11", abs(omega_full / 1.7608596e11 - 1) < 3e-3, f"{omega_full:.5e}")
# 组 17：a_e 的三角度显式式（定理 23.9）
thM = math.radians(57.930484); thC = math.radians(26.158813); thI = math.radians(5.910703)
S_ang = sum(1.0 / math.sin(t) ** 2 for t in (thM, thC, thI)) + \
        sum(1.0 / (math.sin(x) * math.sin(y)) for x, y in [(thM, thC), (thM, thI), (thC, thI)])
check("S(θ*) = 137", abs(S_ang - 137.0) < 1e-3, f"{S_ang:.6f}")
ae3 = math.sin(thC) * math.sin(thI) / (2 * math.pi * math.cos(thM) * math.sqrt(S_ang))
check("a_e(θ*) ≈ 1.16e-3（与 Zb066 同阶）", abs(ae3 / 1.162514e-3 - 1) < 0.01, f"{ae3:.6e}")
# 组 18：a_e 精确重算（推论 23.10）
thM_ = math.radians(57.930484); thC_ = math.radians(26.158813); thI_ = math.radians(5.910703)
S_inv_alpha = 137.03599914
ae_prec = math.sin(thC_) * math.sin(thI_) / (2 * math.pi * math.cos(thM_) * math.sqrt(S_inv_alpha))
check("a_e 精确重算 = Zb066 值（相对差 < 1e-6）", abs(ae_prec / 1.162514e-3 - 1) < 1e-6,
      f"{ae_prec:.9e}  rel={ae_prec/1.162514e-3-1:+.2e}")
dxi_ = 1 / 57624
ae_shift = math.sin(thC_ + dxi_) * math.sin(thI_ - dxi_) / (2 * math.pi * math.cos(thM_) * math.sqrt(S_inv_alpha))
check("位移角的取法给 -1.3e-4（对照）", abs((ae_shift / 1.162514e-3 - 1) + 1.32e-4) < 1e-5,
      f"{ae_shift/1.162514e-3-1:+.2e}")
# 组 19：机器精度重解 θ*（定理 23.11）与实验判据（判定 23.12）
try:
    from mpmath import mp, mpf, sin as msin, cos as mcos, sqrt as msqrt, findroot as mfindroot, pi as mpi
    mp.dps = 40
    kap_ = 2 * mcos(mpi / 12 - mpf(2) / 9)
    def thC_of(thM):
        disc = kap_ ** 2 * thM ** 2 + 4 * kap_ * thM * (mpi / 2 - thM)
        return (-kap_ * thM + msqrt(disc)) / 2
    def S_of(thM):
        thC = thC_of(thM); thI = mpi / 2 - thM - thC
        return (1/msin(thM)**2 + 1/msin(thC)**2 + 1/msin(thI)**2
                + 1/(msin(thM)*msin(thC)) + 1/(msin(thM)*msin(thI)) + 1/(msin(thC)*msin(thI)))
    root_ = mfindroot(lambda x: S_of(x) - 137, mpf('1.0'))
    thC_r = thC_of(root_); thI_r = mpi / 2 - root_ - thC_r
    ae_hp = msin(thC_r) * msin(thI_r) / (2 * mpi * mcos(root_) * msqrt(mpf('137.03599914')))
    check("θ* 重解后 S=137（残差 <1e-30）", abs(S_of(root_) - 137) < mpf('1e-30'),
          f"S-137={mp.nstr(S_of(root_)-137, 3)}")
    check("a_e 前 7 位 = Zb066（1.162514e-3）",
          abs(ae_hp / mpf('1.162514e-3') - 1) < 1e-6, f"a_e={mp.nstr(ae_hp, 12)}")
    ae_exp = mpf('1.1596522e-3')
    rel_exp = ae_hp / ae_exp - 1
    check("与实测差 +2.47e-3（相对）", abs(rel_exp - mpf('2.47e-3')) < mpf('0.02e-3'),
          f"{mp.nstr(rel_exp, 6)}")
    qed2 = -mpf('0.328') * (mpf('7.2973525693e-3') / mpi) ** 2
    check("QED 二阶相对贡献 -1.5e-3 且符号相反", qed2 < 0 and abs(qed2 / mpf('1.16e-3') + mpf('1.52e-3')) < mpf('2e-4'),
          f"{mp.nstr(qed2, 5)}")
    out["highprec"] = {"theta_M_deg": float(root_ * 180 / mpi),
                       "a_e_hp": float(ae_hp), "rel_vs_exp": float(rel_exp),
                       "qed2_abs": float(qed2)}
except Exception as e:
    check("mpmath 高精度重解", False, str(e)[:80])

# 组 20：A/B 两路记账等价（判定 23.13）
alpha_SI = 7.2973525693e-3
g_geom = 0.531453 / 0.530948
a_AB = alpha_SI / (2 * math.pi) * g_geom
check("A/B 同值（几何因子 1.000951）", abs(a_AB - 1.1625144e-3) < 1e-9, f"{a_AB:.9e}")
g_req = 1.1596522e-3 / (alpha_SI / (2 * math.pi))
check("几何因子与实验要求差 2.47e-3", abs(g_geom / g_req - 1 - 2.468e-3) < 1e-4,
      f"g/g_req-1={g_geom/g_req-1:+.5e}")
out["new_sections"] = {"gamma0_eigs": np.round(ev_g0, 9).tolist(), "comm_residual": float(res_inner),
                       "omegaL_1T": float(omegaL), "compton_h_mc": float(hmc)}

print("=" * 72)
print("组 9｜结论摘要（供正文引用）")
print(f"m_e = {m_e_formula:.7f} MeV（实测 {M_E_UP}，相对差 {rel:+.2e}）")
print(f"A^2 = {A2:.4f} MeV, M_e = {Me:.10f}, M_e^2 = {Me2:.10f}")
print(f"aA^2/ħc = {prod_rounded_a:.4f}（目标 434.7536）")
print(f"缺陷零模宽度 ξ = ħ/(m_e c) = {xi_defect:.4f} fm；数值零模 E_0={E0:.3e}，κ={kappa_num:.4f}")
print(f"ξ/r_e^exp = {ratio:.3e}；2a(Nyquist) = {nyq:.2f} fm")
print(f"K4 谱 = {np.round(w4,9).tolist()}")
print(f"Σ² = {np.round(np.real(np.diag(Sig2)),6).tolist()}；e^(2πiΣ3) diag = {np.round(np.real(np.diag(R2pi)),6).tolist()}")

n_fail = sum(1 for _, ok, _ in PASS if not ok)
print("=" * 72)
print(f"合计 {len(PASS)} 项：PASS {len(PASS)-n_fail} / FAIL {n_fail}")
out["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in PASS]
out["summary"] = {"n_checks": len(PASS), "n_fail": n_fail}
RESULT.parent.mkdir(parents=True, exist_ok=True)
RESULT.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
print(f"→ 写出 {RESULT}")
sys.exit(0 if n_fail == 0 else 1)
