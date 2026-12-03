#!/usr/bin/env python3
"""Zb101 核验：Hubble 张力的两个字典、年龄字典与 H(z) 形状。

用法：python3 ZeroGPU/src/hubble_dict_check.py
只依赖标准库。所有数字与 Zb101 正文逐项对应。
"""
import math

# 观测量
H0_CMB = 67.4      # km/s/Mpc (Planck)
H0_LOC = 73.17     # km/s/Mpc (SH0ES HST/JWST cross-check)
SIG_CMB = 0.5
SIG_LOC = 0.86
AGE_PLANCK = 13.8  # Gyr（Planck 字典的年龄，与 H0_CMB 配对）
OMEGA_M = 0.3      # ΛCDM 形状比较用
GYR_PER_MPC_KM_S = 977.8

# Zero 锚与纯数（Zb005 命题 4.2'）
CA = 3.4106e5
V = 246.22         # GeV
HBAR = 6.582119569e-25  # GeV s
HCONV = 3.240779e-20    # 1 km/s/Mpc -> s^-1


def hubble_time(H0):
    return GYR_PER_MPC_KM_S / H0


def h_over_ca(H0):
    """H0 对应的纯数 h/c_a（定理 2.1 的换算）。"""
    return H0 * HCONV * HBAR / V


def E_lcdm(z):
    return (OMEGA_M * (1 + z) ** 3 + (1 - OMEGA_M)) ** 0.5


def main():
    print("== 1. 张力 ==")
    D = H0_LOC / H0_CMB
    print(f"H0_CMB = {H0_CMB} ± {SIG_CMB}")
    print(f"H0_loc = {H0_LOC} ± {SIG_LOC}")
    print(f"D = H_loc/H_CMB = {D:.6f}  ({(D-1)*100:.2f}%)")
    sig = (H0_LOC - H0_CMB) / (SIG_CMB ** 2 + SIG_LOC ** 2) ** 0.5
    print(f"显著性（两误差相加）≈ {sig:.2f}σ")

    print("\n== 2. 定理 2.1：H = (h/c_a) v/hbar ==")
    for H in (H0_CMB, H0_LOC):
        print(f"H0={H:6.2f}  h/c_a = {h_over_ca(H):.6e}")

    print("\n== 3. 年龄是字典内的量（命题 4.1）==")
    x = AGE_PLANCK / hubble_time(H0_CMB)
    print(f"Planck 对: 1/H0={hubble_time(H0_CMB):.2f} Gyr, "
          f"H0*t0={x:.4f}, t0={AGE_PLANCK} Gyr")
    p = x / (1 - x)
    print(f"字典常数 H0*t0 = {x:.4f}; 同字典对 H0_loc: "
          f"t0={x*hubble_time(H0_LOC):.2f} Gyr; p = {p:.2f}")

    print("\n== 4. 纯幂律的 H(z) 与 ΛCDM 的比较（命题 4.3）==")
    print(f"指数 1+1/p = {1+1/p:.4f}")
    for z in (0.5, 1, 2):
        e_pl = (1 + z) ** (1 + 1 / p)
        e_l = E_lcdm(z)
        print(f"z={z}: PL={e_pl:.4f}  LCDM={e_l:.4f}  偏离={(e_pl/e_l-1)*100:+.1f}%")

    print("\n== 5. 1/12 的数值巧合（只作对照，不作机制）==")
    print(f"1+1/12 = {1+1/12:.6f}  vs  D = {D:.6f}  差 {abs(1+1/12-D)/D*100:.3f}%")


# ---------- §5.1 两参数族 ----------
def simpson(f, a, b, n=4000):
    if n % 2:
        n += 1
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3


def E2(x, q, eps):
    return x ** (q - 1) * (1 + eps * x ** 2) / (1 + eps)


def age2(q, eps):
    return (1 + eps) * simpson(lambda x: x ** (-q) / (1 + eps * x ** 2), 1e-8, 1.0)


def eps_for_age(q, target=0.951):
    lo, hi = -0.95, 20.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if age2(q, mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def q_for_shape(target=1.7607):
    lo, hi = -0.95, 0.2
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = E2(0.5, mid, eps_for_age(mid))
        if val > target:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def two_param():
    q = q_for_shape()
    eps = eps_for_age(q)
    print("\n== 5. 两参数族 h = h0 x^q (1+eps x^2) ==")
    print(f"q = {q:.4f}   eps = {eps:.4f}   age = {age2(q, eps):.4f}   E(z=1) = {E2(0.5, q, eps):.4f}")
    for z in (0.5, 1, 2):
        x = 1 / (1 + z)
        print(f"z={z}: 本族 E={E2(x, q, eps):.4f}  LCDM E={E_lcdm(z):.4f}  "
              f"偏离={(E2(x, q, eps)/E_lcdm(z)-1)*100:+.1f}%")


# ---------- §5.1 CMB 声学尺度 ----------
ZSTAR = 1100.0
WB = 0.0224
WG = 2.47e-5
NEFF = 3.046
WR = WG * (1 + 0.2271 * NEFF)
WM = WB + 0.12


def cs_cmb(z):
    R = 3 * WB / (4 * WG) / (1 + z)
    return 1.0 / (3 * (1 + R)) ** 0.5


def theta_from_E(E):
    """theta_* = r_s(comoving) / D_C(z_*), D_C = int_0^{z*} dz/E."""
    a, b = math.log(1 + ZSTAR), math.log(1 + 1e6)
    rs = simpson(lambda u: cs_cmb(math.exp(u) - 1) / E(math.exp(u) - 1) * math.exp(u), a, b)
    DC = simpson(lambda z: 1.0 / E(z), 0.0, ZSTAR)
    return rs / DC


def E_stage_fn(z):
    x = 1 / (1 + z)
    return x ** (-0.6778 - 1) * (1 + 1.4972 * x ** 2) / (1 + 1.4972)


def E_lcdm_h(z, h):
    Om = WM / h ** 2
    Or = WR / h ** 2
    OL = 1 - Om - Or
    return (Om * (1 + z) ** 3 + Or * (1 + z) ** 4 + OL) ** 0.5


def cmb_check():
    print("\n== 6. CMB 声学尺度 ==")
    t_stage = theta_from_E(E_stage_fn)
    print(f"theta_stage = {t_stage:.4e}")
    for h in (0.5, 0.674, 0.8, 1.0):
        print(f"h={h}: theta_LCDM = {theta_from_E(lambda z: E_lcdm_h(z, h)):.4e}")
    print(f"ratio (h=0.674) = {t_stage / theta_from_E(lambda z: E_lcdm_h(z, 0.674)):.3f}")


if __name__ == "__main__":
    main()
    two_param()
    cmb_check()
