#!/usr/bin/env python3
"""Zb042 结构比例 vs AME2020：用固定结构系数检验全核素表（实验值样本）。

判据：
 1) 解析校验：n / H 的 mass excess 与官方值逐位核对（第 0 组断言，先验定义）；
 2) 基线：四系数自由拟合（物理符号还原）给 RMS；
 3) 结构固定：a_A=20q、a_S=48.75*0.4*q（或 38.7*0.4*q）、a_C=0.710 MeV，只拟合 a_V；
 4) 半结构：固定 a_A、a_S，自由 a_V、a_C；
 5) A_peak：实验值偶-偶 B/A 峰位，代峰位式给 a_V，与 Zb042 §3.5 的扫描区间对照。

FAIL＝结构比例与数据有张力（要报的判定），不是脚本出错。
"""
import json
import os
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("ZERO_AME", Path(__file__).resolve().parents[1] / "data/ame2020_mass_1.mas20.txt"))
OUT = Path(os.environ.get("ZERO_AME_OUT", Path(__file__).resolve().parents[1] / "results/zb042_ame_structure_check.json"))

Q_SLOT = 1.099271          # Zb042 §3.5：q_slot (MeV)
A_C = 0.710                # Zb042 §3.7：库仑系数 (MeV)
A_A = 20.0 * Q_SLOT        # Zb042 命题 3.7：a_A = 4ΔΘ q_slot = 20 q_slot
A_S_A = 48.75 * 0.4 * Q_SLOT   # c_S=48.75 口径（按 A^{2/3}）
A_S_B = 38.7 * 0.4 * Q_SLOT    # c_S=38.7 口径（按套数）
# 统一到 keV
A_C_KEV, A_A_KEV = A_C * 1000, A_A * 1000
A_S_A_KEV, A_S_B_KEV = A_S_A * 1000, A_S_B * 1000


def load():
    rows = []
    for ln in DATA.read_text().splitlines():
        try:
            N = int(ln[4:9]); Z = int(ln[9:14]); A = int(ln[14:19])
            el = ln[20:23].strip()
            raw = ln[28:42].strip()
            est = "#" in raw
            s = raw.replace("#", ".")
            if not s or s == "*":
                continue
            rows.append((Z, N, A, float(s), est, el))
        except Exception:
            continue
    return rows


def main():
    R = load()
    Z = np.array([r[0] for r in R], float)
    N = np.array([r[1] for r in R], float)
    A = np.array([r[2] for r in R], float)
    D = np.array([r[3] for r in R], float)
    est = np.array([r[4] for r in R], bool)
    el = [r[5] for r in R]
    print(f"解析到 {len(R)} 个核素，其中实验值 {np.sum(~est)}、估算值 {np.sum(est)}")

    # 第 0 组断言：先验解析定义（用已知核的 mass excess）
    dn, dH = D[el.index("n")], D[el.index("H")]
    print(f"n:      {dn:.6f} keV (官方 8071.31806)")
    print(f"H:      {dH:.6f} keV (官方 7288.971064)")
    assert abs(dn - 8071.31806) < 1e-3 and abs(dH - 7288.971064) < 1e-3, "解析列位错"

    B = Z * dH + N * dn - D  # keV
    ee = (~est) & (Z.astype(int) % 2 == 0) & (N.astype(int) % 2 == 0) & (A >= 40)
    Zc, Nc, Ac, Bc = Z[ee], N[ee], A[ee], B[ee]
    print(f"实验值偶-偶 A>=40: {ee.sum()} 个")

    def fit(cols, target=Bc):
        X = np.column_stack(cols)
        coef, *_ = np.linalg.lstsq(X, target, rcond=None)
        res = target - X @ coef
        return coef, float(np.sqrt(np.mean(res ** 2)))

    # 1) 四系数自由拟合（负列，系数即物理符号）
    coef4, rms4 = fit([Ac, -Ac ** (2 / 3), -Zc * (Zc - 1) / Ac ** (1 / 3), -(Ac - 2 * Zc) ** 2 / Ac])
    print(f"\n[1] 四系数自由: a_V={coef4[0]:.3f} a_S={coef4[1]:.3f} a_C={coef4[2]:.3f} a_A={coef4[3]:.3f} keV  RMS={rms4:.1f} keV")

    # 2) 结构固定 a_A、a_S、a_C，只拟合 a_V（全部 keV）
    def fit_av(aS):
        rest = Bc + aS * Ac ** (2 / 3) + A_C_KEV * Zc * (Zc - 1) / Ac ** (1 / 3) + A_A_KEV * (Ac - 2 * Zc) ** 2 / Ac
        av = float(np.sum(Ac * rest) / np.sum(Ac ** 2))
        res = rest - av * Ac
        return av, float(np.sqrt(np.mean(res ** 2)))

    av_a, rms_a = fit_av(A_S_A_KEV)
    av_b, rms_b = fit_av(A_S_B_KEV)
    print(f"[2] 固定 a_A={A_A:.3f} a_S={A_S_A:.3f}(48.75) a_C={A_C}: a_V={av_a/1000:.3f} MeV  RMS={rms_a:.1f} keV")
    print(f"    固定 a_A={A_A:.3f} a_S={A_S_B:.3f}(38.7)  a_C={A_C}: a_V={av_b/1000:.3f} MeV  RMS={rms_b:.1f} keV")

    # 3) 固定 a_A、a_S，自由 a_V、a_C（keV）
    def fit_avc(aS):
        X = np.column_stack([Ac, -Zc * (Zc - 1) / Ac ** (1 / 3)])
        y = Bc + aS * Ac ** (2 / 3) + A_A_KEV * (Ac - 2 * Zc) ** 2 / Ac
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        res = y - X @ coef
        return coef, float(np.sqrt(np.mean(res ** 2)))

    c_a, rms_ca = fit_avc(A_S_A_KEV)
    c_b, rms_cb = fit_avc(A_S_B_KEV)
    print(f"[3] 固定 a_A a_S(48.75)，自由 a_V,a_C: a_V={c_a[0]/1000:.3f} a_C={c_a[1]/1000:.3f} MeV  RMS={rms_ca:.1f} keV")
    print(f"    固定 a_A a_S(38.7)， 自由 a_V,a_C: a_V={c_b[0]/1000:.3f} a_C={c_b[1]/1000:.3f} MeV  RMS={rms_cb:.1f} keV")

    # 4) A_peak：实验值偶-偶 B/A 峰位
    ba = Bc / Ac
    k = int(np.argmax(ba))
    Ap, Zp = Ac[k], Zc[k]
    print(f"\n[4] A_peak（实验值 B/A 最大）: A={Ap:.0f} Z={Zp:.0f} B/A={ba[k]/1000:.4f} MeV")
    av_peak = 8 * Q_SLOT + A_S_A * Ap ** (-1 / 3) + A_C * Zp * (Zp - 1) / Ap ** (4 / 3) + A_A * (Ap - 2 * Zp) ** 2 / Ap ** 2
    print(f"    峰位式: a_V = 8q + a_S A^-.333 + a_C Z(Z-1)/A^1.333 + a_A (A-2Z)^2/A^2 = {av_peak:.3f} MeV")
    print(f"    Zb042 §3.5 扫描区间: [15.479, 16.413] MeV")

    out = dict(
        n_total=int(len(R)), n_exp=int(np.sum(~est)), n_est=int(np.sum(est)),
        n_even_even_exp=int(ee.sum()),
        q_slot=Q_SLOT, a_A=A_A, a_C=A_C, a_S_48=A_S_A, a_S_38=A_S_B,
        fit4=dict(coef=[float(x) for x in coef4], rms_keV=rms4),
        fixed_as48=dict(a_V_keV=av_a, rms_keV=rms_a),
        fixed_as38=dict(a_V_keV=av_b, rms_keV=rms_b),
        fixed_avc_as48=dict(a_V_keV=float(c_a[0]), a_C_keV=float(c_a[1]), rms_keV=rms_ca),
        fixed_avc_as38=dict(a_V_keV=float(c_b[0]), a_C_keV=float(c_b[1]), rms_keV=rms_cb),
        A_peak=dict(A=float(Ap), Z=float(Zp), BA_MeV=float(ba[k] / 1000), a_V_peak=float(av_peak)),
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2))
    print(f"\n落盘 {OUT}")


if __name__ == "__main__":
    main()
