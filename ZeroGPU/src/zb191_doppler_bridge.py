"""Zb191 多普勒的桥：速度组标签、增益叠加与非均匀饱和

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
四组：
  A 单组线型：单个速度组的 Lorentz 线宽 = 均匀宽（不产生多普勒）；
  B 叠加：麦克斯韦权重叠加速度移位后的 Lorentz，测 FWHM 与峰值比；
  C 烧孔：ν=0 处只烧 v=0 组，孔深随饱和参数增；
  D 与 Voigt 近似对照。
"""

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb191_doppler_bridge.json")

C = 2.99792458e8
T = 400.0
M = 44.0 * 1.66053906660e-27
NU0 = C / 10.566e-6
DH = 43e6          # 均匀宽（15 Torr）
NU_D = 7.16e-7 * NU0 * math.sqrt(T / 44.0)


def lorentz(nu, nu0, dh):
    return (dh / 2.0) ** 2 / ((nu - nu0) ** 2 + (dh / 2.0) ** 2)


def maxwell():
    sig = math.sqrt(1.380649e-23 * T / M)
    v = np.linspace(-4.0 * sig, 4.0 * sig, 401)
    w = np.exp(-v ** 2 / (2.0 * sig ** 2))
    w /= w.sum()
    return v, w


def overlay(nu, s=0.0):
    """叠加线型（nu 是相对频率）；s>0 时 v=0 组被饱和（烧孔）。"""
    v, w = maxwell()
    out = np.zeros_like(nu)
    v0idx = int(np.argmin(np.abs(v)))
    for i, (vv, ww) in enumerate(zip(v, w)):
        nu_shift = NU0 * vv / C
        sat = 1.0 / (1.0 + s) if i == v0idx else 1.0
        out += ww * lorentz(nu, nu_shift, DH) * sat
    return out


def fwhm(nu, y):
    half = y.max() / 2.0
    idx = np.where(y >= half)[0]
    return float(nu[idx[-1]] - nu[idx[0]])


def main():
    res = {"A_single": {}, "B_overlay": {}, "C_hole": {}, "D_voigt": {}}
    checks = []

    nu = np.linspace(-4.0 * NU_D, 4.0 * NU_D, 4001)
    # A：单组（v=0）
    single = lorentz(nu, 0.0, DH)
    res["A_single"] = {"fwhm": fwhm(nu, single), "uniform_width": DH}
    checks.append(("A 单组线宽 = 均匀宽（<1%）",
                   abs(res["A_single"]["fwhm"] / DH - 1.0) < 0.01,
                   [res["A_single"]["fwhm"]]))

    # B：叠加
    ov = overlay(nu, 0.0)
    ov_fwhm = fwhm(nu, ov)
    peak_ratio = float(ov.max() / single.max())
    res["B_overlay"] = {"fwhm": ov_fwhm, "peak_ratio": peak_ratio,
                        "doppler": NU_D}
    checks.append(("B 叠加线宽 85–90 MHz（精确 Voigt 87.4）",
                   85e6 < ov_fwhm < 90e6, [ov_fwhm]))
    checks.append(("B 峰值比 0.55–0.85（多普勒摊开强度）",
                   0.55 < peak_ratio < 0.85, [peak_ratio]))

    # C：烧孔
    holes = {}
    for s in (0.0, 0.5, 1.0, 2.0):
        y = overlay(nu, s)
        holes[s] = float(1.0 - y.max() / ov.max())
    res["C_hole"] = holes
    checks.append(("C 烧孔深度随 s 单调增（s=1 时 >0.3%）",
                   holes[1.0] > holes[0.5] > 0.0 and holes[1.0] > 0.003,
                   [holes[0.5], holes[1.0], holes[2.0]]))

    # D：精确 Voigt 公式（Olivero–Longbothum）
    voigt = 0.5346 * DH + math.sqrt(0.2166 * DH ** 2 + NU_D ** 2)
    res["D_voigt"] = {"voigt_exact": voigt, "voigt_sqrt_approx": math.sqrt(NU_D ** 2 + DH ** 2),
                      "ratio_to_overlay": ov_fwhm / voigt}
    checks.append(("D 叠加线宽与精确 Voigt 一致（<2%）",
                   abs(ov_fwhm / voigt - 1.0) < 0.02, [ov_fwhm / voigt]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("NU_D", NU_D, "ov_fwhm", ov_fwhm, "peak_ratio", peak_ratio)
    print("holes", holes, "voigt", voigt)
    print("saved", OUT)


if __name__ == "__main__":
    main()
