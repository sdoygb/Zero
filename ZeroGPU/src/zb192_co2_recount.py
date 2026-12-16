"""Zb192 CO2 重算与参与度账

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定）。
A 重算三个关键数（多普勒、精确 Voigt、阈值与 γ_eff），与 Zb188/Zb189/Zb191 对照；
B 参与度账：Zb188 的 11 项判据逐项标「桥后来源」，统计导出/C 数。
"""

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb192_co2_recount.json")

C = 2.99792458e8
NU0 = C / 10.566e-6


def doppler(T, M):
    return 7.16e-7 * NU0 * math.sqrt(T / M)


def voigt_exact(dh, dnu_d):
    return 0.5346 * dh + math.sqrt(0.2166 * dh ** 2 + dnu_d ** 2)


def g_th(alpha, l, R1, R2):
    return alpha + math.log(1.0 / (R1 * R2)) / (2.0 * l)


def main():
    T, M = 400.0, 44.0
    dnu_d = doppler(T, M)
    dh15, dh20 = 43e6, 57.3e6
    voigt20 = voigt_exact(dh20, dnu_d)
    # 两个器件
    co2 = {"g_th": g_th(0.05, 1.0, 1.0, 0.85)}
    nd = {"g_th": g_th(0.3, 0.05, 1.0, 0.90)}
    co2["gamma0"] = co2["g_th"] * 0.5
    co2["gamma_eff"] = co2["gamma0"] - 0.5 * 0.5
    nd["gamma0"] = nd["g_th"] * 0.5
    nd["gamma_eff"] = nd["gamma0"] - 2.8 * 0.5

    items = [
        ("P(20) 波长", "导出", "刚性转子（标准）＋能级（C）"),
        ("9.4 μm 带 P(20)", "导出", "同上"),
        ("转动布居 f_J19", "C", "玻尔兹曼＋转动配分（标准）"),
        ("多普勒宽", "导出", "桥 (c) 命题 3.1（T、M 为 C）"),
        ("碰撞宽", "C", "文献值"),
        ("反转密度 ΔN", "关系导出", "桥 (a) g=σΔN（σ 为 C）；布居需 Φ（桥 b）"),
        ("饱和强度 I_s", "C", "hν/(στ)，τ 为 C"),
        ("阈值 g_th", "导出", "桥 (a) 命题 2.1＋3.1"),
        ("电光效率", "部分", "η_q 导出；η_d、η_mode 为 C"),
        ("输出功率", "导出", "斜率效率（标准）＋ η_d、η_mode 为 C"),
        ("调谐范围", "导出", "刚性转子（标准）"),
    ]
    counts = {}
    for _, k, _ in items:
        counts[k] = counts.get(k, 0) + 1

    res = {"A_recount": {"doppler_Hz": dnu_d, "voigt_20Torr_Hz": voigt20,
                         "co2": co2, "nd": nd},
           "B_participation": {"items": items, "counts": counts}}
    checks = []
    checks.append(("A 多普勒重算 61.25 MHz（<1%）",
                   abs(dnu_d / 61.25e6 - 1.0) < 0.01, [dnu_d]))
    checks.append(("A 精确 Voigt（20 Torr）97.4 MHz（<1%）",
                   abs(voigt20 / 97.42e6 - 1.0) < 0.01, [voigt20]))
    checks.append(("A CO2 阈值 0.1313 /m（<1%）",
                   abs(co2["g_th"] / 0.1313 - 1.0) < 0.01, [co2["g_th"]]))
    checks.append(("A Nd:YAG 阈值 1.3536 /m（<1%）",
                   abs(nd["g_th"] / 1.3536 - 1.0) < 0.01, [nd["g_th"]]))
    checks.append(("A 净增益（两器件 γ_eff<0）",
                   co2["gamma_eff"] < 0 and nd["gamma_eff"] < 0,
                   [co2["gamma_eff"], nd["gamma_eff"]]))
    checks.append(("B 参与度：导出 6、C 3、关系导出 1、部分 1",
                   counts.get("导出", 0) == 6 and counts.get("C", 0) == 3
                   and counts.get("关系导出", 0) == 1 and counts.get("部分", 0) == 1,
                   [counts]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)
    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("counts", counts)
    print("co2", co2, "nd", nd)
    print("saved", OUT)


if __name__ == "__main__":
    main()
