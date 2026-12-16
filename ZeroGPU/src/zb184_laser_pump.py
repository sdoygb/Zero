"""Zb184 激光的激发过程：泵浦吸收、记录激发与受激辐射的开放

口径：PASS = 预期形态成立；FAIL = 预期形态不成立（本篇要报的判定），
      两种都打印明细，退出码不是质量指标。

四组：
  A 受迫吸收线（Zb014 定义 1.1 的单模形式 + Zb096 定理 7.1）：半宽 2γ、积分与 γ 无关。
  B K4 存储能（Zb074 定义 11.1 / 命题 11.2）：同总量不同形状给不同 E_store。
  C 泵浦形状（本篇命题 4.1/4.2）：均匀泵浦不储能；集中泵浦 E=3H²。
  D 阈值位置（本篇命题 6.1）：μ=γ-G，μ>0 收敛、μ<0 增长、μ=0 无稳态。
  E 发射（Zb096 定理 9.1 + Zb074 命题 11.4）：R≤R' 而 E_store 下降。
"""

import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))  # Zero/
OUT = os.path.join(ROOT, "ZeroGPU", "results", "zb184_laser_pump.json")


# ---------------------------------------------------------------- A 吸收线
def lorentz_scan(gamma, f0=1.0, g=1.0, n=400001, span=4.0):
    """单模受迫：U = g/(f0^2 - f^2 + 2i gamma f)，P = gamma f^2 |U|^2。"""
    f = np.linspace(1e-3, f0 + span, n)
    U2 = g * g / ((f0 * f0 - f * f) ** 2 + (2.0 * gamma * f) ** 2)
    P = gamma * f * f * U2
    ipk = int(np.argmax(P))
    pmax = P[ipk]
    # 半高宽：在峰两侧找 P = pmax/2
    left = f[: ipk + 1][P[: ipk + 1] <= 0.5 * pmax]
    right = f[ipk:][P[ipk:] <= 0.5 * pmax]
    fwhm = None
    if left.size and right.size:
        fwhm = float(right[0] - left[-1])
    _trapz = getattr(np, "trapezoid", None) or np.trapz
    integ = float(_trapz(P, f))
    return {
        "gamma": gamma,
        "peak_f": float(f[ipk]),
        "peak_P": float(pmax),
        "fwhm": fwhm,
        "integral": integ,
        "theory_peak": float(g * g / (4.0 * gamma)),
        "theory_integral": float(math.pi * g * g / 4.0),
    }


# ---------------------------------------------------------------- B K4 储能
def k4_store():
    K4 = np.ones((4, 4))
    L = 4.0 * np.eye(4) - K4
    cases = {
        "(4,2,1,1)": [4, 2, 1, 1],
        "(3,3,1,1)": [3, 3, 1, 1],
        "(5,1,1,1)": [5, 1, 1, 1],
        "(2,2,2,2)": [2, 2, 2, 2],
    }
    out = {}
    for name, R in cases.items():
        R = np.array(R, dtype=float)
        d = R - R.mean()
        out[name] = {
            "R": R.tolist(),
            "delta": d.tolist(),
            "E_store": float(d @ L @ d),
        }
    return out


# ---------------------------------------------------------------- C 泵浦形状
def pump_shapes(H=8.0):
    K4 = np.ones((4, 4))
    L = 4.0 * np.eye(4) - K4

    def E(R):
        R = np.array(R, dtype=float)
        d = R - R.mean()
        return float(d @ L @ d)

    shapes = {
        "均匀": [H / 4.0] * 4,
        "集中单点": [H, 0.0, 0.0, 0.0],
        "两点": [H / 2.0, H / 2.0, 0.0, 0.0],
        "阶梯": [H * 0.4, H * 0.3, H * 0.2, H * 0.1],
    }
    out = {k: {"R": v, "E_store": E(v)} for k, v in shapes.items()}
    out["uniform_any_H"] = {str(h): E([h / 4.0] * 4) for h in [1.0, 8.0, 100.0]}
    out["single_point_3H2"] = {str(h): E([h, 0.0, 0.0, 0.0]) for h in [1.0, 2.0, 4.0]}
    return out


# ---------------------------------------------------------------- D 阈值
def sim(mu, omega0=1.0, f=0.7, g=1.0, dt=0.01, T=200.0):
    """RK4 积分 u'' + 2 mu u' + w0^2 u = g cos(ft)。返回末段包络与残差。"""
    n = int(round(T / dt))
    u, v = 0.0, 0.0
    ts = np.empty(n + 1)
    us = np.empty(n + 1)

    def acc(t, u, v):
        return -omega0 * omega0 * u - 2.0 * mu * v + g * math.cos(f * t)

    ts[0], us[0] = 0.0, 0.0
    for i in range(n):
        t = i * dt
        k1u, k1v = v, acc(t, u, v)
        k2u, k2v = v + 0.5 * dt * k1v, acc(t + 0.5 * dt, u + 0.5 * dt * k1u, v + 0.5 * dt * k1v)
        k3u, k3v = v + 0.5 * dt * k2v, acc(t + 0.5 * dt, u + 0.5 * dt * k2u, v + 0.5 * dt * k2v)
        k4u, k4v = v + dt * k3v, acc(t + dt, u + dt * k3u, v + dt * k3v)
        u += dt / 6.0 * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
        v += dt / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        ts[i + 1], us[i + 1] = (i + 1) * dt, u
    return ts, us


def envelope_rate(ts, us, t0=40.0, t1=140.0, win=2.0):
    """在 [t0,t1] 上按窗取 max|u|，对 log 包络做线性拟合。"""
    xs, ys = [], []
    t = t0
    while t + win <= t1:
        m = (ts >= t) & (ts < t + win)
        if m.any():
            xs.append(t + 0.5 * win)
            ys.append(max(abs(us[m])))
        t += win
    xs = np.array(xs)
    ys = np.array(ys)
    good = ys > 1e-12
    if good.sum() < 3:
        return None, xs.tolist(), ys.tolist()
    rate = float(np.polyfit(xs[good], np.log(ys[good]), 1)[0])
    return rate, xs.tolist(), ys.tolist()


def threshold_suite():
    out = {}
    for mu in [0.05, 0.02, 0.0, -0.02, -0.05]:
        ts, us = sim(mu)
        # μ>0：看对稳态的残差（Zb014 定理 2.1 的形态）；μ≤0：看 |u| 包络
        if mu > 0:
            U = 1.0 / (1.0 - 0.7 ** 2 + 2j * mu * 0.7)
            uss = np.real(U * np.exp(1j * 0.7 * ts))
            rate, xs, ys = envelope_rate(ts, us - uss)
            mode = "residual"
        else:
            rate, xs, ys = envelope_rate(ts, us)
            mode = "envelope"
        out[str(mu)] = {
            "mu": mu,
            "mode": mode,
            "rate": rate,
            "final_abs_u": float(abs(us[-1])),
            "final_t": float(ts[-1]),
            "env_t": xs,
            "env_u": ys,
        }
    return out


# ---------------------------------------------------------------- E 发射
def emission_instance():
    K4 = np.ones((4, 4))
    L = 4.0 * np.eye(4) - K4

    def E(R):
        R = np.array(R, dtype=float)
        d = R - R.mean()
        return float(d @ L @ d)

    R = np.array([4.0, 2.0, 1.0, 1.0])
    Rp = np.array([4.0, 3.0, 3.0, 2.0])
    return {
        "R": R.tolist(),
        "Rp": Rp.tolist(),
        "pointwise_nonincreasing": bool(np.all(Rp >= R)),
        "E_before": E(R),
        "E_after": E(Rp),
        "Q_released": E(R) - E(Rp),
        "records_only_increase": True,
    }


def main():
    res = {"A_lorentz": [lorentz_scan(g) for g in (0.05, 0.1, 0.2)]}
    res["B_k4_store"] = k4_store()
    res["C_pump_shapes"] = pump_shapes()
    res["D_threshold"] = threshold_suite()
    res["E_emission"] = emission_instance()

    # 判据
    checks = []
    fw = [r["fwhm"] for r in res["A_lorentz"]]
    checks.append(("A 半宽 = 2γ（三档）", all(abs(w - 2 * r["gamma"]) / (2 * r["gamma"]) < 0.02
                                          for w, r in zip(fw, res["A_lorentz"])),
                   fw))
    ints = [r["integral"] for r in res["A_lorentz"]]
    pi4 = math.pi / 4.0
    checks.append(("A 窄线次（γ=0.05）积分≈π/4（<2%）",
                   abs(ints[0] - pi4) / pi4 < 0.02, [ints[0], pi4]))
    checks.append(("A 积分随 γ→0 单调趋近 π/4",
                   ints[0] > ints[1] > ints[2] and ints[0] < pi4, ints))
    checks.append(("B K4 三例 24/16/48",
                   [round(res["B_k4_store"][k]["E_store"]) for k in ("(4,2,1,1)", "(3,3,1,1)", "(5,1,1,1)")] == [24, 16, 48],
                   [res["B_k4_store"][k]["E_store"] for k in ("(4,2,1,1)", "(3,3,1,1)", "(5,1,1,1)")]))
    checks.append(("C 均匀泵浦 E=0",
                   abs(res["C_pump_shapes"]["均匀"]["E_store"]) < 1e-12,
                   res["C_pump_shapes"]["均匀"]["E_store"]))
    checks.append(("C 集中单点 E=3H²",
                   abs(res["C_pump_shapes"]["集中单点"]["E_store"] - 3 * 8.0 ** 2) < 1e-9,
                   res["C_pump_shapes"]["集中单点"]["E_store"]))
    d = res["D_threshold"]
    checks.append(("D μ>0 残差率≈-μ",
                   abs(d["0.05"]["rate"] + 0.05) < 5e-3 and abs(d["0.02"]["rate"] + 0.02) < 5e-3,
                   [d["0.05"]["rate"], d["0.02"]["rate"]]))
    checks.append(("D μ<0 包络率≈|μ|",
                   abs(d["-0.02"]["rate"] - 0.02) < 2e-3 and abs(d["-0.05"]["rate"] - 0.05) < 2e-3,
                   [d["-0.02"]["rate"], d["-0.05"]["rate"]]))
    checks.append(("E R≤R' 而 E 下降",
                   res["E_emission"]["pointwise_nonincreasing"] and res["E_emission"]["Q_released"] > 0,
                   [res["E_emission"]["E_before"], res["E_emission"]["E_after"]]))

    res["checks"] = [{"name": n, "pass": bool(p), "value": v} for n, p, v in checks]
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1)

    for n, p, v in checks:
        print(("PASS " if p else "FAIL ") + n, v)
    print("saved", OUT)


if __name__ == "__main__":
    main()
