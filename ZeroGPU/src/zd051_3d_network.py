#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd051_3d_network.py — 三维拓扑界面网络：局部厚度、界面密度、环秩与通量指纹。

四组量：
  1. 几何：f = 相 B 中「到界面距离 ≤ ξ」的体积分数；f=1 ⟺ 局部厚度 ≤ 2ξ（局部判据）。
     gyroid 的 S/V 与厚度用数值场算（水平集 sin x cos y + sin y cos z + sin z cos x = 0）。
  2. 界面密度：S/V。平面 = 1/d；柱阵 = 4φ/D；gyroid = 3.09/a（数值）。
  3. 图拓扑：环秩 β₁ = E − V + 1（每原胞）；最短环的向量面积 |A|/l²。
  4. 通量指纹：Little–Parks 场周期 ΔB = Φ₀/|A_vec|。

输出 `ZeroGPU/results/zd051_3d_network.json`，图 `ZeroGPU/results/fig_zd051.png`。
FAIL = 本篇要报的判定（某几何在某目标温度下不可达），不是脚本错误。
"""
from __future__ import annotations

import itertools
import json
import math
import os
from collections import defaultdict, deque

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ZERO = os.path.dirname(os.path.dirname(HERE))
OUT_JSON = os.path.join(ZERO, "ZeroGPU", "results", "zd051_3d_network.json")
OUT_PNG = os.path.join(ZERO, "ZeroGPU", "results", "fig_zd051.png")

PHI0 = 2.067833848e-15  # Wb, h/2e（Zb037 定理 3.1）
HBAR = 1.054571817e-34
KB = 1.380649e-23
VF = (4.6e5, 1.33e6)    # m/s，Zd028 §3 的两端


# ---------------------------------------------------------------- 几何

def gyroid_geometry(n: int = 160) -> dict:
    """gyroid 水平集：S/V、体积分数、最大内切距离、f(ξ) 表。长度单位 = 2π 周期。"""
    x = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    F = np.sin(X) * np.cos(Y) + np.sin(Y) * np.cos(Z) + np.sin(Z) * np.cos(X)
    h = 2.0 * np.pi / n
    gx = np.cos(X) * np.cos(Y) - np.sin(Z) * np.sin(X)
    gy = -np.sin(X) * np.sin(Y) + np.cos(Y) * np.cos(Z)
    gz = -np.sin(Y) * np.sin(Z) + np.cos(Z) * np.cos(X)
    g = np.sqrt(gx * gx + gy * gy + gz * gz)

    # 面积：A = ∫ δ(F)|∇F| dV，δ 取宽 2h 的高斯
    sig = 2.0 * h
    area = float(np.sum(np.exp(-F * F / (2.0 * sig * sig)) / (sig * np.sqrt(2.0 * np.pi)) * g) * h ** 3)
    cell = (2.0 * np.pi) ** 3
    s_over_v = area / cell

    mask = F > 0
    phi = float(mask.mean())

    # 距离变换（物理长度 = 2π 归一化单位）
    from scipy import ndimage
    d = ndimage.distance_transform_edt(mask, sampling=h)
    rmax = float(d.max())
    thick = 2.0 * rmax

    xi_frac = [0.125, 0.25, 0.5, 0.75, 1.0]
    f_tab = []
    for fr in xi_frac:
        xi = fr * rmax
        f_tab.append({"xi_over_rmax": fr, "xi_over_period": xi / (2.0 * np.pi),
                      "f": float(np.mean(d[mask] <= xi))})
    return {
        "S_over_V_per_period": s_over_v,          # = 3.09 / a
        "S_over_V_analytic_3.09_over_a": 3.09,
        "phi_B": phi,
        "max_dist_over_period": rmax / (2.0 * np.pi),
        "thickness_over_period": thick / (2.0 * np.pi),
        "f_table": f_tab,
        "grid": n,
        "note": "f=1 当且仅当 ξ ≥ max_dist（即局部厚度 ≤ 2ξ）",
    }


def planar_f(xi_nm: np.ndarray, d_nm: np.ndarray) -> np.ndarray:
    return np.minimum(1.0, 2.0 * xi_nm / d_nm)


def cylinder_f(xi_nm: np.ndarray, r_nm: np.ndarray) -> np.ndarray:
    """相 B 为半径 r 的圆柱：体积内到界面 ≤ ξ 的比例（ξ<r）。"""
    out = np.ones_like(r_nm, dtype=float)
    m = xi_nm < r_nm
    out[m] = 1.0 - (1.0 - xi_nm[m] / r_nm[m]) ** 2
    return out


def slab_f(xi_nm: np.ndarray, t_nm: np.ndarray) -> np.ndarray:
    """单面涂层（只有一侧是 A）：f = min(1, ξ/t)。"""
    return np.minimum(1.0, xi_nm / t_nm)


# ---------------------------------------------------------------- 图拓扑

BASIS = {
    "sc": (np.array([[0.0, 0, 0]]), 1.0, 6),
    "bcc": (np.array([[0.0, 0, 0], [0.5, 0.5, 0.5]]), math.sqrt(3) / 2, 8),
    "fcc": (np.array([[0.0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]),
            math.sqrt(2) / 2, 12),
    "diamond": (np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0],
                          [.25, .25, .25], [.25, .75, .75], [.75, .25, .75], [.75, .75, .25]]),
                math.sqrt(3) / 4, 4),
}


def cluster(kind: str, n: int = 3):
    b, nn, _z = BASIS[kind]
    pts = []
    for c in itertools.product(range(n), repeat=3):
        for x in b:
            pts.append(x + np.array(c, dtype=float))
    pts = np.array(pts)
    _, idx = np.unique(np.round(pts, 8), axis=0, return_index=True)
    pts = pts[np.sort(idx)]
    adj = defaultdict(list)
    for i in range(len(pts)):
        dist = np.linalg.norm(pts - pts[i], axis=1)
        for j in np.where(np.abs(dist - nn) < 1e-6)[0]:
            adj[i].append(int(j))
    return pts, adj


def girth_cycles(pts, adj):
    edges = set()
    for u in adj:
        for v in adj[u]:
            edges.add((min(u, v), max(u, v)))
    out = []
    for (u, v) in edges:
        prev = {u: None}
        q = deque([u])
        while q:
            x = q.popleft()
            if x == v:
                break
            for y in adj[x]:
                if (min(x, y), max(x, y)) == (u, v):
                    continue
                if y not in prev:
                    prev[y] = x
                    q.append(y)
        if v in prev:
            path = [v]
            while path[-1] != u:
                path.append(prev[path[-1]])
            out.append(path[::-1])
    return out


def topology() -> dict:
    res = {}
    for kind in ["sc", "bcc", "fcc", "diamond"]:
        pts, adj = cluster(kind, 3)
        cyc = girth_cycles(pts, adj)
        if not cyc:
            continue
        L = min(len(c) for c in cyc)
        same = [c for c in cyc if len(c) == L]
        uniq = {}
        for c in same:
            key = min(tuple(c), tuple([c[0]] + c[:0:-1]))
            uniq.setdefault(key, c)
        areas = []
        for c in list(uniq.values())[:60]:
            pos = pts[c]
            A = 0.5 * np.sum(np.cross(pos, np.roll(pos, -1, axis=0)), axis=0)
            bl = np.linalg.norm(pos[1] - pos[0])
            areas.append(float(np.linalg.norm(A) / bl ** 2))
        V = len(BASIS[kind][0])
        z = BASIS[kind][2]
        E_cell = V * z // 2   # 每原胞键数 = V·z/2（无限格，不受有限团簇边界影响）
        res[kind] = {
            "V_cell": V,
            "E_cell": E_cell,
            "z": z,
            "beta1_cell": E_cell - V + 1,
            "girth": L,
            "A_vec_over_l2_min": float(np.min(areas)),
            "A_vec_over_l2_max": float(np.max(areas)),
            "n_shortest_rings": len(uniq),
        }
    return res


def lp_table(topo: dict) -> list:
    """Little–Parks 场周期：ΔB = Φ₀ / |A_vec|，A 由周期 a 与 l/a 换算。"""
    l_over_a = {"sc": 1.0, "bcc": math.sqrt(3) / 2, "fcc": math.sqrt(2) / 2,
                "diamond": math.sqrt(3) / 4, "honeycomb": 1.0}
    rows = []
    for kind, lf in l_over_a.items():
        if kind not in topo:
            continue
        for a_nm in [50.0, 100.0, 200.0, 300.0]:
            l_nm = lf * a_nm
            A_nm2 = topo[kind]["A_vec_over_l2_max"] * l_nm ** 2
            A_m2 = A_nm2 * 1e-18
            rows.append({"lattice": kind, "period_nm": a_nm, "bond_nm": round(l_nm, 2),
                         "A_nm2": round(A_nm2, 1), "dB_T": round(PHI0 / A_m2, 4)})
    return rows


# ---------------------------------------------------------------- 窗口

def xi_2(tc_k: float) -> list:
    out = []
    for vf in VF:
        xi = HBAR * vf / (math.pi * 1.76 * KB * tc_k)
        out.append(2.0 * xi * 1e9)
    return [round(x, 1) for x in out]


def windows() -> dict:
    return {str(tc): {"two_xi_nm": xi_2(tc)} for tc in [10, 20, 50, 100, 300]}


def fabrication() -> dict:
    """外部工艺的特征尺度（F，量级）。"""
    return {
        "ALD 保形涂层": [1.0, 10.0],
        "去合金纳米多孔金属": [5.0, 50.0],
        "嵌段共聚物自组装": [10.0, 50.0],
        "双光子光刻骨架": [100.0, 300.0],
        "电子束光刻骨架": [20.0, 200.0],
    }


# ---------------------------------------------------------------- 核验

def percolation_check() -> dict:
    """三维简立方位点渗流的跨越概率（L=48、每点 120 样本、固定种子）。"""
    from scipy import ndimage
    rng = np.random.default_rng(11)

    def span(L, p):
        occ = rng.random((L, L, L)) < p
        lab, n = ndimage.label(occ)
        if n == 0:
            return False
        for ax in range(3):
            a = np.moveaxis(lab, ax, 0)
            if (set(np.unique(a[0])) & set(np.unique(a[-1]))) - {0}:
                return True
        return False

    grid = [0.29, 0.30, 0.31, 0.3116, 0.32, 0.33]
    out = {}
    for p in grid:
        out[str(p)] = float(np.mean([span(48, p) for _ in range(120)]))
    return {"L": 48, "n_samples": 120, "span_prob": out,
            "textbook_pc": 0.3116, "note": "跨越判据（任一对相对面由同一团簇连通）"}


def bicontinuity_check() -> dict:
    """gyroid 两相在 2×2×2 平铺中的最大连通块占比。"""
    from scipy import ndimage
    n = 96
    x = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    F = np.sin(X) * np.cos(Y) + np.sin(Y) * np.cos(Z) + np.sin(Z) * np.cos(X)
    out = {}
    for name, mask in [("F>0", F > 0), ("F<0", F < 0)]:
        big = np.tile(mask, (2, 2, 2))
        lab, ncomp = ndimage.label(big)
        sizes = np.bincount(lab.ravel())[1:]
        out[name] = {"components": int(ncomp),
                     "largest_fraction": float(sizes.max() / big.sum())}
    return out


# ---------------------------------------------------------------- 图

def make_figure(gy: dict, win: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["Arial Unicode MS", "Songti SC", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.6))

    # (a) f(ξ) 三条曲线：平面、圆柱、gyroid
    ax = axes[0]
    rmax = gy["max_dist_over_period"]
    # gyroid: 从 f_table 反推 xi/rmax -> f
    fr = [r["xi_over_rmax"] for r in gy["f_table"]]
    ff = [r["f"] for r in gy["f_table"]]
    ax.plot(fr, ff, "o-", label="gyroid (numeric)", color="#1f77b4")
    xs = np.linspace(0.05, 1.0, 100)
    ax.plot(xs, np.minimum(1.0, 2.0 * xs * rmax / (2.0 * rmax)), "--",
            label="planar slab (2ξ/d)", color="#d62728")
    ax.plot(xs, 1.0 - (1.0 - xs * rmax / (2.0 * rmax)) ** 2, ":",
            label="cylinder (r=d/2)", color="#2ca02c")
    ax.set_xlabel(r"$\xi / r_{\max}$   ($r_{\max}=$ half thickness)")
    ax.set_ylabel(r"$f$  (volume fraction within $\xi$)")
    ax.set_xlim(0, 1.02)
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=8)
    ax.set_title("(a) 局部厚度判据：f=1 当 ξ ≥ r_max", fontsize=9)

    # (b) Little–Parks 场周期
    ax = axes[1]
    topo = topo_global
    l_over_a = {"sc": 1.0, "bcc": math.sqrt(3) / 2, "fcc": math.sqrt(2) / 2,
                "diamond": math.sqrt(3) / 4}
    for kind, lf in l_over_a.items():
        if kind not in topo:
            continue
        a = np.linspace(40, 320, 120)
        A = topo[kind]["A_vec_over_l2_max"] * (lf * a) ** 2 * 1e-18
        ax.plot(a, PHI0 / A, label=kind)
    ax.set_xlabel("scaffold period a (nm)")
    ax.set_ylabel(r"$\Delta B$ (T)")
    ax.set_yscale("log")
    ax.set_title(r"(b) Little–Parks: $\Delta B=\Phi_0/|A_{\rm vec}|$", fontsize=9)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=160)
    plt.close(fig)


topo_global: dict = {}


def main() -> None:
    global topo_global
    gy = gyroid_geometry(160)
    topo = topology()
    topo_global = topo
    lp = lp_table(topo)
    win = windows()
    fab = fabrication()
    perc = percolation_check()
    bicon = bicontinuity_check()

    # 曲率对界面模的移动（量级）：ω ~ v_s/R
    curv = []
    for R_nm in [20.0, 50.0, 100.0]:
        for vs in [5e3, 1e4, 2e4]:
            dE_meV = HBAR * vs / (R_nm * 1e-9) / 1.602176634e-22
            curv.append({"R_nm": R_nm, "v_s_m_s": vs,
                         "dE_meV": round(dE_meV, 4),
                         "dT_K": round(dE_meV / 8.617333e-2, 2)})

    payload = {
        "geometry": {
            "gyroid": gy,
            "planar": {"S_over_V": "1/d_B", "f": "min(1, 2ξ/d_B)"},
            "cylinder": {"S_over_V": "2φ_B/r", "f": "1-(1-ξ/r)^2"},
            "single_side_coating": {"f": "min(1, ξ/t)"},
            "strut_network": {"S_over_V": "4φ_s/D"},
        },
        "topology": topo,
        "little_parks": lp,
        "windows_2xi_nm": win,
        "fabrication_nm": fab,
        "percolation_check": perc,
        "bicontinuity_check": bicon,
        "curvature_mode_shift": curv,
        "constants": {"Phi0_Wb": PHI0, "vf_m_s": list(VF)},
    }
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2)

    make_figure(gy, win)

    print("=" * 72)
    print("gyroid: S/V = %.3f /a (analytic 3.09/a) ; phi_B = %.3f ; thickness = %.3f a"
          % (gy["S_over_V_per_period"], gy["phi_B"], gy["thickness_over_period"]))
    print("f(ξ/rmax):", [(r["xi_over_rmax"], round(r["f"], 4)) for r in gy["f_table"]])
    print("-" * 72)
    print("topology (per cell):")
    for k, v in topo.items():
        print("  %-9s V=%d E=%d beta1=%2d girth=%d |A|/l^2=%.3f..%.3f"
              % (k, v["V_cell"], v["E_cell"], v["beta1_cell"], v["girth"],
                 v["A_vec_over_l2_min"], v["A_vec_over_l2_max"]))
    print("-" * 72)
    print("2ξ (nm):", win)
    print("-" * 72)
    print("Little-Parks ΔB(T):")
    for r in lp:
        if r["period_nm"] in (100.0, 300.0):
            print("  %-9s a=%5.0f nm  A=%9.1f nm^2  ΔB=%.4f T"
                  % (r["lattice"], r["period_nm"], r["A_nm2"], r["dB_T"]))
    print("-" * 72)
    print("-" * 72)
    print("percolation SC site:", perc["span_prob"])
    print("gyroid bicontinuity:", bicon)
    print("-" * 72)
    print("curvature mode shift (meV):",
          [(c["R_nm"], c["v_s_m_s"], c["dE_meV"]) for c in curv if c["R_nm"] == 50.0])
    print("saved:", OUT_JSON)
    print("saved:", OUT_PNG)


if __name__ == "__main__":
    main()
