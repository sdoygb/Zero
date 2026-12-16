#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd079_dt_fe_cu.py — 从 Zc036 的键级/键深算 Fe/Cu 的 D/t，
检验 (D/t)² 是否能给出 g_Fe/g_Cu ≈ 3.47（5.78 倍所需）。"""
import json, os
import numpy as np

ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd079_dt_fe_cu.json")

def cluster(kind, a):
    """返回 fcc/bcc 近邻簇的原子位置（以 a 为单位）。"""
    pts = []
    if kind == "fcc":
        base = [(0,0,0),(0.5,0.5,0),(0.5,0,0.5),(0,0.5,0.5)]
        for sx in (-1,0,1):
            for sy in (-1,0,1):
                for sz in (-1,0,1):
                    for b in base:
                        pts.append((b[0]+sx, b[1]+sy, b[2]+sz))
    else:
        for sx in (-1,0,1):
            for sy in (-1,0,1):
                for sz in (-1,0,1):
                    pts.append((sx,sy,sz))          # 体心
                    pts.append((sx+0.5,sy+0.5,sz+0.5))  # 角
    pts = np.array(pts)
    # 中心原子 = 原点，取最近邻壳
    d = np.linalg.norm(pts, axis=1)
    d = d[d > 1e-6]
    return a*np.sort(d)

def huckel_p(nn_dist, on_site, beta):
    """用一个中心原子 + 近邻壳的 Hückel 模型：占据数取元素的 s+d 电子，
    返回中心原子与近邻的平均键级（每键）。"""
    n = 1 + len(nn_dist)
    H = np.zeros((n, n))
    H[0,0] = on_site[0]
    for i in range(1, n): H[i,i] = on_site[1]
    for i in range(1, n):
        H[0,i] = H[i,0] = beta
    w, v = np.linalg.eigh(H)
    occ = n//2
    P = 2*v[:, :occ] @ v[:, :occ].T
    return float(np.mean([P[0,i] for i in range(1, n)])) if n > 1 else 0.0

# Cu: fcc a=3.615 Å，d10s1（s 带 1 电子/原子），近邻 12
# Fe: bcc a=2.866 Å，d6s2（d 带 6 电子/原子），近邻 8
d_cu = cluster("fcc", 3.615)
d_fe = cluster("bcc", 2.866)
nn_cu = d_cu[:12]; nn_fe = d_fe[:8]
p_cu = huckel_p(nn_cu, (0.0, 0.0), -1.0)
p_fe = huckel_p(nn_fe, (0.0, 0.0), -1.0)
Dt_cu = 2*p_cu; Dt_fe = 2*p_fe
out = {"meta": {"nn_Cu": round(float(nn_cu[0]),3), "nn_Fe": round(float(nn_fe[0]),3),
                "p_Cu": round(p_cu,4), "p_Fe": round(p_fe,4),
                "Dt_Cu": round(Dt_cu,4), "Dt_Fe": round(Dt_fe,4),
                "Dt_ratio": round(Dt_fe/Dt_cu,3) if Dt_cu else None,
                "g_ratio_from_Dt": round((Dt_fe/Dt_cu)**2,3) if Dt_cu else None,
                "needed_g_ratio": 3.47,
                "note": "D/t=2p；g ∝ D/t；g 比 = (D/t 比)^2（Zc035 λ=C(D/t)²）"}}
json.dump(out, open(OUT,"w"), ensure_ascii=False, indent=1)
print(json.dumps(out, ensure_ascii=False, indent=1))
print("saved", OUT)
