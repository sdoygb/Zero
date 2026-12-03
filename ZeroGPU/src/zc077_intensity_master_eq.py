#!/usr/bin/env python3
"""A3 净强度主方程：I = (1-M)^{-1} P，在 CASMI holdout 上对照概率排序。

- P：母离子 → 1-cut 碎片的生成强度（桥 τ 归一）；
- M：1-cut 碎片 → 再碎裂碎片的条件概率（子图桥 τ' 归一）；
- 解 I 后与观测强度比 Spearman/top-N；对照 = frag_chain.fragments 的概率排序。
"""
import sys
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/Users/oygb/Downloads/Zero261114/src")
from frag_chain import graph, density, bond_orders, bridges, components, fragments  # noqa: E402

THETA = 0.122
TOL = 0.01
MAXP = 120          # 最多跑多少谱
MAXPEAK = 400       # 观测峰上限（成本）
MAXEDGE = 70

ROOT = Path("/Users/oygb/Downloads/Zero")
OUT = ROOT / "ZeroGPU/results/zc077_intensity_master_eq.json"


def round_mz(m):
    return round(float(m) * 100) / 100


def master_equation(smi):
    g = graph(smi)
    if g is None:
        return None
    n, syms, edges, A, w = g
    if len(edges) > MAXEDGE:
        return None
    lam, vec, occ = density(A, n)
    p, Pvv = bond_orders(n, edges, vec, occ)
    vstar = int(np.argmax(Pvv))
    br = bridges(n, edges)
    # 可断桥：单键、非芳香
    bl = [k for k, e in enumerate(edges)
          if (e[0], e[1]) in br and e[2] == 1.0 and not e[3]]
    if not bl:
        return None
    tau = {k: math.exp(-THETA * abs(p.get((edges[k][0], edges[k][1]), 0.0))) for k in bl}
    Z = sum(tau.values())
    tau = {k: v / Z for k, v in tau.items()}

    # 1-cut 碎片（含 v* 的分量）
    P = {}
    comp1 = {}   # k -> (nodes, mz)
    for k in bl:
        e = edges[k]
        comps = components(n, edges, (e[0], e[1]))
        side = [c for c in comps if vstar in c]
        if not side:
            continue
        nodes = side[0]
        mz = round_mz(w[nodes].sum() + 1.00727646688)
        P[mz] = P.get(mz, 0.0) + tau[k]
        comp1[k] = (set(nodes), mz)

    # M：每个 1-cut 碎片内部再找桥，断后取含 v* 的子分量
    M = {}
    for k, (nodes, mz_g) in comp1.items():
        se = [e for e in edges if e[0] in nodes and e[1] in nodes]
        if len(se) < 2:
            continue
        br2 = bridges(n, se)
        cand = [e for e in se if (e[0], e[1]) in br2 and e[2] == 1.0 and not e[3]]
        if not cand:
            continue
        t2 = {i: math.exp(-THETA * abs(p.get((se[i][0], se[i][1]), 0.0))) for i in range(len(cand))}
        Z2 = sum(t2.values())
        for i, e in enumerate(cand):
            comps = components(n, se, (e[0], e[1]))
            side = [c for c in comps if vstar in c]
            if not side:
                continue
            mz_f = round_mz(w[side[0]].sum() + 1.00727646688)
            if mz_f == mz_g:
                continue
            M[(mz_f, mz_g)] = M.get((mz_f, mz_g), 0.0) + t2[i] / Z2

    idx = {m: i for i, m in enumerate(sorted(set(list(P) + [a for a, _ in M] + [b for _, b in M])))}
    N = len(idx)
    if N == 0:
        return None
    Mmat = np.zeros((N, N))
    pvec = np.zeros(N)
    for m, v in P.items():
        pvec[idx[m]] += v
    for (a, b), v in M.items():
        Mmat[idx[a], idx[b]] += v
    try:
        I = np.linalg.solve(np.eye(N) - Mmat, pvec)
    except np.linalg.LinAlgError:
        I = np.linalg.lstsq(np.eye(N) - Mmat, pvec, rcond=None)[0]
    I = np.maximum(I, 0)
    return list(idx.keys()), I


def metrics(pred_mz, pred_i, obs_mz, obs_i):
    """在匹配峰上算 Spearman 与 top-10 覆盖。"""
    order = np.argsort(-pred_i)
    top = [pred_mz[j] for j in order[:10]]
    obs = set(round_mz(m) for m in obs_mz)
    cov = sum(1 for m in top if m in obs) / max(len(top), 1)
    # 匹配
    pairs = []
    for j in order:
        m = pred_mz[j]
        k = np.argmin(np.abs(obs_mz - m))
        if abs(obs_mz[k] - m) <= TOL:
            pairs.append((pred_i[j], obs_i[k]))
    if len(pairs) < 3:
        return None, cov
    a = np.array([x for x, _ in pairs]); b = np.array([y for _, y in pairs])
    ra = pd.Series(a).rank().values; rb = pd.Series(b).rank().values
    rho = float(np.corrcoef(ra, rb)[0, 1]) if ra.std() > 0 and rb.std() > 0 else 0.0
    return rho, cov


def main():
    df = pd.read_parquet(ROOT / "_staging/casmi/holdout/test_spectra.parquet")
    df = df[df["num_peaks"].between(20, MAXPEAK)].head(MAXP)
    rows = []
    for r in df.itertuples():
        mz = np.asarray(r.mzs, float); it = np.asarray(r.intensities, float)
        k = np.isfinite(mz) & np.isfinite(it) & (it > 0)
        mz, it = mz[k], it[k]
        if len(mz) < 5:
            continue
        res = master_equation(r.smiles)
        if res is None:
            continue
        pmz, pi = res
        # 概率对照
        ions = fragments(r.smiles, "pos")
        if ions:
            c_mz = [round_mz(m) for m, _ in ions]; c_i = np.array([w for _, w in ions])
            rho_c, cov_c = metrics(c_mz, c_i, mz, it)
        else:
            rho_c, cov_c = None, 0.0
        rho_m, cov_m = metrics(pmz, pi, mz, it)
        rows.append(dict(rho_master=rho_m, rho_prob=rho_c, cov_master=cov_m, cov_prob=cov_c))
        print(f"{r.smiles[:28]:28s} peaks={len(mz):4d} rho_m={rho_m} rho_p={rho_c} cov={cov_m:.2f}/{cov_c:.2f}")

    def mean(key):
        v = [x[key] for x in rows if x[key] is not None]
        return float(np.mean(v)) if v else None
    out = dict(n=len(rows),
               mean_rho_master=mean("rho_master"), mean_rho_prob=mean("rho_prob"),
               mean_cov_master=mean("cov_master"), mean_cov_prob=mean("cov_prob"))
    print("\n", out)
    OUT.write_text(json.dumps(out, indent=2))
    print("落盘", OUT)


if __name__ == "__main__":
    main()
