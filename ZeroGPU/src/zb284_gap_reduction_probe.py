#!/usr/bin/env python3
"""N=6 asymmetric C_L graph probe: true double-copy gap and kappa ratio.

Builds H+ (a=32), two-copy operator space (D=1024), P (C-total dephasing,
diagonal in Z-pair basis) and Q (B-total dephasing, X-basis blocks).
Reports power-iteration gap and gradient-ascent lower bound on the Zb283 ratio.
Run: python3 _staging/qaoa_gap_probe_n6.py
"""
import networkx as nx
import numpy as np
import time

N = 6
G = None
for H in nx.graph_atlas_g():
    if H.number_of_nodes() == N and nx.is_connected(H):
        aut = sum(1 for _ in nx.algorithms.isomorphism.GraphMatcher(H, H).isomorphisms_iter())
        if aut == 1:
            G = H
            break
edges = sorted(G.edges())
full = (1 << N) - 1
a = 1 << (N - 1)

Cdiag = np.array([sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
                  for x in range(a)], dtype=float)
B = np.zeros((a, a), dtype=float)
for x in range(a):
    for i in range(N):
        y = x ^ (1 << i)
        if (y >> (N - 1)) & 1:
            y ^= full
        B[y, x] += 1
U = np.zeros((a, a), dtype=float)
for x in range(a):
    U[x ^ 1, x] = 1

D = a * a
C2 = (Cdiag[:, None] + Cdiag[None, :]).ravel()
B2 = np.kron(B, np.eye(a)) + np.kron(np.eye(a), B)
U2 = np.kron(U, U)
maskP = (C2[:, None] == C2[None, :])

w, V = np.linalg.eigh(B2)
uniq, groups = [], []
for idx, val in enumerate(w):
    for gi, u in enumerate(uniq):
        if abs(val - u) < 1e-6:
            groups[gi].append(idx)
            break
    else:
        uniq.append(val)
        groups.append([idx])

def applyP(Y):
    return Y * maskP

def applyQ(Y):
    Z = V.T @ Y @ V
    M = np.zeros_like(Z)
    for g in groups:
        idx = np.array(g)
        M[np.ix_(idx, idx)] = Z[np.ix_(idx, idx)]
    return V @ M @ V.T

Swap = np.zeros((D, D), float)
for i in range(a):
    for j in range(a):
        Swap[i * a + j, j * a + i] = 1
Qr, _ = np.linalg.qr(np.column_stack([np.eye(D).ravel(), Swap.ravel()]))

def projR(Y):
    return (Qr @ (Qr.T @ Y.ravel())).reshape(D, D)

rng = np.random.default_rng(0)
Y = rng.normal(size=(D, D))
Y = applyP(Y); Y -= projR(Y); Y /= np.linalg.norm(Y)
for it in range(30):
    Y = applyP(applyQ(Y))
    Y -= projR(Y)
    nrm = np.linalg.norm(Y)
    Y /= nrm
gap = 1 - nrm
print("N=6 edges", edges)
print("estimated true gap g ~", gap)

# gradient ascent of ||(U Y U - Y)|| / ||(I-Q)Y|| over imP ∩ R^perp
Y = rng.normal(size=(D, D))
Y = applyP(Y); Y -= projR(Y); Y /= np.linalg.norm(Y)
best = 0.0
for it in range(40):
    Z = applyQ(Y)
    E = Y - Z
    UY = U2 @ Y @ U2
    Nres = UY - Y
    num = np.vdot(Nres, Nres).real
    den = np.vdot(E, E).real
    ratio = np.sqrt(num / den)
    best = max(best, ratio)
    g = (U2 @ Nres @ U2 - Nres) / den - num * E / (den * den)
    g = applyP(g); g -= projR(g)
    gn = np.linalg.norm(g)
    if gn < 1e-9:
        break
    Y = Y + 0.05 * g / gn
    Y = applyP(Y); Y -= projR(Y); Y /= np.linalg.norm(Y)
print("ratio lower bound", best, "=> kappa >=", best / 2)
import json
out={"N": N, "edges": edges, "gap_estimate": gap, "ratio_lower_bound": best, "kappa_lower_bound": best / 2}
with open("/Users/oygb/Downloads/Zero/ZeroGPU/results/zb284_gap_reduction_probe.json", "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
