#!/usr/bin/env python3
"""从数值矩阵元反推 K(beta1,beta2) 的精确三角多项式：entry = i D K e^{-i gamma2 d}（Δ=2D，环图）。"""
import numpy as np, sys
sys.path.insert(0,'/Users/oygb/Downloads/Zero/ZeroGPU/src')
import networkx as nx
from qaoa_sweetspot_scan import cost_vec
from front_gamma1_qd import build_ops

N=8; D=2; C=cost_vec(N,sorted(nx.cycle_graph(N).edges()))
s=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1); idx=np.arange(2**N)
j=0; k=idx^(1<<j)
# pick a configuration with dC=4
dC=C[k]-C
cand=np.where(dC==4)[0]
s0=cand[0]
g2=1.3; d=dC[s0]
def entry(b1,b2):
    O=build_ops(N,C,b1,g2,b2)
    return O[k[s0],s0]
def Kof(b1,b2):
    return entry(b1,b2)*np.exp(1j*g2*d)/(1j*D)
B1=np.linspace(0,2*np.pi,13,endpoint=False)
B2=np.linspace(0,2*np.pi,13,endpoint=False)
def basis(b):
    c,s=np.cos(2*b),np.sin(2*b)
    return [c*c,c*s,s*s]
rows=[]; ys=[]
for b1 in B1:
    for b2 in B2:
        f=basis(b1); g=basis(b2)
        rows.append([a*b for a in f for b in g])
        ys.append(Kof(b1,b2))
A=np.array(rows); y=np.array(ys)
coef,res,_,_=np.linalg.lstsq(A,y,rcond=None)
pred=A@coef
print("fit residual max:",np.abs(pred-y).max())
labs=['c1^2','c1s1','s1^2']; labs2=['c2^2','c2s2','s2^2']
for i,l in enumerate(labs):
    for kk,l2 in enumerate(labs2):
        c=coef[i*3+kk]
        if abs(c)>1e-6: print(f"K: {l}*{l2}: {c.real:+.6f}{c.imag:+.6f}i")
