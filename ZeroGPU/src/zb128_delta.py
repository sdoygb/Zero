#!/usr/bin/env python3
"""Zb128：用精确 4f 系数算 2s 的微扰 ΔE。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb115_2s import OV, Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

CONFIGS=[(1,1),(2,2),(3,3),(4,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
C4F=[-0.296,-0.462,0.004,-0.063,-0.725,-0.143,0.258,-0.078,0.272,0.037]

def run(R=1.6, n_tei=500000):
    O,V=OV(R); T=Tgrid(R); H=T+V
    def get(i,j,k,l):
        a=math.sqrt(alpha_for(i,j,R)*alpha_for(k,l,R))
        return tei6_single(R,i,j,k,l,n=n_tei,alpha=a)
    def coeff(c):
        i,j=c
        return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
    # psi4f = sum c_ab |ab>
    def elem(y,z,i,k):
        return H[y-1,i-1]*O[z-1,k-1]+H[z-1,k-1]*O[y-1,i-1]+get(y,i,z,k)
    # Phi_2s: (i,5) or (i,6), i=1..4 (2s=5/6)
    E4=-1.1498
    terms=[]
    for (y,z),c in zip(CONFIGS,C4F):
        for i in [1,2,3,4]:
            for s in [5,6]:
                # <(y,z)|H|(i,s)> with c_i=1 (unnormalized)
                m=elem(y,z,i,s)
                # E of (i,s)
                Ei=H[i-1,i-1]+H[s-1,s-1]+get(i,i,s,s)+1/R
                de=m*m/(E4-Ei) if E4-Ei<0 else 0
                terms.append((c*m,de,c,i,s,m,Ei))
    dE=sum(t[1] for t in terms)
    return {"dE_Ha":round(dE,5),"dE_eV":round(dE*27.2114,2),
            "max_term":round(max(abs(t[1]) for t in terms),5)}

if __name__=="__main__":
    out=run(1.6)
    print(out)
    with open("ZeroGPU/results/zb128_delta.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
