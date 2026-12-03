#!/usr/bin/env python3
"""Zb118：6 函数 Löwdin 正交化（5 维）后的 15 构型 FCI。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb115_2s import OV, Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def run(R=1.6, n_tei=800000):
    O,V=OV(R); T=Tgrid(R); H=T+V
    w,U=np.linalg.eigh(O)
    keep=[i for i in range(6) if w[i]>0.02]
    X=U[:,keep]@np.diag(1/np.sqrt(w[keep]))
    n=len(keep)
    # tei table (6D) for 6 functions
    T6={}
    for i in range(6):
        for j in range(i,6):
            for k in range(6):
                for l in range(k,6):
                    key=tuple(sorted([tuple(sorted((i+1,j+1))),tuple(sorted((k+1,l+1)))]))
                    if key in T6: continue
                    a=math.sqrt(alpha_for(i+1,j+1,R)*alpha_for(k+1,l+1,R))
                    T6[key]=tei6_single(R,i+1,j+1,k+1,l+1,n=n_tei,alpha=a)
    # transform: h' = X^T h X ; tei'(pq|rs) = sum X X X X tei
    hp=X.T@H@X
    def tei_p(p,q,r,s):
        tot=0.0
        for i in range(6):
            for j in range(6):
                for k in range(6):
                    for l in range(6):
                        key=tuple(sorted([tuple(sorted((i+1,j+1))),tuple(sorted((k+1,l+1)))]))
                        tot+=X[i,p]*X[j,q]*X[k,r]*X[l,s]*T6[key]
        return tot
    # 15 configs in 5-dim orthogonal basis
    CONFIGS=[(i,j) for i in range(n) for j in range(i,n)]
    def coeff(c):
        i,j=c
        return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
    m=len(CONFIGS); Ho=np.zeros((m,m)); Oo=np.zeros((m,m))
    for a,ca in enumerate(CONFIGS):
        for b,cb in enumerate(CONFIGS):
            hh=0.0; oo=0.0
            for (i,j),va in coeff(ca).items():
                for (k,l),vb in coeff(cb).items():
                    hh+=va*vb*(hp[i,k]*(1.0 if j==l else 0.0)+hp[j,l]*(1.0 if i==k else 0.0)+tei_p(i,k,j,l))
                    oo+=va*vb*((1.0 if i==k else 0.0)*(1.0 if j==l else 0.0))
            Ho[a,b]=hh+oo/R; Oo[a,b]=oo
    E=float(np.linalg.eigvalsh(Ho)[0])
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),"n_keep":n}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb118_lowdin.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
