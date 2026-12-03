#!/usr/bin/env python3
"""Zb119：对称性适配 MO 基（σg/σu 分块）的 15 构型 FCI。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb115_2s import OV, Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def run(R=1.6, n_tei=400000):
    O,V=OV(R); T=Tgrid(R); H=T+V
    S=math.exp(-R)*(1+R+R*R/3)
    # MO coefficients: functions 1s_a,1s_b,2p_a,2p_b,2s_a,2s_b
    def sig(i,j,sgn): return {i:1/math.sqrt(2*(1+sgn*S)), j:sgn/math.sqrt(2*(1+sgn*S))}
    # 6 MOs: (1s_g,1s_u),(2p_g,2p_u),(2s_g,2s_u)
    C=np.zeros((6,6))
    for k,(i,j) in enumerate([(0,1),(2,3),(4,5)]):
        for idx,val in sig(i,j,1).items(): C[idx,k]=val
        for idx,val in sig(i,j,-1).items(): C[idx,3+k]=val
    # orthogonalize C (should be orthogonal already up to normalization/overlap)
    w,U=np.linalg.eigh(C.T@O@C)
    X=C@U@np.diag(1/np.sqrt(np.maximum(w,1e-6)))
    hp=X.T@H@X
    T6={}
    def get(i,j,k,l):
        key=tuple(sorted([tuple(sorted((i+1,j+1))),tuple(sorted((k+1,l+1)))]))
        if key not in T6:
            a=math.sqrt(alpha_for(i+1,j+1,R)*alpha_for(k+1,l+1,R))
            T6[key]=tei6_single(R,i+1,j+1,k+1,l+1,n=n_tei,alpha=a)
        return T6[key]
    def T4(p,q,r,s):
        tot=0
        for i in range(6):
            for j in range(6):
                for k in range(6):
                    for l in range(6):
                        tot+=X[i,p]*X[j,q]*X[k,r]*X[l,s]*get(i,j,k,l)
        return tot
    n=6; CONFIGS=[(i,j) for i in range(n) for j in range(i,n)]
    def coeff(c):
        i,j=c
        return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
    m=len(CONFIGS); Ho=np.zeros((m,m))
    for a,ca in enumerate(CONFIGS):
        for b,cb in enumerate(CONFIGS):
            hh=0
            for (i,j),va in coeff(ca).items():
                for (k,l),vb in coeff(cb).items():
                    hh+=va*vb*(hp[i,k]*(1.0 if j==l else 0.0)+hp[j,l]*(1.0 if i==k else 0.0)+T4(i,k,j,l))
            Ho[a,b]=hh
    E=float(np.linalg.eigvalsh(Ho)[0])+1/R
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb119_mo.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
