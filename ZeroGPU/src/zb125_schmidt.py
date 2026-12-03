#!/usr/bin/env python3
"""Zb125：解析 Schmidt 顺序（不数值正交化）的 21 构型 FCI。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb121_analytic5 import OV6
from zb115_2s import Tgrid, OV
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def run(R=1.6, n_tei=400000):
    O6=OV6(R,n=6000)
    O_,V=OV(R); T=Tgrid(R); H=T+V
    S=O6[0,1]; S2=O6[4,5]; Sp=O6[2,3]
    def g(i,j): return {(i,1/math.sqrt(2*(1+S))),(j,1/math.sqrt(2*(1+S)))}
    # start vectors (6 dims)
    vecs=[]
    # sigma_g: 1s, 2p, 2s
    v=np.zeros(6); v[0]=v[1]=1/math.sqrt(2*(1+S)); vecs.append(v)
    v=np.zeros(6); v[2]=v[3]=1/math.sqrt(2*(1+Sp)); vecs.append(v)
    v=np.zeros(6); v[4]=v[5]=1/math.sqrt(2*(1+S2)); vecs.append(v)
    # sigma_u
    v=np.zeros(6); v[0]=1/math.sqrt(2*(1-S)); v[1]=-1/math.sqrt(2*(1-S)); vecs.append(v)
    v=np.zeros(6); v[2]=1/math.sqrt(2*(1-Sp)); v[3]=-1/math.sqrt(2*(1-Sp)); vecs.append(v)
    v=np.zeros(6); v[4]=1/math.sqrt(2*(1-S2)); v[5]=-1/math.sqrt(2*(1-S2)); vecs.append(v)
    # Gram-Schmidt in order (analytic, no eigh)
    C=[]
    for v in vecs:
        for u in C:
            v=v-u*(u@O6@v)
        nrm=math.sqrt(max(v@O6@v,1e-12))
        v=v/nrm
        C.append(v)
    C=np.array(C).T  # 6x6
    Op=C.T@O6@C
    hp=C.T@H@C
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
                        tot+=C[i,p]*C[j,q]*C[k,r]*C[l,s]*get(i,j,k,l)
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
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),"Omin":round(float(np.linalg.eigvalsh(Op)[0]),4)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb125_schmidt.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
