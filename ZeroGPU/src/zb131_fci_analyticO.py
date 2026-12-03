#!/usr/bin/env python3
"""Zb131：解析 O（6x6，精确）+ 5 维缩编的 6 函数 FCI。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb130_analyticO import overlap
from zb115_2s import Tgrid, OV
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def build_O(R):
    O=np.eye(6)
    pairs=[(0,1,'a','1s','b','1s'),(0,3,'a','1s','b','2p'),(0,5,'a','1s','b','2s'),
           (1,2,'b','1s','a','2p'),(1,4,'b','1s','a','2s'),
           (2,3,'a','2p','b','2p'),(2,5,'a','2p','b','2s'),
           (3,4,'b','2p','a','2s'),(4,5,'a','2s','b','2s')]
    for (i,j,c1,k1,c2,k2) in pairs:
        v=overlap(R,c1,k1,c2,k2); O[i,j]=O[j,i]=v
    return O

def run(R=1.6, n_tei=400000, cut=0.05):
    O=build_O(R)
    O_,V=OV(R); T=Tgrid(R); H=T+V
    w,U=np.linalg.eigh(O)
    keep=[i for i in range(6) if w[i]>cut]
    X=U[:,keep]@np.diag(1/np.sqrt(w[keep]))
    n=len(keep)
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
    CONFIGS=[(i,j) for i in range(n) for j in range(i,n)]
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
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),"n_keep":n,"Omin_kept":round(float(w[keep[0]]),4)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb131_fci_analyO.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
