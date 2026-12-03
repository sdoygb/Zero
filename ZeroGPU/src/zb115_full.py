#!/usr/bin/env python3
"""Zb115：H2 的 6 函数（1s+2p+2s）21 构型 FCI，O/V 椭球、T 网格、tei 椭球 6D。"""
import json, math
import numpy as np
import sys
sys.path.insert(0,'ZeroGPU/src')
from zb116_tei6d import tei6, ph, sphp
from zb115_2s import OV, Tgrid

CONFIGS=[(i,j) for i in range(1,7) for j in range(i,7)]
def coeff(c):
    i,j=c
    return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
def get(tab,i,j,k,l):
    p=tuple(sorted((i,j))); q=tuple(sorted((k,l)))
    return tab[tuple(sorted([p,q]))]

def ci(O,H,tab,R):
    Ho=np.zeros((21,21)); Oo=np.zeros((21,21))
    for a,ca in enumerate(CONFIGS):
        cA=coeff(ca)
        for b,cb in enumerate(CONFIGS):
            cB=coeff(cb); hh=0.0; oo=0.0
            for (i,j),va in cA.items():
                for (k,l),vb in cB.items():
                    hh+=va*vb*(H[i-1,k-1]*O[j-1,l-1]+H[j-1,l-1]*O[i-1,k-1]+get(tab,i,k,j,l))
                    oo+=va*vb*O[i-1,k-1]*O[j-1,l-1]
            Ho[a,b]=hh+oo/R; Oo[a,b]=oo
    l,U=np.linalg.eigh(Oo); S=U@np.diag(1/np.sqrt(np.maximum(l,1e-12)))@U.T
    w=np.linalg.eigvalsh(S@Ho@S)
    return float(w[0])

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        O,V=OV(R); T=Tgrid(R); H=T+V
        tab=tei6(R, n=1500000)
        E=ci(O,H,tab,R)
        out[str(R)]={"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),
                     "check_11":round(tab[((1,1),(1,1))],4)}
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb115_full.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
