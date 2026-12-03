#!/usr/bin/env python3
"""Zb115：6 函数（1s+2p+2s）21 构型 FCI（逐键 alpha 的 6D tei）。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
import zb116_tei6d as z
from zb115_2s import OV, Tgrid

RMEAN={1:1.5,2:1.5,3:5.0,4:5.0,5:6.0,6:6.0}
CONFIGS=[(i,j) for i in range(1,7) for j in range(i,7)]
def alpha_for(i,j,R):
    mu=(RMEAN[i]+RMEAN[j])/R
    return 1.0/max(mu-1,0.2)
def coeff(c):
    i,j=c
    return {(i,i):1.0} if i==j else {(i,j):1/math.sqrt(2),(j,i):1/math.sqrt(2)}
def tei_all(R,n=1200000):
    tab={}
    for i in range(6):
        for j in range(i,6):
            for k in range(6):
                for l in range(k,6):
                    key=tuple(sorted([(i+1,j+1),(k+1,l+1)]))
                    if key in tab: continue
                    a=math.sqrt(alpha_for(i+1,j+1,R)*alpha_for(k+1,l+1,R))
                    tab[key]=z.tei6_single(R,i+1,j+1,k+1,l+1,n=n,alpha=a)
    return tab
def ci(O,H,tab,R):
    Ho=np.zeros((21,21)); Oo=np.zeros((21,21))
    for a,ca in enumerate(CONFIGS):
        cA=coeff(ca)
        for b,cb in enumerate(CONFIGS):
            cB=coeff(cb); hh=0.0; oo=0.0
            for (i,j),va in cA.items():
                for (k,l),vb in cB.items():
                    key=tuple(sorted([tuple(sorted((i,k))),tuple(sorted((j,l)))]))
                    hh+=va*vb*(H[i-1,k-1]*O[j-1,l-1]+H[j-1,l-1]*O[i-1,k-1]+tab[key])
                    oo+=va*vb*O[i-1,k-1]*O[j-1,l-1]
            Ho[a,b]=hh+oo/R; Oo[a,b]=oo
    l,U=np.linalg.eigh(Oo); S=U@np.diag(1/np.sqrt(np.maximum(l,1e-12)))@U.T
    return float(np.linalg.eigvalsh(S@Ho@S)[0])
if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        O,V=OV(R); T=Tgrid(R); H=T+V
        tab=tei_all(R)
        E=ci(O,H,tab,R)
        out[str(R)]={"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2),
                     "check_11":round(tab[((1,1),(1,1))],4)}
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb115_final.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
