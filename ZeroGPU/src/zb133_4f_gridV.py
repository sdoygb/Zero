#!/usr/bin/env python3
"""Zb133：4 函数（1s+2p）10 构型 FCI，用网格 V + 解析 O。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb130_analyticO import overlap
from zb115_2s import Tgrid
from zb132_V6grid import run as gridV
import zb113_h2_fci as z

def run(R=1.6, n_tei=1500000):
    O4=np.eye(4)
    for (i,j,c1,k1,c2,k2) in [(0,1,'a','1s','b','1s'),(0,3,'a','1s','b','2p'),(1,2,'b','1s','a','2p'),(2,3,'a','2p','b','2p')]:
        v=overlap(R,c1,k1,c2,k2); O4[i,j]=O4[j,i]=v
    V4=np.array(gridV(R,n=240))[:4,:4]
    T=Tgrid(R)[:4,:4]
    H=T+V4
    tab=z.tei_table(R,n=n_tei)
    Ho,Oo=z.build_10(O4,H,tab,R)
    l,U=np.linalg.eigh(Oo)
    Sih=U@np.diag(1/np.sqrt(np.maximum(l,1e-12)))@U.T
    E=float(np.linalg.eigvalsh(Sih@Ho@Sih)[0])
    return {"E_CI":round(E,5),"binding_eV":round(float(E+1)*27.2114,2)}

if __name__=="__main__":
    out={}
    for R in [1.4,1.6,1.8]:
        out[str(R)]=run(R)
        print(R,out[str(R)])
    with open("ZeroGPU/results/zb133_4f_gridV.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
