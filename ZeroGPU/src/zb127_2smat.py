#!/usr/bin/env python3
"""Zb127：2s 构型的精确交叉矩阵元（近似 4f 系数）。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb115_2s import OV, Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def run(R=1.6, n_tei=500000):
    O,V=OV(R); T=Tgrid(R); H=T+V
    def get(i,j,k,l):
        a=math.sqrt(alpha_for(i+1,j+1,R)*alpha_for(k+1,l+1,R))
        return tei6_single(R,i+1,j+1,k+1,l+1,n=n_tei,alpha=a)
    # matrix element <(i,j)|H|(k,l)> for config pairs (1s,1s)->(1s,2s)/(2p,2s)
    def elem(i,j,k,l):
        return H[i,k]*O[j,l]+H[j,l]*O[i,k]+get(i,k,j,l)
    pairs={}
    for (i,j) in [(0,0),(0,2),(0,3),(2,2),(2,3),(0,1),(1,1)]:
        for (k,l) in [(0,4),(2,4),(1,4),(0,5),(2,5)]:
            pairs[f"{i}{j}-{k}{l}"]=round(elem(i,j,k,l),3)
    return pairs

if __name__=="__main__":
    out=run(1.6)
    for k,v in out.items(): print(k,v)
    with open("ZeroGPU/results/zb127_2smat.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
