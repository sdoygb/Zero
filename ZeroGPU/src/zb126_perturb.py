#!/usr/bin/env python3
"""Zb126：2s 的微扰估计 ΔE（只用 2s 相关的耦合，避开 15 构型的病态）。"""
import json, math, sys
import numpy as np
sys.path.insert(0,'ZeroGPU/src')
from zb115_2s import OV, Tgrid
from zb116_tei6d import tei6_single
from zb115_final import alpha_for

def run(R=1.6, n_tei=600000):
    O,V=OV(R); T=Tgrid(R); H=T+V
    def get(i,j,k,l):
        a=math.sqrt(alpha_for(i,j,R)*alpha_for(k,l,R))
        return tei6_single(R,i,j,k,l,n=n_tei,alpha=a)
    # 4f ground (from Zb113): E4 = -1.1490 (R=1.6); use 1s+2p 4-dim states
    # configurations with 2s: |1s2s>, |2p2s> (both centers -> 8 configs)
    # approximate: single-particle couplings to the 2s orbitals
    # construct h in 6x6 and tei for the 2s coupled states
    n=6
    idx_2s=[4,5]  # 2s_a, 2s_b (0-based)
    # energies of candidate states with 2s: E(1s,2s)=h11+h55+couplings
    results={}
    for (i,j) in [(0,4),(0,5),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5)]:
        # two-electron config (i,j), i!=j
        E0=H[i,i]+H[j,j]+get(i+1,i+1,j+1,j+1)+1/R
        # coupling to the 4f ground: approximate with h(1s,2s) & tei
        # use the 1s-2s coupling as the dominant
        dE=abs(H[i,0]*2 if i!=0 else 0)
        results[f"{i+1}-{j+1}"]={"E_state":round(E0,4),"approx_coupling":round(float(dE),4)}
    return results

if __name__=="__main__":
    out=run(1.6)
    print(json.dumps(out,indent=2))
    with open("ZeroGPU/results/zb126_perturb.json","w") as fh: json.dump(out,fh,indent=2,ensure_ascii=False)
