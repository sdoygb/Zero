#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd148_umklapp.py — B：umklapp 相空间分数 f_u（球费米面，立方格倒格矢）。
e-e 散射的电阻部分只来自 umklapp；A_umklapp = f_u × A_bare。"""
import json, os
import numpy as np
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd148_umklapp.json")
rng=np.random.default_rng(7)
def fu(kF_over_G, N=400000):
    # 单位取 G=1；kF 以 G 为单位
    kF=kF_over_G
    # 球面均匀采样两个动量
    v=rng.normal(size=(N,3)); v/=np.linalg.norm(v,axis=1,keepdims=True)
    w=rng.normal(size=(N,3)); w/=np.linalg.norm(w,axis=1,keepdims=True)
    K=v+w  # 总动量（单位 G）
    # 最近邻倒格矢（立方）
    Gs=np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]],float)
    ok=np.zeros(N,bool)
    for G in Gs:
        ok |= (np.linalg.norm(K+G,axis=1) <= 2*kF+1e-9)
    return float(ok.mean())
rows=[]
for f,kF_G,kF,G in [("Al",1.128,1.75e10,1.551e10),("Nb",1.34,2.08e10,1.904e10),("Cu",1.14,1.36e10,1.740e10)]:
    f=fu(kF_G)
    rows.append({"f":f and None})
rows=[]
for name,kFG,kF,G in [("Al",1.128,1.75e10,1.551e10),("Cu",1.14,1.36e10,1.74e10),("Nb",1.34,2.08e10,1.904e10)]:
    frac=fu(kFG)
    rows.append({"f":name,"kF_over_G":kFG,"f_u":round(frac,3)})
out={"meta":{"note":"umklapp 相空间分数；A_umklapp=f_u*A_bare"},"rows":rows}
json.dump(out,open(OUT,"w"),ensure_ascii=False,indent=1)
print(json.dumps(out,ensure_ascii=False,indent=1))
