#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""dry_ice_pairs.py — 干冰窗口（195 K）的界面配对：修正归一后的候选表。

两处修正（与 notes 2026-11-23 的两份笔记对账）：
  1. K：Zd031 的每原胞标定 8.18e-3 eV^-1（旧 0.166 高 20.3 倍）。
  2. 界面模：物理 Ag–C 伸缩 822–1230 K（中心 1021 K），不是石墨烯 G 模 2273 K。
金属的 (N_B, D_I) 取 data/electroplate_tc.json 的复算值。
输出 lambda1（每模）、195 K 所需 M_eff（两种模频）、以及 M_eff=1/2/4/6 的 T_c。
"""
import json, math, os
HERE=os.path.dirname(os.path.abspath(__file__)); ZERO=os.path.dirname(os.path.dirname(HERE))
OUT=os.path.join(ZERO,"ZeroGPU","results","dry_ice_pairs.json")
MU=0.12
K=8.18e-3          # Zd031 每原胞
METALS={
 "Cu":(0.107,7.53,"最容易","硫酸铜"), "Ag":(0.107,8.67,"银镜/银盐","氰化物有毒，用银镜"),
 "Au":(0.107,10.73,"可做（贵）","金盐"), "Pd":(0.107,8.79,"可做","PdCl2"),
 "Pt":(1.31,8.83,"可做（贵）","H2PtCl6"), "Ni80W20":(1.56,8.49,"合金镀液","Ni-W"),
 "Ni":(1.63,7.64,"容易","瓦特镀液"), "Co":(1.47,8.25,"容易","硫酸钴"),
}
LAM_MIN=MU/(1-0.62*MU)   # 0.1296：低于此值无解

def tc_mcmillan(lam,w,T=None):
    if T is None and lam<=LAM_MIN:
        return 0.0
    if T is not None:
        # 反解 lambda
        lo,hi=LAM_MIN+1e-9,50.0
        for _ in range(200):
            mid=(lo+hi)/2
            x=(w/1.2)*math.exp(-1.04*(1+mid)/(mid-MU*(1+0.62*mid)))
            if x<T: lo=mid
            else: hi=mid
        return (lo+hi)/2
    return (w/1.2)*math.exp(-1.04*(1+lam)/(lam-MU*(1+0.62*lam)))
rows=[]
for m,(nb,di,plating,note) in METALS.items():
    l1=K*nb*di*di
    req2250=tc_mcmillan(None,2250,T=195.0)
    req1021=tc_mcmillan(None,1021,T=195.0)
    rows.append({"metal":m,"N_B":nb,"D_I":di,"lam1":round(l1,3),
                 "M_req_2250":round(req2250/l1,1),"M_req_1021":round(req1021/l1,1),
                 "lam_req_2250":round(req2250,2),"lam_req_1021":round(req1021,2),
                 "Tc_M1_2250":round(tc_mcmillan(l1,2250),0),"Tc_M2_2250":round(tc_mcmillan(2*l1,2250),0),
                 "Tc_M1_1021":round(tc_mcmillan(l1,1021),0),"Tc_M2_1021":round(tc_mcmillan(2*l1,1021),0),
                 "Tc_M3_1021":round(tc_mcmillan(3*l1,1021),0),
                 "Tc_M4_1021":round(tc_mcmillan(4*l1,1021),0),
                 "Tc_M6_1021":round(tc_mcmillan(6*l1,1021),0),
                 "plating":plating,"note":note})
rows.sort(key=lambda r:r["M_req_1021"])
print("metal  lam1  M_req(2250)  M_req(1021)  Tc(M1,2250)  Tc(M2,2250)  Tc(M4,1021)")
for r in rows:
    print("%-6s %5.3f %8.1f %10.1f %10.0f %11.0f %11.0f  %s"%(r["metal"],r["lam1"],r["M_req_2250"],r["M_req_1021"],r["Tc_M1_2250"],r["Tc_M2_2250"],r["Tc_M4_1021"],r["plating"]))
json.dump({"K":K,"mu_star":MU,"lam_req_2250":tc_mcmillan(None,2250,T=195.0),"lam_req_1021":tc_mcmillan(None,1021,T=195.0),"rows":rows},open(OUT,"w"),ensure_ascii=False,indent=2)
print("saved",OUT)
