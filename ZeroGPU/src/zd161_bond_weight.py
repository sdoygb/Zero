#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd161_bond_weight.py — 结构加权键能：D_b=2E_coh/Σ_j(R0/R_ij)^n（Harrison R^-n），
邻接表取自 MP 结构；n=2（sp）与 n=5（d）各算一遍。"""
import json, os, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mp_api.client import MPRester
from pymatgen.core import Structure
ZERO=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT=os.path.join(ZERO,"ZeroGPU","results","zd161_bond_weight.json")
KEY=open(os.path.expanduser("~/.dsh/notes/mp_api_key.txt")).read().strip()
MID={"Al":"mp-134","Nb":"mp-75","V":"mp-146","Ta":"mp-50","Cu":"mp-30","Fe":"mp-13","Ni":"mp-23","Mo":"mp-129","W":"mp-91","Pd":"mp-2","Pt":"mp-126"}
# 输入同 zd159
inp={"Al":(3,0.388,10.18,0.393,3.39),"Nb":(5,1.695,4.00,0.774,7.57),"V":(5,1.992,3.40,0.959,5.31),
     "Ta":(5,1.440,4.39,0.757,8.10),"Cu":(1,0.310,2.90,0.13,3.49),"Fe":(2,1.058,1.89,0.20,4.28),
     "Ni":(2,1.938,1.43,0.30,4.44),"Mo":(6,0.591,3.22,0.42,6.82),"W":(6,0.391,3.47,0.28,8.90),
     "Pd":(0.6,2.374,2.84,0.30,3.89),"Pt":(0.6,2.260,3.55,0.40,5.84)}
rows=[]
with MPRester(KEY) as mpr:
    for f,mid in MID.items():
        st=mpr.get_structure_by_material_id(mid)
        nv,N0,ef,lam,Ec=inp[f]
        V=st.volume/len(st); n=nv/(V*1e-30); kF=(3*np.pi**2*n)**(1/3); a=(V*1e-30)**(1/3)
        kappa=kF*a; t=ef/kappa**2; tk=t*kF*1e-10
        # 邻接
        nl=st.get_neighbor_list(r=6.5)
        dist=np.array(nl[3]); R0=float(dist.min())
        i_idx=np.array(nl[0])
        for n_exp in (2,5):
            w=(R0/dist)**n_exp
            S=float(np.mean([w[i_idx==k].sum() for k in range(len(st))]))
            Db=2*Ec/S
            lp=N0*(R0**2)*(tk**2)/Db
            rows.append({"f":f,"n":n_exp,"R0":round(float(R0),2),"S":round(float(S),2),
                         "Db":round(float(Db),2),"lam_pred":round(float(lp),3),"lam_meas":lam,
                         "ratio":round(float(lp/lam),2)})
        print(f,"R0",round(float(R0),2),"z",len(st), rows[-1]["ratio"], rows[-2]["ratio"])
for n_exp in (2,5):
    rs=[r for r in rows if r['n']==n_exp]
    r=np.array([x['ratio'] for x in rs]); p=np.array([x['lam_pred'] for x in rs]); m=np.array([x['lam_meas'] for x in rs])
    from scipy.stats import spearmanr
    print('n=%d 中位比 %.2f IQR [%.2f,%.2f] spearman %.3f'%(n_exp,np.median(r),*np.percentile(r,[25,75]),spearmanr(p,m).statistic))
json.dump(rows,open(OUT,"w"),ensure_ascii=False,indent=1)
