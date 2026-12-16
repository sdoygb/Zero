#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""zd141_closure_pred.py — 用 JARVIS λ 代入 γ=γ_band(1+λ) 与 A=R_KW γ²，与实测比。"""
import json, os
ZERO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ZERO, "ZeroGPU", "results", "zd141_closure_pred.json")
mp = {r["f"]: r for r in json.load(open(os.path.join(ZERO, "ZeroGPU","results","zd139_mp_dos.json")))["rows"] if "gamma" in r}
lam = {"Al":0.3928,"Nb":0.7741,"V":0.9587,"Ta":0.7572}
RKW = 1e-5
rows=[]
for f,l in lam.items():
    gb = mp[f]["gamma"]; ge = mp[f]["gamma_lit"]
    gp = gb*(1+l); Ap = RKW*gp**2
    rows.append({"f":f,"gamma_band":gb,"lambda_jarvis":l,"gamma_pred":round(gp,2),"gamma_exp":ge,
                 "ratio":round(gp/ge,3),"A_pred_uOhm_cm":float(f"{Ap:.3e}")})
out={"meta":{"note":"γ=γ_band(1+λ_JARVIS); A=R_KW γ²"},"rows":rows}
json.dump(out,open(OUT,"w"),ensure_ascii=False,indent=1)
print(json.dumps(out,ensure_ascii=False,indent=1))
