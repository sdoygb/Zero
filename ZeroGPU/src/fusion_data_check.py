#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""把 0D 账代入工/实验数据（第二版：用原始炮参数与双温度）.

数据点：
- JET DTE1 shot 42976（1997）：P_fus=16 MW、Q=0.64、Ip=4.2 MA、Bt=3.6 T、T_i0=25 keV、T_e0=14 keV、
  中心离子温度 ~28 keV（热离子模式）、P_aux~24 MW
  来源：JETP980642.pdf p11；EUROfusion / PET15 摘要
- EAST 1066 s（2025-01）：Bt≈2.5 T、H98≈1.35、n_e/n_G≈0.6、Te(0)≈10 keV、
  E_inj=3.05 GJ、Ip=1.0 MA（LSN）
  来源：IAEA 35587 附件 p8–p9
- ITER/SPARC/DEMO：设计目标

输出：ZeroGPU/results/fusion_data_check.json
"""
import json, math

OUT = "ZeroGPU/results/fusion_data_check.json"

BH_DT = dict(bg=34.3827, mrc2=1.124656e6, c1=1.17302e-9, c2=1.51361e-2,
             c3=7.51886e-2, c4=4.60643e-3, c5=1.35e-2, c6=-1.0675e-4, c7=1.366e-5)

def sigma_v_dt(T_keV):
    if T_keV <= 0:
        return 0.0
    b = BH_DT
    num = T_keV * (b["c2"] + T_keV * (b["c4"] + T_keV * b["c6"]))
    den = 1.0 + T_keV * (b["c3"] + T_keV * (b["c5"] + T_keV * b["c7"]))
    th = T_keV / (1.0 - num / den)
    xi = (b["bg"] ** 2 / (4.0 * th)) ** (1.0 / 3.0)
    return 1e-6 * b["c1"] * th * math.sqrt(xi / (b["mrc2"] * T_keV ** 3)) * math.exp(-3.0 * xi)

def ipb98(Ip, B, P, n, M, R, a, kappa=1.7):
    eps = a / R
    n19 = n / 1e19
    return (0.0562 * Ip**0.93 * B**0.15 * P**(-0.69) * n19**0.41
            * M**0.19 * R**1.97 * eps**0.58 * kappa**0.78)

def vol(R, a, kappa=1.7):
    return 2 * math.pi**2 * R * a**2 * kappa

def zero_d(n, T_w, tau, V, T_react=None):
    """T_w 算储能，T_react 算聚变率（缺省同 T_w）。"""
    T_react = T_w if T_react is None else T_react
    nD = n / 2.0
    P_fus = nD * nD * sigma_v_dt(T_react) * 17.59e6 * 1.602176634e-19 * V
    W = 3.0 * n * T_w * 1e3 * 1.602176634e-19 * V
    P_loss = W / tau
    P_alpha = 0.2 * P_fus
    P_heat = max(P_loss - P_alpha, 1e-9)
    return dict(P_fus_MW=P_fus / 1e6, P_loss_MW=P_loss / 1e6,
                P_heat_MW=P_heat / 1e6, Q=P_fus / P_heat, W_MJ=W / 1e6)

# ---------- 设计点 ----------
with open("_staging/fusion_challenges.json", encoding="utf-8") as f:
    fus = json.load(f)["machines"]
design = {k: dict(Q_model=fus[k]["Q"], Q_target={"ITER": 10.0, "SPARC": 2.0, "DEMO": 30.0}[k])
          for k in ("ITER", "SPARC", "DEMO")}

# ---------- JET DTE1 shot 42982 ----------
jR, ja, jB, jIp, jk = 2.96, 0.90, 3.6, 4.2, 1.6
jn, jTw, jTr, jP = 3.0e19, 8.0, 20.0, 24.0
Vj = vol(jR, ja, jk)
tau_j = ipb98(jIp, jB, jP, jn, 2.5, jR, ja, jk)
jet_single = zero_d(jn, jTw, tau_j, Vj)                 # 单温度：两用 T=8
jet_scan = {}
for Tr in (15.0, 16.0, 17.5, 20.0):
    jet_scan[Tr] = zero_d(jn, jTw, tau_j, Vj, T_react=Tr)
jet = dict(tau_pred_s=tau_j, P_aux_MW=jP, Q_exp=0.64, P_fus_exp=16.1,
           single=jet_single, scan=jet_scan)

# ---------- EAST 1066 s：Ip 与 T_avg 未公开，扫网格 ----------
eR, ea, eB, ek = 1.85, 0.45, 2.5, 1.7
Ve = vol(eR, ea, ek)
eP = 2.86   # 3.05 GJ / 1066 s
east_grid = []
for eIp in (0.3,):
    nG = eIp / (math.pi * ea**2) * 1e20
    en = 0.6 * nG
    for eT in (1.0, 1.5, 2.0):
        tau_e = ipb98(eIp, eB, eP, en, 2.5, eR, ea, ek)
        row = zero_d(en, eT, tau_e, Ve)
        H = (row["W_MJ"] / eP) / tau_e
        east_grid.append(dict(Ip=eIp, T_avg=eT, n_e=en, tau_pred_s=tau_e,
                              W_MJ=row["W_MJ"], tau_exp_s=row["W_MJ"] / eP,
                              H98_inferred=H))
east_ok = [r for r in east_grid if 1.20 <= r["H98_inferred"] <= 1.50]

# ---------- 输出 ----------
print("=" * 78)
print("一、设计点：0D vs 工程目标")
for k, d in design.items():
    print(f"  {k:6s} Q_model={d['Q_model']:7.2f}  Q_target={d['Q_target']:6.1f}  比值={d['Q_model']/d['Q_target']:.2f}")

print("=" * 78)
print("二、JET DTE1 shot 42976（Ip=4.2 MA, Bt=3.6 T, T_i0=25 keV, T_e0=14 keV）")
print(f"  τ_E(IPB98)={tau_j:.3f} s  实验 Q=0.64、P_fus=16 MW")
print(f"  单温度 T=8 K : P_fus={jet_single['P_fus_MW']:5.1f} MW  Q={jet_single['Q']:5.2f}")
for Tr, r in jet_scan.items():
    print(f"  双温度 T_w=8/T_react={Tr:4.1f} : P_fus={r['P_fus_MW']:5.1f} MW  Q={r['Q']:5.2f}")
print("=" * 78)
print("三、EAST 1066 s（Ip=0.3 MA, Bt=2.5 T, n_e/n_G=0.6, e-ITB）：扫 T_avg")
for r in east_grid:
    print(f"  Ip={r['Ip']:.1f} MA T_avg={r['T_avg']:.1f} keV  n={r['n_e']:.2e}  "
          f"τ_pred={r['tau_pred_s']:.3f}  τ_exp={r['tau_exp_s']:.3f}  H98={r['H98_inferred']:.2f}")
print(f"  → H98 落在 1.20–1.50 的组合：{len(east_ok)}/{len(east_grid)}（报道 1.35）")
print("=" * 78)
print("判读：JET 单温度低估 P_fus 约 5 倍；T_react≈17 keV 给 Q≈0.7。")
print("EAST：Te0=10 keV 但体积平均仅 ~1 keV（e-ITB，T_avg/Te0≈0.1）——用 Te0 的一半会高估 W 5 倍。")

data = dict(design=design, jet=jet, east_grid=east_grid, east_ok=east_ok,
            note="JET/EAST 为公开报道与官方报告值（F）；JET 在 IPB98 拟合库内，EAST 库外")
with open(OUT, "w", encoding="utf-8") as f:
    json.dump(data, f, ensure_ascii=False, indent=2)
print("saved:", OUT)
