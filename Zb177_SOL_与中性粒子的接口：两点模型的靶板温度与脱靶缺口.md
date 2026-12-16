# Zb177 · SOL 与中性粒子的接口：两点模型的靶板温度与脱靶缺口

> 篇号：Zb177
> 状态：正式篇（判定篇）
> 前置：Zb064（流体只到 Navier–Stokes）、Zb174（0D 设计点）
> 关联脚本：`ZeroGPU/src/zb177_sol_two_point.py`
> 数据：`ZeroGPU/results/zb177_sol_two_point.json`
> 登记日期：2026-12-10

## 摘要

库内没有 SOL 与中性粒子输运。外部两点模型（F）给 ITER 靶板 $T_t=48$–$390\ \mathrm{eV}$（上游 $T_u=200$–$400\ \mathrm{eV}$），远高于脱靶判据 $5\ \mathrm{eV}$；靶板热流 $q_t=q_\parallel\sin\theta$ 在 $0.5^\circ$–$3^\circ$ 给 $11$–$67\ \mathrm{MW/m^2}$。**脱靶必须靠辐射与中性粒子，而这一层库内没有。**

---

## §1 对象

SOL 的四个量：上游温度 $T_u$、靶板温度 $T_t$、靶板密度 $n_t$、平行热流 $q_\parallel$；靶板热流 $q_t=q_\parallel\sin\theta$。判据：$T_t<5\ \mathrm{eV}$（脱靶）、$q_t<10\ \mathrm{MW/m^2}$（稳态）。

---

## §2 库内依据

| 依据 | 内容 |
|:--|:--|
| Zb064 | 流体只到 Navier–Stokes 型；$R_{ij}$ 是 C |
| 库内无 | 鞘层（Bohm 判据）、中性粒子输运、辐射（轫致＋线辐射）在 SOL 的耦合 |

**判定.** 库内能写的只有"热流在磁面上的几何"（$q_t=q_\parallel\sin\theta$）；两点模型的传导系数与鞘层系数都是外部输入。

---

## §3 两点模型（F）

传导限制：
$$
T_u^{7/2}-T_t^{7/2}=\frac{7}{2}\frac{q_\parallel L}{\kappa_0},
\qquad \kappa_0\approx2000\ \mathrm{W/(m\cdot K^{7/2})}.
\tag{3.1}
$$

取 ITER：$q_\parallel=1.284\ \mathrm{GW/m^2}$（$P_{SOL}=100\ \mathrm{MW}$、$R=6.2\ \mathrm{m}$、$\lambda_q=2\ \mathrm{mm}$）、$L=50\ \mathrm{m}$。常数 $C=(7/2)q_\parallel L/\kappa_0=1.124\times10^8\ \mathrm{K^{7/2}}$。

| $T_u$ / eV | 150 | 200 | 250 | 300 | 400 |
|:--|--:|--:|--:|--:|--:|
| $T_t$ / eV | 无解 | 48.4 | 210 | 277 | 390 |

$T_u=150\ \mathrm{eV}$ 时传导项已超过 $T_u^{7/2}$，方程无解——进入鞘层限制/脱靶分支。

---

## §4 靶板热流

$$
q_t=q_\parallel\sin\theta .
\tag{4.1}
$$

| $\theta$ | $0.5^\circ$ | $1^\circ$ | $2^\circ$ | $3^\circ$ |
|:--|--:|--:|--:|--:|
| $q_t$ / $\mathrm{MW/m^2}$ | 11.2 | 22.4 | 44.8 | 67.2 |

**读法.** 要在稳态上限 $10\ \mathrm{MW/m^2}$ 以下，需要 $\theta<0.5^\circ$ 或把 $q_\parallel$ 降一个量级——后者靠辐射/脱靶，正是 §2 的缺口。

---

## §5 判定表

| # | 命题 | 档位 | 依据 |
|:--|:--|:--|:--|
| 1 | $q_t=q_\parallel\sin\theta$ | 导出（几何） | §4 |
| 2 | 两点模型 (3.1) | F（$\kappa_0$、$L$、$q_\parallel$ 外部） | §3 |
| 3 | 表中 $T_t$ | 数值（代入外部参数） | §3；脚本 |
| 4 | 脱靶判据 $T_t<5\ \mathrm{eV}$、$q_t<10\ \mathrm{MW/m^2}$ | F | §1 |
| 5 | 脱靶预测 | 需要辐射/中性粒子，库内无 | §2 |

**一句话.** 两点模型给的是"未脱靶"的靶板温度；它与 ITER 设计（$5$–$10\ \mathrm{eV}$）的差，就是辐射与中性粒子那一层的贡献。

---

## §6 边界（本篇不覆盖的）

1. **$\kappa_0$、$L$、$\gamma$、$\lambda_q$ 都是 F**：$\lambda_q$ 本身是经验标定，$L$ 依赖平衡。
2. **两点模型不含辐射与中性粒子**：所以表里的 $T_t$ 偏高是模型缺口，不是物理结论。
3. **不覆盖** 脱靶阈值、SOL 电流、ELM 的热脉冲。

---

## 附：复跑

```bash
python3 ZeroGPU/src/zb177_sol_two_point.py
```

输出 `ZeroGPU/results/zb177_sol_two_point.json`。

