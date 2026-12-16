# Zb231 · 典型参数的正测度下界：有界方差与 Paley–Zygmund

> 篇号：Zb231
> 状态：正式篇（推导篇）
> 前置：Zb230（固定 p 全参数平均下界 $c_{p,D}N^2$）、Zb224（定理 1.1 谱夹逼、$C$ 的范数界）、Zb229（$p=2$ 显式常数）
> 关联脚本：`ZeroGPU/src/zb231_typical_params.py`
> 数据：`ZeroGPU/results/zb231_typical_params.json`
> 登记日期：2026-12-14

## 摘要

本篇把 Zb230 的参数平均下界提升为**典型参数的正测度下界**。对固定 $p,D$ 的任意 $D$-正则图，记 $\theta\in[0,2\pi)^{2p}$ 为 QAOA 的 $2p$ 个角，$F_j(\theta_{\ne j}):=\operatorname{Var}_{\theta_j}[C]$。由于 $C=\sum_{(i,j)\in E}Z_iZ_j$ 的谱落在 $[-E,E]$（$E=ND/2$），有**点态上界**
$$
0\le F_j\le E^2=\frac{N^2D^2}{4}.
\tag{0.1}
$$
结合 Zb230 定理 1.1 的平均下界 $\mathbb E F_j\ge c_{p,D}N^2$，得到严格二阶矩界
$$
\mathbb E F_j^2\le\frac{N^2D^2}{4}\,\mathbb E F_j,
\qquad
\frac{\mathbb E F_j^2}{(\mathbb E F_j)^2}\le\frac{D^2}{4c_{p,D}},
\tag{0.2}
$$
右端不依赖 $N$。Paley–Zygmund 不等式于是给出
$$
\Pr_{\theta_{\ne j}}\!\left(F_j\ge\frac12\mathbb E F_j\right)
\ \ge\ \frac{\mathbb E F_j}{N^2D^2}
\ \ge\ \frac{c_{p,D}}{D^2},
\tag{0.3}
$$
从而正测度集 $\{F_j\ge\frac12 c_{p,D}N^2\}$ 的测度至少 $c_{p,D}/D^2$。对梯度方差 $G_j:=\operatorname{Var}_{\theta_j}[\partial_{\theta_j}C]\ge F_j$（整数频率，Zb224 定理 1.1），同一事件上也有 $G_j\ge\frac12 c_{p,D}N^2$。

**数值**（`zb231_typical_params.py`，四条判据全过；$p=2,3$、环图与 3-正则、方向共 40 行）：所有采样点满足 $F_j\le N^2D^2/4$ 与 $G_j\ge F_j$；样本二阶矩比 $\widehat{\mathbb E F_j^2}/(\widehat{\mathbb E F_j})^2=1.4$–$2.8$（样本量小，仅示量级）；$F_j\ge\frac12\widehat{\mathbb E F_j}$ 的样本比例 $0.375$–$0.75$，均高于理论下界 $\widehat{\mathbb E F_j}/(N^2D^2)\le0.0175$。

**判定**：典型参数的概率下界成立；对每个参数方向，存在与 $N$ 无关的正比例参数集使方案方差与梯度方差为 $\Omega_{p,D}(N^2)$。二阶矩上界的常数 $K_{p,D}=D^2/(4c_{p,D})$ 存在且不依赖 $N$，但依赖 Zb230 的未优化常数。

---

## §1 设定与主定理

> **定义 1.1（参数方向方差）.** 取 Zb230 定义 1.1 的 $p$ 层 QAOA：$D$-正则图 $G=(V,E)$，$C=\sum_{(i,j)\in E}Z_iZ_j$，$B=\sum_iX_i$，$|\psi(\beta,\gamma)\rangle=M_pP_p\cdots M_1P_1|+\rangle$，$\theta=(\beta_1,\dots,\beta_p,\gamma_1,\dots,\gamma_p)\in[0,2\pi)^{2p}$。对参数 $\theta_j$ 记
> $$
> F_j(\theta_{\ne j}):=\operatorname{Var}_{\theta_j}[C],\qquad
> G_j(\theta_{\ne j}):=\operatorname{Var}_{\theta_j}[\partial_{\theta_j}C].
> \tag{1.1}
> $$

> **定理 1.1（典型参数的正测度下界）.** 固定 $p\ge1$、$D\ge1$，设 $c_{p,D}>0$ 是 Zb230 定理 1.1 的常数。对每个参数方向 $\theta_j$，令 $\theta_{\ne j}$ 在 $[0,2\pi)^{2p-1}$ 上均匀随机。则：
> 1. **二阶矩界**：$\mathbb E F_j^2\le\frac{N^2D^2}{4}\mathbb E F_j$，且 $\frac{\mathbb E F_j^2}{(\mathbb E F_j)^2}\le\frac{D^2}{4c_{p,D}}$。
> 2. **Paley–Zygmund 比例**：
>    $$
>    \Pr\!\left(F_j\ge\frac12\mathbb E F_j\right)
>    \ \ge\ \frac{\mathbb E F_j}{N^2D^2}\ \ge\ \frac{c_{p,D}}{D^2},
>    \qquad
>    \Pr\!\left(F_j\ge\frac{c_{p,D}}{2}N^2\right)\ \ge\ \frac{c_{p,D}}{D^2}.
>    \tag{1.2}
>    $$
> 3. **梯度版本**：$G_j\ge F_j$ 逐点成立，故
>    $$
>    \Pr\!\left(G_j\ge\frac{c_{p,D}}{2}N^2\right)\ \ge\ \frac{c_{p,D}}{D^2},
>    \qquad
>    \mathbb E G_j\ \ge\ \mathbb E F_j\ \ge\ c_{p,D}N^2.
>    \tag{1.3}
>    $$

---

## §2 两个支撑事实

> **引理 2.1（点态方差上界）.** 对任意 $\theta_{\ne j}$，
> $$
> 0\le F_j(\theta_{\ne j})\le E^2=\frac{N^2D^2}{4},\qquad E:=\|C\|=\frac{ND}{2}.
> \tag{2.1}
> $$

*证明.* $C=\sum_{e\in E}Z_e$ 是 $|E|=ND/2$ 个彼此对易的 Pauli 项之和，每个本征值 $\pm1$，故 $C$ 的本征值都在 $[-E,E]$ 内，算子范数 $\|C\|=E=ND/2$。对固定的 $\theta_{\ne j}$，随机变量 $X:=C(\theta)$ 作为 $\theta_j$ 的函数取值于 $[-E,E]$。任何取值于区间 $[a,b]$ 的实随机变量方差不超过 $(b-a)^2/4$（Popoviciu 界）；取 $a=-E,b=E$ 得 $\operatorname{Var}_{\theta_j}(X)\le E^2=N^2D^2/4$。$\blacksquare$

> **引理 2.2（有界非负变量的二阶矩界）.** 若 $0\le X\le M$ 且 $\mathbb EX>0$，则 $\mathbb EX^2\le M\,\mathbb EX$。

*证明.* $X^2\le MX$ 逐点成立，取期望即得。$\blacksquare$

---

## §3 Paley–Zygmund 与定理 1.1 的证明

> **引理 3.1（Paley–Zygmund）.** 若 $X\ge0$ 且 $\mathbb EX>0$，则对任意 $\tau\in(0,1)$，
> $$
> \Pr(X\ge\tau\mathbb EX)\ \ge\ (1-\tau)^2\frac{(\mathbb EX)^2}{\mathbb EX^2}.
> \tag{3.1}
> $$

*证明.* 记 $A:=\{X\ge\tau\mathbb EX\}$。由 Cauchy–Schwarz，
$$
\mathbb EX=\mathbb E[X\mathbf 1_{A^c}]+\mathbb E[X\mathbf 1_A]
\le\tau\mathbb EX+\sqrt{\mathbb EX^2\,\Pr(A)} .
$$
移项得 $(1-\tau)\mathbb EX\le\sqrt{\mathbb EX^2\,\Pr(A)}$，平方即得 (3.1)。$\blacksquare$

**定理 1.1 的证明.** 由 Zb230 定理 1.1，对每个方向 $j$ 有
$$
\mathbb E F_j\ge c_{p,D}N^2 .
\tag{3.2}
$$
由引理 2.1 与引理 2.2，取 $X=F_j$、$M=N^2D^2/4$，得
$$
\mathbb E F_j^2\le\frac{N^2D^2}{4}\,\mathbb E F_j
\ \le\ \frac{D^2}{4c_{p,D}}(\mathbb E F_j)^2,
$$
其中第二步用了 $\mathbb E F_j\ge c_{p,D}N^2$。这证明第 1 条。

对第 2 条，在引理 3.1 中取 $X=F_j$、$\tau=1/2$，并用 $\mathbb EF_j^2\le(N^2D^2/4)\mathbb EF_j$：
$$
\Pr\!\left(F_j\ge\frac12\mathbb EF_j\right)
\ge\frac14\frac{(\mathbb EF_j)^2}{\mathbb EF_j^2}
\ge\frac14\frac{(\mathbb EF_j)^2}{(N^2D^2/4)\mathbb EF_j}
=\frac{\mathbb EF_j}{N^2D^2}
\ge\frac{c_{p,D}}{D^2}.
$$
而 $F_j\ge\frac12\mathbb EF_j$ 蕴含 $F_j\ge\frac12c_{p,D}N^2$，故第二式成立。

对第 3 条，固定其余角，$C(\theta_j)$ 是整数频率的有限 Fourier 级数（生成元 $B$ 或 $C$ 的本征值均为整数，见 Zb230 引理 2.1 及 Zb224 定理 1.1）。写 $C(\theta_j)=\sum_{d\in\mathbb Z}c_de^{id\theta_j}$，则
$$
G_j=\sum_{d\ne0}d^2|c_d|^2\ \ge\ \sum_{d\ne0}|c_d|^2=F_j .
$$
因此 $F_j\ge\frac12c_{p,D}N^2$ 的事件上同时有 $G_j\ge\frac12c_{p,D}N^2$；概率下界相同。对 $G_j\ge F_j$ 取期望并用 (3.2) 得 $\mathbb E G_j\ge c_{p,D}N^2$。$\blacksquare$

**读法.** 这里不需要高阶集中：$F_j$ 的取值上限 $N^2D^2/4$ 与平均值下界 $c_{p,D}N^2$ 同阶，故有界变量的二阶矩界自动给出与 $N$ 无关的相对二阶矩。常数 $K_{p,D}=D^2/(4c_{p,D})$ 很松（Zb230 的 $c_{p,D}$ 未优化），但定性结论“正比例参数点上有 $\Omega(N^2)$ 方差”不依赖 $N$。

---

## §4 数值核验

脚本 `zb231_typical_params.py` 的判据 4/4 全过，数据 `zb231_typical_params.json`。测试集：环图 $N=6,8$（$D=2$）与随机 3-正则 $N=6,8$（$D=3$），$p=2,3$，共 40 个（图、$p$、方向）组合；每个组合 $16$–$24$ 个角度样本。

**核验项：**
1. 点态上界 $F_j\le N^2D^2/4$ 与梯度关系 $G_j\ge F_j$：所有采样点通过（P1、P3）。
2. 二阶矩界 $\widehat{\mathbb E F_j^2}\le(N^2D^2/4)\widehat{\mathbb E F_j}$：全部 40 行通过（P2）；样本比最大 $2.793$，远低于理论常数 $K_{p,D}$（P5 表）。
3. Paley–Zygmund 比例下界：所有行的样本比例 $0.375$–$0.75$，均高于理论下界 $\widehat{\mathbb E F_j}/(N^2D^2)$；后者最大 $0.0175$（P4）。
4. 数值表（节选，$p=3,N=8$；$\mathbb E F_j/N^2$、样本比、PZ 比例）：

| 图 | 方向 | $\mathbb E F_j/N^2$ | 样本比 | $\Pr(F_j\ge\frac12\widehat{\mathbb EF_j})$ |
|:--|:--|--:|--:|--:|
| cycle | $\beta_1,\beta_2,\beta_3$ | $0.034,0.064,0.053$ | $2.34,1.44,1.51$ | $0.50,0.75,0.625$ |
| cycle | $\gamma_1,\gamma_2,\gamma_3$ | $0.069,0.062,0.036$ | $1.53,1.56,2.79$ | $0.56,0.625,0.438$ |
| regular3 | $\beta_1,\beta_2,\beta_3$ | $0.064,0.026,0.060$ | $1.69,2.65,1.98$ | $0.625,0.375,0.562$ |
| regular3 | $\gamma_1,\gamma_2,\gamma_3$ | $0.054,0.045,0.046$ | $1.59,1.52,1.88$ | $0.688,0.688,0.625$ |

样本数较小，比例只作量级核对；定理给出的下界是解析的（(1.2)）。

---

## §5 判定与指针

1. **判定**：对固定 $p,D$ 的任意参数方向 $\theta_j$，$\mathbb E F_j^2\le\frac{N^2D^2}{4}\mathbb E F_j$，故相对二阶矩 $\mathbb E F_j^2/(\mathbb EF_j)^2\le D^2/(4c_{p,D})$（定理 1.1 第 1 条）。指针：§2、§3；P1、P2。
2. **判定**：$\Pr_{\theta_{\ne j}}(F_j\ge\frac12\mathbb EF_j)\ge\mathbb EF_j/(N^2D^2)\ge c_{p,D}/D^2$，因此正测度集 $\{F_j\ge\frac12c_{p,D}N^2\}$ 的测度至少 $c_{p,D}/D^2$（定理 1.1 第 2 条）。指针：§3；P4。
3. **判定**：同一事件上 $G_j\ge F_j\ge\frac12c_{p,D}N^2$，且 $\mathbb EG_j\ge c_{p,D}N^2$（定理 1.1 第 3 条）。指针：§3；P3。
4. **判定**：$p=2$ 的四个方向可直接用 Zb224/Zb229 的显式平均常数代入 (1.2)；$p\ge1$ 的一般方向用 Zb230 的 $c_{p,D}$。指针：Zb230 定理 1.1、Zb224 定理 1.1。

---

## §6 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| 图取任意简单 $D$-正则图，$p,D$ 固定 | **具名条件（C）** | 定理 1.1 |
| 平均下界常数 $c_{p,D}$ | 引用 Zb230 定理 1.1；未优化、随 $p,D$ 指数衰减 | §1、§3 |
| 每个方向分别的正测度集 | 导出；测度下界 $c_{p,D}/D^2$（可很小） | (1.2) |
| 所有 $2p$ 个方向同时落在各自正测度集 | **开放**（背靠 Zb230 定理 1.1：只给单方向测度，联合交集需另证） | §3 |
| 高概率集中（如失败概率指数小） | **开放**（背靠 Zb224 定理 1.1：二阶矩界只给正比例，不给尾界） | §3 |
| 逐点下界（所有参数点） | **开放**（背靠 Zb224 定理 8.1：频域恒等式的退化点仍存在） | §3 |
| 优化质量与近似比 | **开放**（背靠 Zb224 定理 8.1：方差下界不含景观/优化成功信息） | §5 |
| Lean 形式化 | **待形式化** | §7 |

---

## §7 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 引理 2.1 | $0\le F_j\le N^2D^2/4$ | 导出＋数值 | §2、P1 |
| 引理 2.2 | $X\le M\implies\mathbb EX^2\le M\mathbb EX$ | 导出 | §2 |
| 引理 3.1 | Paley–Zygmund 不等式 | 导出（Cauchy–Schwarz） | §3 |
| 定理 1.1 第 1 条 | 二阶矩界与相对二阶矩 $\le D^2/(4c_{p,D})$ | 导出＋数值 | §3、P2 |
| 定理 1.1 第 2 条 | 正测度下界与 $\frac12c_{p,D}N^2$ 阈值 | 导出＋数值 | §3、P4 |
| 定理 1.1 第 3 条 | $G_j\ge F_j$ 与梯度正测度下界 | 导出＋数值 | §3、P3 |
| 数值表 | $p=2,3$、40 行的核验 | 数值（小样本） | §4、P1–P5 |

---

## §8 量纲

全部为计数、相位角与比值；$c_{p,D}$、$K_{p,D}$ 是无量纲常数。本篇不引入有量纲常数。
