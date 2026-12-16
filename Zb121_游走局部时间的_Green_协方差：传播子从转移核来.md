# Zb121 · 游走局部时间的 Green 协方差：传播子从转移核来

> 篇号：Zb121
> 状态：正式篇（推导篇）
> 前置：Zb003（词层）、Zb004（守恒与流）、Zb006（舞台与谱）、Zb018（推前）、Zb049（引擎）、Zb120（计数权重）
> 关联脚本：`ZeroGPU/src/zb121_green_covariance.py`
> 数据：`ZeroGPU/results/zb121_green_covariance.json`
> 登记日期：2026-12-03

## 摘要

Zb120 给出计数测度在词频上的密度：权重是熵的指数，协方差是 $\frac{1}{qM}I$——**不含距离**。本篇把"词"从符号序列收紧为**舞台上的游走**，算同一个读出（局部时间）的协方差。三条正面结果：

$$
\boxed{\;\begin{aligned}
&\textbf{Green}:\ \lim_{M\to\infty}M\,\mathrm{Cov}_\pi(\ell)=2\,\mathrm{diag}(\pi)Z-\mathrm{diag}(\pi)+\pi\pi^{\mathsf T},\quad Z=(I-P+\Pi)^{-1}-\Pi;\\
&\textbf{正则}:\ \pi=\tfrac{\mathbf 1}{q},\ P=D^{-1}A\ \Longrightarrow\ \Sigma_\infty=\frac{2d}{q}L^{+}-\frac1q\Bigl(I-\frac Jq\Bigr);\\
&\textbf{模形式}:\ \text{在 }L\text{ 的模 }\lambda\text{ 上精度}=\frac{q\lambda}{2d-\lambda},\qquad \lambda\to0\ \text{给出 Dirichlet 型}.
\end{aligned}\;}
\tag{0.1}
$$

**一处记账**：转移核 $P=D^{-1}A$ 由邻接约束定出——从 $u$ 出发可用的下一步恰是 $d_u$ 个邻点，计数测度给各 $1/d_u$。它是**约束的均匀读法**，不是外加权重，故 Zb001 的等权条（A2b）照旧成立。

---

## §1 游走词：核从约束来

> **定义 1.1（游走词与局部时间）.** 设 $\Gamma=(V,E)$ 连通，$q=|V|$，$d_v=\deg v$。长度 $M$ 的**游走词**是 $w=(v_0,\dots,v_M)$ 且 $\{v_{t-1},v_t\}\in E$。取 $[0,M]$ 上计数的均匀测度（每个游走词一个单位）。**局部时间**（读出）为
$$
\ell_v(w):=\frac1M\sum_{t=1}^M \mathbf 1\{v_t=v\},\qquad \sum_v\ell_v=1 .
\tag{1.1}
$$

> **命题 1.2（条件分布是 $P$）.** 给定 $v_{t-1}=u$，在计数测度下 $v_t$ 在 $\mathcal N(u)$ 上均匀；故 $v_t$ 的条件分布矩阵是
$$
P:=D^{-1}A,\qquad P_{uv}=\frac{A_{uv}}{d_u}.
\tag{1.2}
$$
平稳分布 $\pi_v=d_v/\sum_u d_u$；$d$-正则时 $\pi=\frac{\mathbf 1}{q}$。

*证明.* 从 $u$ 出发，下一条边有 $d_u$ 种选法，每种对应同样多的后续词；均匀测度下概率各 $1/d_u$。平稳性：$\sum_u\pi_uP_{uv}=\sum_u\frac{d_u}{\sum d}\frac{A_{uv}}{d_u}=\frac{d_v}{\sum d}=\pi_v$。$\blacksquare$

**读法.** 词集被舞台的邻接**限制**了：可用的下一符号是邻点，不是全表。这个限制在计数测度下的均匀读法就是 $P$。Zb120 的符号表是 $\Gamma=K_q$、$P=\Pi$ 的退化情形（每步可去任何符号，均匀），见命题 3.4。

---

## §2 协方差：Green 形式

> **定义 2.1（记号）.** $\Pi:=\mathbf 1\pi^{\mathsf T}$（每行都是 $\pi$），$Z:=\displaystyle\sum_{k\ge0}(P^k-\Pi)=(I-P+\Pi)^{-1}-\Pi$。设 $P$ 不可约且**可逆**（$\pi_uP_{uv}=\pi_vP_{vu}$）。

> **引理 2.2（精确双和）.** 从 $\pi$ 出发，对任意 $M\ge1$：
$$
M\,\mathrm{Cov}_\pi(\ell)=\bigl(\mathrm{diag}(\pi)-\pi\pi^{\mathsf T}\bigr)
+\sum_{k=1}^{M-1}\Bigl(1-\frac kM\Bigr)\Bigl[\mathrm{diag}(\pi)(P^k-\Pi)+(P^k-\Pi)^{\mathsf T}\mathrm{diag}(\pi)\Bigr].
\tag{2.1}
$$

*证明.* 记 $X_t=v_t$。$\mathrm{Cov}(\mathbf 1\{X_s=v\},\mathbf 1\{X_t=w\})=\pi_v(P^{t-s})_{vw}-\pi_v\pi_w$（$s\le t$）。按 $s=t$、$s<t$、$s>t$ 三类求和：对角类给 $M$ 项；$s<t$ 给定 $k=t-s$ 有 $M-k$ 对，贡献 $\pi_v(P^k)_{vw}-\pi_v\pi_w$；$s>t$ 对称给 $\pi_w(P^k)_{wv}-\pi_v\pi_w$。除以 $M^2$ 再乘 $M$ 即 (2.1)。$\blacksquare$

> **定理 2.3（协方差是 Green 函数）.** 在定义 2.1 的条件下，
$$
\lim_{M\to\infty}M\,\mathrm{Cov}_\pi(\ell)=\Sigma_\infty:=2\,\mathrm{diag}(\pi)Z-\mathrm{diag}(\pi)+\pi\pi^{\mathsf T}.
\tag{2.2}
$$

*证明.* 记 $A_k:=P^k-\Pi$。不可约有限链有谱隙，故 $\|A_k\|\le C\rho^k$（$\rho<1$），于是 $\sum_k\|A_k\|<\infty$。由 (2.1)，
$$
\sum_{k=1}^{M-1}\Bigl(1-\frac kM\Bigr)A_k-\sum_{k\ge1}A_k=-\sum_{k\ge M}A_k-\frac1M\sum_{k<M}kA_k\ \longrightarrow\ 0
$$
（第一项 $\le C\rho^M/(1-\rho)$，第二项 $\le\frac CM\sum_k k\rho^k\to0$）。又 $\sum_{k\ge1}A_k=Z-(I-\Pi)$。可逆性给 $(P^k)^{\mathsf T}\mathrm{diag}(\pi)=\mathrm{diag}(\pi)P^k$ 与 $\Pi^{\mathsf T}\mathrm{diag}(\pi)=\pi\pi^{\mathsf T}=\mathrm{diag}(\pi)\Pi$，故 $Z^{\mathsf T}\mathrm{diag}(\pi)=\mathrm{diag}(\pi)Z$。代入 (2.1)：
$$
\Sigma_\infty=\mathrm{diag}(\pi)-\pi\pi^{\mathsf T}+2\bigl[\mathrm{diag}(\pi)Z-\mathrm{diag}(\pi)+\pi\pi^{\mathsf T}\bigr]
=2\,\mathrm{diag}(\pi)Z-\mathrm{diag}(\pi)+\pi\pi^{\mathsf T}.\qquad\blacksquare
$$

**读法.** (2.2) 把协方差写成 $\mathrm{diag}(\pi)Z$ 的对称部分减去散粒项。$Z$ 是链的**基本矩阵**：它把"某点的涨落"传到"另一点的涨落"，其衰减率由谱隙定。Zb120 的 $\frac{1}{qM}I$ 是 $Z=I-\Pi$（无传播）的特例。

---

## §3 正则舞台：显式形式与模形式

> **推论 3.1（$d$-正则舞台）.** 设 $\Gamma$ 连通 $d$-正则，$P=D^{-1}A$，则 $I-P=L/d$，$Z=dL^{+}$，且
$$
\Sigma_\infty=\frac{2d}{q}L^{+}-\frac1q\Bigl(I-\frac Jq\Bigr).
\tag{3.1}
$$

*证明.* 由 $A=dI-L$ 得 $P=I-L/d$。在 $\mathbf 1^\perp$ 上 $(I-P+\Pi)=L/d$，逆为 $dL^{+}$；在 $\mathbf 1$ 上 $(I-P+\Pi)\mathbf 1=\Pi\mathbf 1=\mathbf 1$，逆为 $1$。故 $Z=dL^{+}+\Pi-\Pi=dL^{+}$。代入 (2.2)，$\pi=\frac{\mathbf 1}{q}$。$\blacksquare$

> **推论 3.2（模形式）.** 取 $L$ 的本征模 $\lambda>0$。则 $\Sigma_\infty$ 在该模上的本征值是
$$
\sigma(\lambda)=\frac{2d-\lambda}{q\lambda},
\tag{3.2}
$$
故高斯的精度（指数 $\frac12\delta^{\mathsf T}\Sigma^{-1}\delta$ 的系数）为
$$
\frac{1}{\sigma(\lambda)}=\frac{q\lambda}{2d-\lambda}\ \xrightarrow[\lambda\to0]{}\ \frac{q}{2d}\,\lambda .
\tag{3.3}
$$
长波模上二次型 $\propto \lambda$，即 $L$ 的 Dirichlet 型（系数 $\frac{q}{4d}$）；短波模上分母 $2d-\lambda$ 使系数变大。

*证明.* $L^{+}$ 在模 $\lambda$ 上取 $1/\lambda$；代入 (3.1) 并用 $J\delta=0$。$\blacksquare$

> **命题 3.3（二部舞台的退化模）.** 若 $\Gamma$ 是 $d$-正则二部图，取 $\chi_v=(-1)^{\text{部}(v)}$。则 $L\chi=2d\chi$，故 $\sigma(2d)=0$——交替模的方差为零（该模由游走的奇偶交替确定）。

*证明.* 二部图的每个顶点，其 $d$ 个邻点全在另一部，故 $(A\chi)_v=\sum_{u\sim v}\chi_u=d(-\chi_v)$，即 $L\chi=d\chi-A\chi=2d\chi$。代入 (3.2) 得 $\sigma=0$。$\blacksquare$

> **命题 3.4（Zb120 是 $P=\Pi$ 的特例）.** 取 $P=\Pi$（每步独立、在 $q$ 个符号上均匀）。则 $Z=I-\Pi$，
$$
\Sigma_\infty=\mathrm{diag}(\pi)-\pi\pi^{\mathsf T}=\frac1q\Bigl(I-\frac Jq\Bigr),
\tag{3.4}
$$
即 Zb120 推论 3.4 的 $\Sigma=\frac{1}{qM}(I-\frac Jq)$。

*证明.* $P=\Pi$ 给 $P^k=\Pi$（$k\ge1$），故 $Z=(I-\Pi)+\sum_{k\ge1}0=I-\Pi$。代入 (2.2)。$\blacksquare$

---

## §4 数值核验

脚本 `zb121_green_covariance.py`（四条判据的 FAIL 语义写在脚本头），数据 `zb121_green_covariance.json`。

| 舞台 | $q$ | $d$ | $\lvert\Sigma_M-\Sigma_\infty\rvert$，$M=8\to128$ | 与 (3.1) 之差 | $\Sigma_\infty$ 谱 |
|:--|--:|--:|:--|--:|:--|
| $K_4$ | 4 | 3 | $8.8\times10^{-3}\to5.5\times10^{-4}$ | $1.7\times10^{-16}$ | $0,\ 0.125$ |
| $P_4$ | 4 | 非正则 | $3.1\times10^{-2}\to1.9\times10^{-3}$ | — | $0,\ 0.667$ |
| $C_4$ | 4 | 2 | $5.6\times10^{-17}$（各 $M$） | $1.7\times10^{-16}$ | $0,\ 0.25$ |
| $C_6$ | 6 | 2 | $3.1\times10^{-2}\to1.9\times10^{-3}$ | $1.9\times10^{-15}$ | $0,\ 0.5$ |
| $Q_3$ | 8 | 3 | $1.1\times10^{-2}\to6.9\times10^{-4}$ | $5.4\times10^{-16}$ | $0,\ 0.25$ |
| $K_2$ | 2 | 1 | $0$（各 $M$） | $1.9\times10^{-16}$ | $0,\ 0$ |
| $K_5$ | 5 | 4 | $6.4\times10^{-3}\to4.0\times10^{-4}$ | $1.1\times10^{-16}$ | $0,\ 0.12$ |

三点读法：

1. **收敛阶**：$M$ 每翻 16 倍误差降 16 倍 ⟹ $O(1/M)$，与定理 2.3 的极限一致。
2. **两个硬特例自己验出来**：$K_2$ 上协方差恒为 $0$（二顶点游走是确定性交替，局部时间精确为 $\frac12$）；$C_4,C_6,Q_3$ 上 $\Sigma_\infty$ 的最小本征值为 $0$，即命题 3.3 的交替模。
3. **系数对账**：$K_4$ 上 $\Sigma_\infty$ 的系数 $0.125=(q-2)/q^2$；$K_5$ 上 $0.12=3/25$，都由 (3.1) 给出。

**判据说明**：$P_4$ 非正则；定理 2.3 的陈述按一般 $\pi$ 写出，(2.2) 对任意不可约可逆链给出。推论 3.1 的显式形式用 $d$-正则（$\pi=\mathbf 1/q$）。

---

## §5 记账

| 项 | 结论 | 类别 |
|:--|:--|:--|
| 转移核 $P=D^{-1}A$ | 命题 1.2 | **导出**（约束的均匀读法） |
| 协方差的 Green 形式 | 定理 2.3 | 导出 |
| 二次型 = Dirichlet 型（长波） | 推论 3.2 | 导出 |
| 谱隙 $\lambda_1$ | 舞台的谱 | **输入（I）**（Zb006 命题 4.0） |
| 散粒项 $-\frac1q(I-\frac Jq)$ | (3.1) 的修正 | 导出；短波模上不可略 |

**与 Zb120 的分工.** Zb120 的协方差是 $\frac{1}{qM}I$（无传播）；本篇是 $\frac{2d}{qM}L^{+}$ 加散粒修正（有传播）。两篇合起来是自由高斯的全貌：**权重来自计数（Zb120 定理 2.2），传播子来自舞台（本篇定理 2.3）**。

**与 Zb006 的接口.** (3.2) 的衰减率是 $\lambda_1$：关联长度 $\xi\propto1/\sqrt{\lambda_1}$。"质量间隙"因此在 Zero 的记账里落在 $\lambda_1$ 上——它是一个纯数（以格距为单位），不是新的有量纲常数。把它换成有量纲的量要锚（Zb050 定理 2.1）。

---

## §6 开放

1. **全分布**：本篇只算二阶矩。局部时间的联合分布收敛到高斯（中心极限）需要非周期性与鞅逼近——**开放（背靠 Zb049 定理 1.2）**。
2. **闭合词**：本篇的游走词不要求回到起点；闭合词（$\sum_v d_w(v)=0$，Zb001 命题 1.5）的局部时间协方差是另一件事——**开放（背靠 Zb004 定理 2.2）**。
3. **反射正性**：有了 $L$ 与图反射 $\theta$（无 $V_+\!-\!V_-$ 边），可以检验 $\langle f,\theta\Sigma_\infty f\rangle\ge0$——**开放（背靠 Zb018 定理 3.1）**。
4. **体积极限**：$q\to\infty$ 时 $\lambda_1$ 是否有一致下界，决定 (3.2) 的衰减是否一致——**开放（背靠 Zb054 定理 3.1）**。

**边界.** 本篇的范围是固定舞台上的局部时间二阶矩；不涉及质量间隙的数值、不涉及场振幅的量纲值、不涉及相互作用。
