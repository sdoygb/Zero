# Zb166 · 本构系数的锚账：λ 能不能由 a 与 c 组合出来，以及二阶项的可辨边界

> 篇号：Zb166
> 状态：正式篇（判定篇）
> 前置：Zb005（唯一有量纲锚与量纲账）、Zb050（比值可内生、绝对量需锚的分栏）、Zb008（差分能量）、Zb012（泊松）、Zb162（格距是单位）、Zb165（导纳依赖势的本构）
> 关联脚本：`ZeroGPU/src/zb166_anchor_ledger.py`
> 数据：`ZeroGPU/results/zb166_anchor_ledger.json`
> 登记日期：2026-12-09

## 摘要

Zb165 把导纳写成 $K=f((\varphi_i-\varphi_j)^2)=1+\lambda u+\nu u^2$，$\lambda,\nu$ 登记为具名条件（C）。本篇问两个问题：$\lambda$ 能不能由锚 $a$、$c$ 组合出来；二阶系数 $\nu$ 在什么强度上可辨。

$$
\boxed{\;\begin{aligned}
&\textbf{标度}:\quad \varphi\to s\varphi\ \Longrightarrow\ (\lambda,x)\to(\lambda/s^{2},\,sx),\qquad [\lambda]=[\varphi]^{-2};\\
&\textbf{锚账}:\quad \lambda=\tilde\lambda\,c^{-4}\ (\varphi\ \text{为引力势}),\qquad \mu:=\lambda a^{2}\ \text{才是格点无关的量};\\
&\textbf{非负}:\quad f(u)\ge0\ (u\ge0)\iff(\lambda\ge0,\nu\ge0)\ \text{或}\ (\lambda<0,\ \nu\ge\lambda^{2}/4);\\
&\textbf{二阶}:\quad N=L\varphi+2\lambda Q_3+3\nu Q_5,\qquad R=\lambda R_1+\nu R_2+O(2);\\
&\textbf{可辨}:\quad d_\ast=\sqrt{2\lambda/(3\nu)} .
\end{aligned}\;}
\tag{0.1}
$$

三条正面结果：$\lambda$ 的量纲里**没有长度幂**，所以 $a$ 不进入 $\lambda$，$c$ 只以势的量纲进入（§2）；二次本构的非负条件被算清（§4）；二阶项的一阶系数 $R_2=202.5$、强度标度 $s^5$，可辨阈值 $d_\ast$ 有闭式（§5）。

**一处记账**：$\lambda$ 与 $\nu$ 都是**具名条件（C）**。本篇给的是它们**与锚的关系**和**可辨边界**，不是它们的值。

**词表（本篇只此一义）**：本篇的 $\lambda$ 是**本构系数**（$K$ 对势差平方的系数）。它与超导里的电声耦合常数 $\lambda$（Zd009）是不同对象，不作交叉引用；$\nu$ 是二次本构的二阶系数。

---

## §0 判定表

| 问题 | 判定 | 依据 |
|:--|:--|:--|
| $\lambda$ 是无量纲数吗 | 不是：$[\lambda]=[\varphi]^{-2}$，随 $\varphi$ 的单位走 | §1，定理 1.1 |
| 什么组合与单位无关 | $\lambda\varphi^{2}$ | §1，命题 1.2 |
| $\lambda$ 能由 $a$ 组合出来吗 | $a$ 不进入：$\lambda$ 的量纲里没有长度幂 | §2，判定 2.1 |
| $c$ 进不进来 | 进：$\varphi$ 读作引力势时 $\lambda=\tilde\lambda c^{-4}$ | §2，判定 2.1 |
| $a$ 从哪条路进来 | 只在「本构写给梯度」时，以 $\mu=\lambda a^{2}$ 的形式 | §3，判定 3.1 |
| 连续极限下非线性还在吗 | $\lambda$ 固定则 $\propto a^{2}\to0$；$\mu$ 固定则存活 | §3，判定 3.2 |
| 二阶项什么时候可辨 | $|d|>d_\ast=\sqrt{2\lambda/(3\nu)}$ | §5，判定 5.3 |

---

## §1 $\lambda$ 的标度

> **定理 1.1（标度律）.** 把势整体乘 $s$、源同样乘 $s$。则
> $$
> N_{\lambda/s^{2}}(s\varphi)=s\,N_{\lambda}(\varphi),
> \tag{1.1}
> $$
> 故 $\varphi$ 解 $(\lambda,x)$ 当且仅当 $s\varphi$ 解 $(\lambda/s^{2},sx)$。

*证明.* 三项逐一验：$L(s\varphi)=sL\varphi$；$Q_3(s\varphi)=s^{3}Q_3(\varphi)$、$Q_5(s\varphi)=s^{5}Q_5(\varphi)$（逐边差的三次／五次齐次）。于是
$N_{\lambda/s^2}(s\varphi)=sL\varphi+2\tfrac{\lambda}{s^{2}}s^{3}Q_3+3\tfrac{\nu}{s^{2}}s^{5}Q_5=s\bigl[L\varphi+2\lambda Q_3+3\nu Q_5\bigr]$。$\blacksquare$

**推论（量纲）.** $K=1+\lambda u$ 无量纲、$u$ 的量纲是 $[\varphi]^{2}$，故
$[\lambda]=[\varphi]^{-2}$。

> **命题 1.2（不变组合）.** $\lambda\varphi^{2}$ 在 $\varphi\to s\varphi$ 下不变。

*证明.* $\lambda\varphi^{2}\to(\lambda/s^{2})(s\varphi)^{2}=\lambda\varphi^{2}$。$\blacksquare$

**机器核验（判据 A1–A3）.** 换单位 $s=2,3,-1.5$ 后逐边 $K$ 的最大偏差 $8.9\times10^{-16}$；恒等式 (1.1) 的两边逐点相同（偏差 $0.0$，基准残差 $1.8\times10^{-14}$）；$\lambda\varphi^{2}=0.37$ 在换单位前后一致。

**读法.** $\lambda$ 不是无量纲数。把它当成「纯数」去和 $a$、$c$ 比较，等于先默认了 $\varphi$ 的单位；而 $\varphi$ 的单位在库内由整数荷的归一化定（Zb012 定义 1.1 的源是整数），不是由 $a$ 或 $c$ 定。

---

## §2 锚账：$c$ 进、$a$ 不进

Zb005 的锚纪律：任何有量纲量 $=c_Xa^{n}$，同量纲比值是纯数，第二个锚须登记为一个无量纲比；Zb050 把它分成「比值」与「绝对量」两栏。

> **判定 2.1（$\lambda$ 的锚分解）.** 设势的量纲为 $[\varphi]$。
> **(i)** $[\lambda]=[\varphi]^{-2}$，其中**不含长度幂**；
> **(ii)** 若 $\varphi$ 读作引力势（$[\varphi]=$ 速度$^{2}$），则
> $$
> \lambda=\frac{\tilde\lambda}{c^{4}},
> \tag{2.1}
> $$
> $\tilde\lambda$ 是无量纲比，属 Zb005 意义上的**登记项**；
> **(iii)** $a$ 不出现在 (2.1) 里。

*证明.* (i) 是 §1 的推论。(ii)：$[\lambda]=({\rm 速度}^{2})^{-2}={\rm 速度}^{-4}$，而 $c$ 是唯一有量纲锚（Zb005 定义 4.1、Zb017 §4），故 $\lambda$ 只能是 $c^{-4}$ 乘一个纯数。(iii)：$a$ 是长度，$\lambda$ 的量纲里长度幂为零，故 $a$ 的幂次为零。$\blacksquare$

**读法.** 「把 $\lambda$ 接到 $a$ 上」这件事，在势差写法下没有通道——不是不知道配方，是量纲账上 $a$ 的指数被钉成零。能接的只有 $c$，而且只接到 $\varphi$ 的量纲上。

**锚的选择.** 本篇取 Zb005 定义 4.1 的 $c$。改用 Zb103 的 $v$ 作锚（$v$ 给质量与长度单位）时，(2.1) 的幂次不变：$\hbar$ 与 $v$ 只能组成长度与时间，速度仍只由 $c$ 表达，故 $\lambda$ 仍是 $c^{-4}$ 乘一个无量纲比，(iii) 同样成立。

---

## §3 势差与梯度：$a$ 进入的唯一方式

格点上势差与连续梯度差一个格距：$d_{ij}=\varphi_i-\varphi_j$ 对应 $a\,\partial_\mu\varphi$。把它代进本构：

$$
K=1+\lambda d^{2}=1+\lambda a^{2}(\partial\varphi)^{2}.
\tag{3.1}
$$

> **判定 3.1（$a$ 的入口）.** 定义
> $$
> \mu:=\lambda a^{2}.
> \tag{3.2}
> $$
> 则 $a$ 只以 $\mu$ 的形式出现：$\mu$ 的量纲是 $[\varphi]^{-2}$·长度$^{2}$，即 $\mu=\tilde\mu\,a^{2}/c^{4}$。**$\mu$ 是格点无关的量，$\lambda$ 不是。**

> **判定 3.2（连续极限的分叉）.** 固定一个物理梯度 $\partial\varphi$，令 $a$ 依次取 $1,\tfrac12,\tfrac14$：
> **(i)** $\lambda$ 固定时 $K-1=\lambda a^{2}(\partial\varphi)^{2}\propto a^{2}$；
> **(ii)** $\mu$ 固定时 $K-1=\mu(\partial\varphi)^{2}$ 与 $a$ 无关。

*证明.* 直接代入 (3.1) 与 (3.2)。$\blacksquare$

**机器核验（判据 D1、D2）.** $\lambda=0.1$、$\partial\varphi=1$：

| $a$ | $\lambda$ 固定：$K-1$ | $\mu$ 固定：$\lambda$ | $\mu$ 固定：$K-1$ |
|:--|:--|:--|:--|
| $1$ | $0.1$ | $0.1$ | $0.1$ |
| $1/2$ | $0.025$ | $0.4$ | $0.1$ |
| $1/4$ | $0.00625$ | $1.6$ | $0.1$ |

**判定（连续极限的两支）.** 第一列按 $1:0.25:0.0625$ 收缩，第二列恒为 $0.1$。所以「非线性在连续极限下存活」这件事，只对 $\mu$ 固定那一支成立；$\lambda$ 固定那一支把非线性压成 $O(a^{2})$，在连续极限下消失。

**读法.** 这一条把 Zb165 的判据说完整了：Zb165 的叠加残差 $\propto\lambda$ 是**格点上**的陈述。要问它在连续极限下留不留，先要说明写的是 $\lambda$ 还是 $\mu$。

---

## §4 二次本构的非负

> **定理 4.1（非负条件）.** 取 $f(u)=1+\lambda u+\nu u^{2}$。则
> $$
> f(u)\ge0\quad\text{对一切 }u\ge0
> \iff
> \bigl(\lambda\ge0,\ \nu\ge0\bigr)\ \text{或}\ \bigl(\lambda<0,\ \nu\ge\lambda^{2}/4\bigr).
> \tag{4.1}
> $$

*证明.* $f$ 是 $u$ 的二次多项式，$f(0)=1$。
$\lambda\ge0$：$u\ge0$ 上 $f\ge1+\nu u^{2}\ge1>0$（$\nu\ge0$）；$\nu<0$ 时 $u\to\infty$ 给 $f\to-\infty$。
$\lambda<0$：对称轴 $u_\ast=-\lambda/(2\nu)$（$\nu>0$）为正，最小值 $f(u_\ast)=1-\lambda^{2}/(4\nu)$，故 $f\ge0\iff\nu\ge\lambda^{2}/4$；$\nu\le0$ 时 $u\to\infty$ 给 $f\to-\infty$。$\blacksquare$

**机器核验（判据 B）.** $\lambda=-0.5$ 时 $\nu^\ast=0.0625$：取 $\nu=0.0625$ 得 $f_{\min}=0.0$（边界贴住），取 $\nu=0.0624$ 得 $f_{\min}=-0.0016$（跌破），取 $\nu=0.2$ 得 $f_{\min}=0.6875$。$\lambda=0.1$、$\nu=-0.01$ 给 $f_{\min}=-19.0$；$\lambda=-0.5$、$\nu=0$ 给 $f_{\min}=-24.0$。

**读法.** 二阶项不是自由加项：一旦 $\lambda<0$（负曲率，即「梯度大则导纳小」），$\nu$ 被 $\lambda^{2}/4$ 从下面顶住。这一条把 Zb165 定理 1.3 的 $\lambda\ge0$ 推广到 $\nu$。

---

## §5 二阶项与可辨边界

### 5.1 方程

$E=\frac12\sum\bigl(u+\lambda u^{2}+\nu u^{3}\bigr)$，$u=d^{2}$，故 $\partial E/\partial\varphi_i=\sum_j\bigl(d+2\lambda d^{3}+3\nu d^{5}\bigr)$：

> **定理 5.1（方程）.** $N(\varphi)=L\varphi+2\lambda Q_3(\varphi)+3\nu Q_5(\varphi)=-x$，其中 $Q_k{}_i=\sum_{j\sim i}(\varphi_i-\varphi_j)^{k}$。

### 5.2 一阶系数

> **命题 5.2（两阶系数）.** 叠加残差的一阶分解为
> $$
> R=\lambda R_1+\nu R_2+O(2),\qquad
> R_1=2\bigl\|L^{+}\Delta Q_3\bigr\|_\infty,\quad R_2=3\bigl\|L^{+}\Delta Q_5\bigr\|_\infty,
> \tag{5.2}
> $$
> 其中 $\Delta Q_k:=Q_k(\varphi_0^{\delta_1+\delta_2})-Q_k(\varphi_0^{\delta_1})-Q_k(\varphi_0^{\delta_2})$；且 $R_1\propto s^{3}$、$R_2\propto s^{5}$。

*证明.* 扰动论一阶：$\varphi_1^{(\lambda)}=-2L^{+}Q_3(\varphi_0)$、$\varphi_1^{(\nu)}=-3L^{+}Q_5(\varphi_0)$；代入三支解相减，零阶抵消。齐次性由 $Q_k$ 的 $k$ 次齐次给出。$\blacksquare$

**机器核验（判据 C）.** 同一配置（$P_{24}$，$\delta_1=e_{12}-e_3$、$\delta_2=e_{20}-e_8$）：

| 量 | 值 |
|:--|:--|
| $R_1$ | $27.000000$（整数，Zb165 同值） |
| $R_2$ | $202.500000$（半整数） |
| $R_1/s^{3}$，$s=1,2,3$ | $27.0$ 全同 |
| $R_2/s^{5}$，$s=1,2,3$ | $202.5$ 全同 |
| 一阶式的向量相对误差，$\lambda,\nu\sim10^{-5}$ | $3.0\times10^{-4}$ 至 $4.8\times10^{-3}$ |

误差随参数平方下降（$\nu=10^{-4},10^{-5},10^{-6}$ 给 $2.5\times10^{-2},2.5\times10^{-3},2.6\times10^{-4}$），故 (5.2) 是小参数展开，不是恒等式。

### 5.3 可辨阈值

一阶项与二阶项在同一处的比较：$3\nu|d|^{5}$ 对 $2\lambda|d|^{3}$。

> **判定 5.3（可辨阈值）.** 二阶项与一阶项等大之处为
> $$
> |d|_\ast=\sqrt{\frac{2\lambda}{3\nu}} .
> \tag{5.3}
> $$
> $|d|\ll d_\ast$ 时二阶项被一阶吞掉；$|d|\gg d_\ast$ 时二阶项主导。

*证明.* 比值 $\dfrac{3\nu d^{5}}{2\lambda d^{3}}=\dfrac{3\nu}{2\lambda}d^{2}$，令其为 $1$。$\blacksquare$

**机器核验（判据 C4）.** $\lambda=0.02$、$\nu=0.005$ 给 $d_\ast=\sqrt{8/3}=1.632993$；在该处二阶／一阶之比为 $1.000000000000$。

**读法.** 二阶项不是「更小的修正」那么简单：它的可辨性由一个**长度**（在势的单位下）$d_\ast$ 定。势差超过 $d_\ast$ 之后，一阶公式描述的图像本身失效。

---

## §6 记账表

| 要素 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| $[\lambda]=[\varphi]^{-2}$ | 标度律 | 导出 | 定理 1.1 |
| $\lambda\varphi^{2}$ 不变 | 单位无关组合 | 导出 | 命题 1.2 |
| $\lambda=\tilde\lambda c^{-4}$ | $\varphi$ 为引力势时的锚分解 | **导出（给定 $\varphi$ 的量纲）** | 判定 2.1 |
| $\tilde\lambda$ 的值 | 无量纲比 | **具名条件（C）** | 无额外约束 |
| $\mu=\lambda a^{2}$ | 格点无关的梯度耦合 | 导出 | 判定 3.1 |
| $f\ge0$ 的条件 | $\nu\ge\lambda^{2}/4$（$\lambda<0$） | 导出 | 定理 4.1 |
| $\nu$ 的值 | 二阶系数 | **具名条件（C）** | 同上 |
| $d_\ast$ | 可辨阈值 | 导出 | 判定 5.3 |

---

## §7 边界

- **开放（背靠 Zb165 判定 2.3）**：非线性方程的可解性。本篇的扰动论只用到线性算子 $L^{+}$ 与一阶展开，解的存在性仍留在 Zb165 的账上。
- **具名条件（C）**：$\tilde\lambda$、$\nu$ 的值；$f$ 在二次以上的形状。
- **结构选择（I）**：把「物体」读成顶点上的荷；舞台与截断 $k$；以及**本构写给势差还是梯度**——这一项决定了 $a$ 进不进入耦合常数。
- **数值事实（非定理）**：一阶式的误差系数（实测 $\mathrm{rel}/\nu\approx255$）是这一个配置的数，不做普适断言。

---

## 附：机器核验索引

| 判据 | 内容 | 结果 |
|:--|:--|:--|
| A1 | 换单位后 $K$ 不变 | $8.9\times10^{-16}$ |
| A2 | $N_{\lambda/s^{2}}(s\varphi)=sN_\lambda(\varphi)$ | 偏差 $0.0$ |
| A3 | $\lambda\varphi^{2}$ 不变 | $0.37$ 前后一致 |
| B | 非负条件与阈值 | $\nu^\ast=0.0625$；$0.0624$ 跌破 |
| C1 | $R_1$ | $27.000$ |
| C1′ | $R_2$ | $202.500$ |
| C2 | $R_1\propto s^{3}$、$R_2\propto s^{5}$ | 全同 |
| C3 | 一阶式的向量误差 | $\le4.8\times10^{-3}$ |
| C4 | $d_\ast$ | $1.633$；比值 $1.0$ |
| D1 | $\lambda$ 固定：$K-1\propto a^{2}$ | $1:0.25:0.0625$ |
| D2 | $\mu$ 固定：$K-1$ 与 $a$ 无关 | 恒 $0.1$ |

脚本 `ZeroGPU/src/zb166_anchor_ledger.py`，数据 `ZeroGPU/results/zb166_anchor_ledger.json`，$18/18$ 判据 PASS。
