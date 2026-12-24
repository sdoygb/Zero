# Zd054 · 形变势两通道的应变判别：$\lambda$ 的对数压强导数给 on-site 份额

> 篇号：Zd054
> 状态：正式篇（推导篇）
> 前置：Zd014（边权对数导数 $n$）、Zd020（三段桥）、Zd021（形变势两通道 $\Xi_d$ 与 $n\varepsilon_F/t$）、Zd042（$\lambda$ 的不可识别性与结构界）、Zb005（舞台色散）、Zb072 §11（$N(0)$ 与 $\lambda$）
> 关联脚本：`ZeroGPU/src/zd054_strain_probe.py`
> 数据：`ZeroGPU/results/zd054_strain_probe.json`
> 登记日期：2026-12-24

## 摘要

Zd042 证明：在单带舞台上
$$\lambda=C\,(x+y)^2,\qquad x=\frac{\Xi_d}{t},\quad y=n\,\frac{\varepsilon_F}{t},\quad n=-\frac{\partial\ln t}{\partial\ln a},\tag{0.1}$$
$\lambda$ 只定 $|x+y|$，给定 $\lambda$ 的结构界 $[0,C(X+Y)^2]$ 同时含 $\lambda=0$ 与目标窗口 $\lambda=2$–$5$；缺少一个独立探针来分开 $x$ 与 $y$。本篇把 Zd042 §4 提到的「压强导数」写成显式关系：

$$
\boxed{\;\frac{\partial\ln\lambda}{\partial\ln a}=2n\,\frac{x}{x+y}=:2n\eta,\qquad
\frac{\partial\ln\lambda}{\partial P}=-\frac{2n}{3B}\,\frac{x}{x+y}\;}
\tag{0.2}
$$

其中 $a$ 是晶格常数、$B$ 是体弹模量、$P$ 是压强。**纯 hopping 通道（$x=0$）给零应变斜率；纯 on-site 通道（$y=0$）给斜率 $2n$；混合时斜率正比于 on-site 份额 $\eta=x/(x+y)$。** 因此 $(\lambda,\,\partial\ln\lambda/\partial P)$ 两个观测量配合 $\lambda=C(x+y)^2$ 可定出 $|x|$、$|y|$（整体符号由 $x,y$ 同号或异号另判），Zd042 的不可识别性在这两个量上被打开。

**三条结果**：

1. **应变导数（定理 2.1）**：在固定填充、幂律 hopping $t(a)\propto a^{-n}$（$n$ 常数）、$\Xi_d$ 与 $C$ 一阶不随 $a$ 变的条件下，$\partial\ln\lambda/\partial\ln a=2n x/(x+y)$。
2. **压强形式（命题 3.1）**：由 $d\ln a=-dP/(3B)$ 得 $\partial\ln\lambda/\partial P=-(2n/(3B))\,x/(x+y)$。
3. **判别（命题 3.2）**：给定 $\lambda$、$\partial\ln\lambda/\partial P$ 与 $B$，可得 $\eta=(x/(x+y))=-(3B/(2n))\partial\ln\lambda/\partial P$；配合 $|x+y|=\sqrt{\lambda/C}$，
$$|x|=\left|\eta\right|\sqrt{\lambda/C},\qquad |y|=\left|1-\eta\right|\sqrt{\lambda/C}.\tag{0.3}$$

**边界（随结果一起）**：式 (0.2) 是幂律舞台模型内的一阶关系；若 $\Xi_d$ 随 $a$ 变化（记其指数为 $m$），或 $n$ 本身随 $a$ 变化、$C$ 随 $a$ 变化，式 (0.2) 增加对应项（§4）。它不导出 $\lambda$ 本身，也不给任何具体材料的数值；压力导数 $\partial\ln\lambda/\partial P$ 是外部观测量（F），不在 JARVIS／MP 表的字段里。

---

## §1 记号与模型

**舞台与填充.** 取 Zb005 定理 1.2 的单带舞台
$$\varepsilon_k=t\bigl(\lambda_k-2d\bigr),\qquad \lambda_k=4\sum_{i=1}^d\sin^2\frac{k_i}{2},\tag{1.1}$$
填充 $\nu$ 固定；费米能写作
$$\varepsilon_F=t\,e,\qquad e:=\frac{\varepsilon_F}{t}.\tag{1.2}$$
在单带紧束缚里 $e$ 只由填充与带形 $\lambda_k$ 决定；均匀缩放 $a\to a(1+\delta)$ 且填充固定时，带形不变，故 $e$ 不随 $\delta$ 变。

**边权与两个形变势通道.** 由 Zd014 命题 1.1，边权 $t(a)$ 的对数导数
$$n:=-\frac{\partial\ln t}{\partial\ln a}\tag{1.3}$$
是形变势的结构内容；幂律模型取 $t(a)=t_0(a/a_0)^{-n}$，$n$ 为常数。由 Zd021 命题 1.1，带内矩阵元 $\langle k|\partial H/\partial\delta|k\rangle=\Xi_d-n\varepsilon_k$；在费米面上
$$n_{\rm eff}:=\frac{\Xi(k_F)}{t}=\frac{\Xi_d}{t}+n\,\frac{\varepsilon_F}{t}=x+y,\tag{1.4}$$
其中 $\delta:=\delta a/a_0$。$\Xi_d$ 是对角（on-site）形变势，$n\varepsilon_F/t$ 是非对角（hopping）通道。由 Zd021 命题 2.1、Zd042 (0.1)，
$$\lambda=C\,(x+y)^2,\qquad C=c_N\kappa^2g_L.\tag{1.5}$$

**应变导数.** 记
$$\delta:=\frac{\delta a}{a_0},\qquad \frac{\partial}{\partial\delta}\equiv\frac{\partial}{\partial\ln a}\quad\text{（在 }a=a_0\text{ 处）}.\tag{1.6}$$
下文所有导数在 $a=a_0$ 处取值；$B$ 为体弹模量（$B>0$）。

**假设（写清档位）.**

- **I** 单带舞台与幂律 hopping（$n$ 常数）；
- **C** 固定填充（无应变诱导的电荷转移）；
- **C** $\Xi_d$、$C$ 在均匀应变的一阶不随 $a$ 变；
- **F** $B$ 与 $\partial\ln\lambda/\partial P$ 是材料量／观测量。

---

## §2 应变导数

> **定理 2.1（$\lambda$ 的应变斜率）.** 在 §1 的假设下，均匀缩放 $a\to a(1+\delta)$ 时
> $$\frac{\partial\ln\lambda}{\partial\ln a}=2n\,\frac{x}{x+y}.\tag{2.1}$$

*证明.* 由 $t(a)=t_0(a/a_0)^{-n}$，$\partial\ln t/\partial\ln a=-n$。

1. **非对角通道 $y$**：$y=n e$，$n$ 常数、$e$ 不随 $\delta$ 变（固定填充与带形），故 $\partial y/\partial\delta=0$。
2. **对角通道 $x$**：$x=\Xi_d/t$，$\Xi_d$ 在 $\delta$ 下一阶不变，故
   $$\frac{\partial x}{\partial\delta}=x\left(\frac{\partial\ln\Xi_d}{\partial\delta}-\frac{\partial\ln t}{\partial\delta}\right)=x\,n .\tag{2.2}$$
3. **链式法则**：由 $\lambda=C(x+y)^2$ 与 $C$ 一阶不变，
   $$\frac{\partial\ln\lambda}{\partial\delta}=2\,\frac{x+y}{x+y}\frac{\partial(x+y)}{\partial\delta}\frac1{x+y}
   =\frac{2}{x+y}\frac{\partial x}{\partial\delta}
   =\frac{2nx}{x+y}.\quad\blacksquare\tag{2.3}$$

**读法.** 斜率不是 $\partial\ln\lambda/\partial\ln a=2n$——只有 $x$ 主导时才取到 $2n$。$y$ 通道在固定填充的均匀缩放下逐项抵消：$y=n\varepsilon_F/t$ 里 $\varepsilon_F$ 与 $t$ 同比缩放，而 $n$ 是常数，故 $y$ 不变；$x=\Xi_d/t$ 的分母 $t$ 变、分子 $\Xi_d$ 不变，故只有 $x$ 贡献斜率。

> **推论 2.2（两个纯通道）.** 在 (2.1) 下：
> - 纯 hopping（$x=0$）：$\partial\ln\lambda/\partial\ln a=0$；
> - 纯 on-site（$y=0$）：$\partial\ln\lambda/\partial\ln a=2n$；
> - 混合：斜率 $=2n\eta$，$\eta:=x/(x+y)$ 是 $x$ 在 $x+y$ 中的份额。

*证明.* 把 $x=0$ 或 $y=0$ 代入 (2.1)。$\blacksquare$

**数值核验（判据 S1）.** `ZeroGPU/src/zd054_strain_probe.py` 用 SymPy 化简 $\partial\ln\lambda/\partial\ln a-2nx/(x+y)=0$ 恒等；20 组随机 $(n,e,x,C)$ 的有限差分与解析式最大相对误差 $1.65\times10^{-10}$；纯 hopping 斜率 $0$、纯 on-site 斜率 $4$（$n=2$ 时 $2n=4$）。全部 PASS。

| $n$ | $\eta=0$ | $\eta=0.25$ | $\eta=0.5$ | $\eta=0.75$ | $\eta=1$ |
|--:|--:|--:|--:|--:|--:|
| $2$ | $0$ | $1.0$ | $2.0$ | $3.0$ | $4.0$ |
| $5$ | $0$ | $2.5$ | $5.0$ | $7.5$ | $10.0$ |

表：$\partial\ln\lambda/\partial\ln a=2n\eta$ 的取值（脚本 `slope_table`）。

---

## §3 压强形式与两通道判别

> **命题 3.1（压强形式）.** 在均匀体积形变下 $d\ln a=-dP/(3B)$（$B$ 为体弹模量，$P$ 为压强），于是
> $$\frac{\partial\ln\lambda}{\partial P}=-\frac{1}{3B}\frac{\partial\ln\lambda}{\partial\ln a}
> =-\frac{2n}{3B}\,\frac{x}{x+y}.\tag{3.1}$$

*证明.* 由 $d\ln a/dP=-1/(3B)$ 与 (2.1) 直接相乘。$\blacksquare$

**数值核验（判据 S2）.** 取 $n=2$、$x=0.3$、$y=0.5$、$B=2$，用 $a(P)=a_0e^{-P/(3B)}$ 数值微分：$\partial\ln\lambda/\partial P$ 数值 $-0.250000000$，解析 $-2n x/(3B(x+y))=-0.25$，相对误差 $3.5\times10^{-10}$。PASS。

> **命题 3.2（两通道的判别）.** 设 $\lambda>0$ 且 $\partial\ln\lambda/\partial P$ 可测。定义
> $$\eta:=-\frac{3B}{2n}\frac{\partial\ln\lambda}{\partial P}.\tag{3.2}$$
> 则在 §1 假设下 $\eta=x/(x+y)$，且配合 (1.5) 的 $|x+y|=\sqrt{\lambda/C}$ 得
> $$|x|=\left|\eta\right|\sqrt{\frac{\lambda}{C}},\qquad
> |y|=\left|1-\eta\right|\sqrt{\frac{\lambda}{C}}.\tag{3.3}$$
> 两通道的比值为 $x/y=\eta/(1-\eta)$（$1-\eta\ne0$）。整体的共同符号（$(x,y)\to(-x,-y)$）在 $\lambda$ 与斜率中都不显，式 (3.3) 只给绝对值；符号由 $x,y$ 同号或异号另判（同号时 $0\le\eta\le1$；异号时 $\eta<0$ 或 $\eta>1$）。

*证明.* 由 (3.1) 解出 $\eta=x/(x+y)$；再由 $|x+y|=\sqrt{\lambda/C}$ 得 $|x|=|\eta|\,|x+y|$、$|y|=|1-\eta|\,|x+y|$。$\blacksquare$

**读法.**

1. **斜率是 on-site 份额的读数**：$\eta$ 由 $\partial\ln\lambda/\partial P$ 直接给出；不需要先知道 $x$ 或 $y$。
2. **零斜率有内容**：若实验测得 $\partial\ln\lambda/\partial P\approx0$（在误差内），在 (2.1) 下给 $x\approx0$，即纯 hopping 通道；若测得非零斜率，则 on-site 通道不为零。反之，$y\approx0$ 时斜率应取 $2n$（$n=2$–$5$ 对应 $4$–$10$），这是可直接核对的量级。
3. **异号通道**：$x$ 与 $y$ 异号时 $x+y$ 可以很小（Zd042 §3 的抵消），但 $\eta=x/(x+y)$ 会落在 $[0,1]$ 外（负值或大于 $1$）——斜率的大小与符号因此也给出「抵消」这一支是否成立。
4. **与 Zd042 的关系**：Zd042 的结构界 $[0,C(X+Y)^2]$ 只用 $\lambda$ 一个数；加入 $\partial\ln\lambda/\partial P$ 后，两个观测约束两个未知 $(x,y)$（差整体符号），Zd042 的不可识别性在这两个量上被打开。**这不是新的 $\lambda$ 公式，而是为 $\lambda$ 补第二把尺。**

---

## §4 一般化与边界

### 4.1 一般化：$\Xi_d$ 与 $n$ 随 $a$ 变

若 $\Xi_d(a)\propto a^m$（$m\ne0$）且 $C$ 不变，则 $\partial\ln x/\partial\delta=m+n$，而 $y$ 仍不变（$n$ 常数、$e$ 常数），故
$$\frac{\partial\ln\lambda}{\partial\ln a}=2(m+n)\frac{x}{x+y}.\tag{4.1}$$
若 $n$ 本身随 $a$ 变（记 $n_1:=\partial n/\partial\ln a$），则 $\partial y/\partial\delta=e\,n_1$，式 (2.1) 变为
$$\frac{\partial\ln\lambda}{\partial\ln a}=2\,\frac{x(n+m)+e\,n_1}{x+y}.\tag{4.2}$$
若 $C$ 随 $a$ 变（记 $c_1:=\partial\ln C/\partial\ln a$），再加 $c_1$：
$$\frac{\partial\ln\lambda}{\partial\ln a}=c_1+2\,\frac{x(n+m)+e\,n_1}{x+y}.\tag{4.3}$$

*证明.* 对 $\ln\lambda=\ln C+2\ln(x+y)$ 逐项求导；$x$ 的导数为 $x(m+n)$，$y$ 的导数为 $e n_1$，$C$ 的导数为 $c_1$。$\blacksquare$

### 4.2 边界

1. **固定填充（C）**：应变诱导电荷转移时 $e=\varepsilon_F/t$ 变，$y$ 不再常数；式 (4.2) 的 $e n_1$ 不能吸收这一项，需要额外项 $\partial e/\partial\ln a$。
2. **幂律 hopping（I）**：$t(a)=t_0(a/a_0)^{-n}$ 是 Zd014 的结构模型；真实材料的 $t(a)$ 不必是单一幂律，$n$ 与 $n_1$、$m$ 的取值是材料量（C）。式 (4.1)–(4.3) 给出若偏离幂律，斜率会混入哪些项。
3. **$C$ 的一阶不变（C）**：$C=c_N\kappa^2g_L$ 中 $\kappa=k_Fa$ 由填充定，$c_N$ 由带形定；若应变改变带形（非刚带）或 $g_L$，$c_1$ 进式 (4.3)。
4. **一阶关系**：式 (0.2) 是 $a=a_0$ 处的一阶导数；有限压强下的 $\lambda(P)$ 偏离线性时，需要积分或分段处理。
5. **观测量（F）**：$\partial\ln\lambda/\partial P$ 不在 JARVIS／MP 表里；需压力实验（由 $T_c(P)$ 或 $\alpha^2F(P)$ 反演）或 DFPT 形变势／声子计算给出。$B$ 同样是材料量（C／F）。在拿到这一观测量之前，Zd042 的界仍是现有数据能给出的最窄结论。
6. **与配对、$T_c$ 的关系**：式 (0.2) 只判 $\lambda$ 的两通道份额；$T_c$ 还依赖 $\omega_{\log}$ 与 $\mu^*$（Zb072 §11）。压力下 $T_c$ 的导数包含 $\lambda$、$\omega_{\log}$、$\mu^*$ 三者的导数，不能直接把 $d\ln T_c/dP$ 当 $d\ln\lambda/dP$；本篇不给 $T_c$ 的压力公式。

---

## §5 记账

| 项 | 档位 | 依据 |
|:--|:--|:--|
| $t(a)=t_0(a/a_0)^{-n}$、$n$ 的定义 | 结构模型（I）／材料读数（F） | Zd014 命题 1.1 |
| $n_{\rm eff}=x+y$、$x=\Xi_d/t$、$y=n\varepsilon_F/t$ | 导出 | Zd021 命题 2.1；Zd042 定义 1.1 |
| $\lambda=C(x+y)^2$ | 导出（给定 $C$） | Zd021 命题 2.1；Zd042 (0.1) |
| 应变斜率 $\partial\ln\lambda/\partial\ln a=2nx/(x+y)$ | 定理 | 定理 2.1；判据 S1 |
| 纯 hopping／纯 on-site 端点 | 推论 | 推论 2.2；判据 S1 |
| 压强形式 $\partial\ln\lambda/\partial P=-(2n/(3B))\eta$ | 定理 | 命题 3.1；判据 S2 |
| 两通道判别 (3.2)–(3.3) | 定理 | 命题 3.2 |
| 一般化 (4.1)–(4.3) | 定理 | §4.1 |
| $\Xi_d,C,m,n_1,c_1$ 的值 | 材料量（C／F） | §1、§4.2 |
| $\partial\ln\lambda/\partial P$、$B$ | 外部观测量（F） | §4.2 第 5 条 |
| 固定填充、幂律 hopping、$C$ 一阶不变 | 具名条件（C）／结构选择（I） | §1 假设 |

---

## §6 数值核验摘要

| 判据 | 内容 | 结果 |
|:--|:--|:--|
| S1a | SymPy：$\partial\ln\lambda/\partial\ln a-2nx/(x+y)\equiv0$；一般 $m$ 的 (4.1) 差为 $0$ | PASS |
| S1b | 20 组随机参数有限差分 vs 解析式 | 最大相对误差 $1.65\times10^{-10}$，PASS |
| S1c | 纯 hopping 斜率 $0$；纯 on-site 斜率 $2n=4$ | PASS |
| S2 | 压强形式数值 $-0.250000000$ vs 解析 $-0.25$ | 相对误差 $3.5\times10^{-10}$，PASS |
| 表 | $n=2,5$、$\eta=0,\dots,1$ 的斜率表 | $2n\eta$ |

复跑：

```bash
cd /Users/oygb/Downloads/Zero
python3 ZeroGPU/src/zd054_strain_probe.py
```

输出 `ZeroGPU/results/zd054_strain_probe.json`。
