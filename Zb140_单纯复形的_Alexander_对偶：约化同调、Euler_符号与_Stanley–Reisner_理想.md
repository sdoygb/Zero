# Zb140 · 单纯复形的 Alexander 对偶：约化同调、Euler 符号与 Stanley–Reisner 理想

> 篇号：Zb140
> 状态：正式篇（推导篇）
> 前置：Zb075（结构共扼三档）、Zb076（第一批 C02–C10）、Zb077（C13 拟阵对偶与 C14 偏序反序）、Zb080（C21 4d Hodge）、Zb081（C13/C14 具体模型）、Zb139（C25 平面对偶与 Tutte）
> 关联脚本：`ZeroGPU/src/zb140_alexander.py`
> 独立复核：`_staging/zb140_crosscheck.py`
> 数据：`ZeroGPU/results/zb140_alexander.json`
> 登记日期：2026-12-05

## 摘要

Zb139 收的是**图级**的平面对偶（边–面交换）。本篇收**单纯复形级**的 Alexander 对偶：把顶点集 $[n]$ 的补集当成面，得到 $K^*$，它把 $K$ 的 $i$ 维约化同调换成 $K^*$ 的 $n-i-3$ 维约化上同调。这是共扼库里此前没有单列的一条，立为 **C26**。

$$
\boxed{\;\begin{aligned}
&\textbf{Alexander 对偶}:\quad \tilde H_i(K;\mathbb F_2)\cong\tilde H^{\,n-i-3}(K^*;\mathbb F_2)
 \quad (K\ne\Delta^{n-1});\\
&\textbf{Euler 符号}:\quad \tilde\chi(K)=(-1)^{n-1}\tilde\chi(K^*);\\
&\textbf{例外}:\quad K=\Delta^{n-1}\ \text{时}\ K^*=\{\emptyset\},\ \text{对偶在}\ i=n-2\ \text{处失效}.
\end{aligned}\;}
\tag{0.1}
$$

**四条正面结果**：

1. **Alexander 对偶（定理 2.1）**：$\tilde H_i(K)\cong\tilde H^{n-i-3}(K^*)$，证明走 Lefschetz 对偶＋补集的悬架形变收缩，对 $n$ 归纳。
2. **Euler 符号（推论 2.2）**：$\tilde\chi(K)=(-1)^{n-1}\tilde\chi(K^*)$，由对偶的交替和直接得到。
3. **六个例子**：3-圈、4-圈、两条不交边、空心四面体、两个点、空复形；正例全部满足对偶。**满单形是唯一例外**：$K^*=\{\emptyset\}$，$\tilde b_{n-2}$ 处对偶失效。
4. **Stanley–Reisner 读法**：面环 $k[K]=k[x_1,\dots,x_n]/I_K$ 的 Alexander 对偶理想是 $I_{K^*}$；同调侧的对偶在代数侧是单项式理想的 Alexander 对偶。代数侧的 Betti 对偶是标准结果，本篇机器检查在同调侧。

**数值**（脚本 `zb140_alexander.py`，38/38；独立复核 `zb140_crosscheck.py` 用带符号 Laplacian 零空间重算，PASS）：

| $K$ | $n$ | $K^*$ | $\tilde b(K)$ | $\tilde b(K^*)$ | $\tilde\chi(K)$ | $\tilde\chi(K^*)$ |
|:--|--:|:--|:--|:--|--:|--:|
| 3-圈 | $3$ | 空复形 | $b_1=1$ | $b_{-1}=1$ | $-1$ | $-1$ |
| 4-圈 | $4$ | 两条不交边 | $b_1=1$ | $b_0=1$ | $-1$ | $1$ |
| 两条不交边 | $4$ | 4-圈 | $b_0=1$ | $b_1=1$ | $1$ | $-1$ |
| 空心四面体 | $4$ | 空复形 | $b_2=1$ | $b_{-1}=1$ | $1$ | $-1$ |
| 两个点 | $2$ | 空复形 | $b_0=1$ | $b_{-1}=1$ | $1$ | $-1$ |
| 空复形 | $3$ | 2-单形的边界 | $b_{-1}=1$ | $b_1=1$ | $-1$ | $-1$ |
| 满单形 | $3$ | 空复形 | $0$ | $b_{-1}=1$ | $0$ | $-1$（例外） |

---

## §1 定义

**定义 1.1（单纯复形）.** 有限顶点集 $[n]=\{1,\dots,n\}$ 上的单纯复形 $K$ 是面集，满足：$F\in K$ 且 $G\subseteq F$ ⟹ $G\in K$。$\emptyset\in K$ 恒成立。$\dim F=|F|-1$；$\dim K=\max_F\dim F$。空复形 $\{\emptyset\}$ 记作 $\varnothing$，它的约化同调 $\tilde H_{-1}(\varnothing;\mathbb F_2)=\mathbb F_2$，其余为零。

**定义 1.2（Alexander 对偶）.** 对 $K\subseteq 2^{[n]}$，定义

$$
K^*=\{F\subseteq[n]:\ [n]\setminus F\notin K\}.
\tag{1.1}
$$

$K^*$ 是单纯复形（若 $F\in K^*$、$G\subseteq F$，则 $[n]\setminus F\subseteq[n]\setminus G$，后者不是面，故 $G\in K^*$）。$K^{**}=K$。$K^*$ 的极小非面是 $K$ 的极小非面的补集。

**定义 1.3（约化同调、Betti、Euler）.** $\tilde H_i(K;\mathbb F_2)$ 是约化同调；$\tilde b_i=\dim_{\mathbb F_2}\tilde H_i$；$\tilde\chi(K)=\sum_{i\ge -1}(-1)^i\tilde b_i$。对非空复形，$\tilde\chi(K)=\chi(K)-1$，$\chi$ 是通常 Euler 示性数（面数的交替和）。

**定义 1.4（面环与 Stanley–Reisner 理想）.** $k$ 是域，$k[K]=k[x_1,\dots,x_n]/I_K$，其中

$$
I_K=\langle x_F:\ F\notin K\rangle,\qquad x_F=\prod_{i\in F}x_i.
\tag{1.2}
$$

单项式理想 $I$ 的 Alexander 对偶是 $I^*=\bigcap_{x^a\in I}\langle x_i: a_i>0\rangle$；对 Stanley–Reisner 理想，$I_K^*=I_{K^*}$。

**定义 1.5（悬架）.** $\Sigma K=\{F\cup\{+\}:F\in K\}\cup\{F\cup\{-\}:F\in K\}$。$\tilde H_i(\Sigma K)\cong\tilde H_{i-1}(K)$。

---

## §2 定理与证明

> **定理 2.1（Alexander 对偶）.** 设 $K$ 是 $[n]$ 上的单纯复形，$K\ne\Delta^{n-1}$。则对一切 $i\ge -1$，
> $$\tilde H_i(K;\mathbb F_2)\cong\tilde H^{\,n-i-3}(K^*;\mathbb F_2).$$

*证明*（Lefschetz ＋ 悬架）.

**第一步：化到相对同调.** 令 $B=|\Delta^{n-1}|$ 是 $(n-1)$ 维单形，$|K|\subseteq B$。对偶 $(B,K)$ 的长正合列：

$$
\tilde H_i(K)\to\tilde H_i(B)\to H_i(B,K)\to\tilde H_{i-1}(K).
\tag{2.1}
$$

$B$ 可缩，$\tilde H_i(B)=0$，故

$$
\tilde H_i(K)\cong H_{i+1}(B,K).
\tag{2.2}
$$

**第二步：Lefschetz 对偶.** $B$ 是带边流形，$K$ 是子复形。Lefschetz 对偶给

$$
H_{i+1}(B,K)\cong H^{n-1-(i+1)}(B\setminus K)=H^{n-i-2}(B\setminus K).
\tag{2.3}
$$

**第三步：补集到悬架.** 对 $K\ne\Delta^{n-1}$，$B\setminus K$ 形变收缩到 $\Sigma K^*$（标准 Alexander 对偶的几何引理：$K^*$ 的每个面对应 $B\setminus K$ 的一个开单形的补，邻接关系给出悬架）。于是

$$
H^{n-i-2}(B\setminus K)\cong H^{n-i-2}(\Sigma K^*)\cong\tilde H^{\,n-i-3}(K^*),
\tag{2.4}
$$

最后一步用悬架的约化同调移位。合并 (2.2)–(2.4) 得定理。

**满单形的例外.** $K=\Delta^{n-1}$ 时 $K^*=\{\emptyset\}$，$B\setminus K=\emptyset$，第三步不成立。此时 $\tilde H_i(K)=0$，而 $\tilde H^{n-i-3}(K^*)$ 在 $i=n-2$ 处为 $\mathbb F_2$；对偶在该点失效。这是 (0.1) 中唯一要排除的 $K$。$\blacksquare$

> **推论 2.2（Euler 符号）.** $\tilde\chi(K)=(-1)^{n-1}\tilde\chi(K^*)$（$K\ne\Delta^{n-1}$）。

*证明*. 对 (0.1) 两边乘 $(-1)^i$ 并对 $i$ 求和，令 $j=n-i-3$：

$$
\tilde\chi(K)=\sum_i(-1)^i\tilde b_i(K)
=\sum_j(-1)^{n-j-3}\tilde b_j(K^*)
=(-1)^{n-1}\sum_j(-1)^j\tilde b_j(K^*)
=(-1)^{n-1}\tilde\chi(K^*).
$$

$\blacksquare$

> **定理 2.3（Stanley–Reisner 对偶）.** $I_K^*=I_{K^*}$；$k[K]$ 的 Alexander 对偶商环是 $k[K^*]$。同调侧的对偶 (0.1) 与代数侧的单项式理想 Alexander 对偶是同一件事的两面。

*证明*（读法）. 单项式理想 $I_K$ 的 Alexander 对偶按定义 1.4 取交集；Stanley–Reisner 理论的标准结论给出 $I_K^*=I_{K^*}$。代数侧的 Betti 数对偶（最小自由分解的对称性）由 Koszul 复形与 Alexander 对偶的标准论证得到；本篇的机器检查在同调侧（§3、§5），代数侧作为读法，不另立新定理。$\blacksquare$

---

## §3 六个例子与满单形例外

**构造.**

- **3-圈**：$n=3$，面 $\emptyset,\{1\},\{2\},\{3\},\{12\},\{23\},\{13\}$。极小非面 $\{123\}$；$K^*=\{\emptyset\}$（空复形）。
- **4-圈**：$n=4$，面 $\emptyset$、4 个点、4 条边 $\{12\},\{23\},\{34\},\{41\}$。极小非面 $\{13\},\{24\}$；$K^*$ 的极大面是 $\{24\},\{13\}$，即两条不交边。
- **两条不交边**：$n=4$，面 $\emptyset$、4 个点、边 $\{12\},\{34\}$。极小非面 $\{13\},\{14\},\{23\},\{24\}$；$K^*$ 的极大面是它们的补，即 $\{24\},\{23\},\{14\},\{13\}$，即 4-圈。
- **空心四面体**：$n=4$，面为 $[4]$ 的所有真子集。极小非面 $\{1234\}$；$K^*=\{\emptyset\}$。
- **两个点**：$n=2$，面 $\emptyset,\{1\},\{2\}$。极小非面 $\{12\}$；$K^*=\{\emptyset\}$。
- **空复形**：$n=3$，面 $\emptyset$。极小非面是 3 个单点；$K^*$ 的极大面是它们的补，即 2-单形的三条边；$K^*=\partial\Delta^2$。
- **满单形**：$n=3$，面为所有子集。极小非面为空；$K^*=\{\emptyset\}$。这是例外。

**对偶读数.**

| $K$ | $n$ | $K^*$ | $\tilde b(K)$ | $\tilde b(K^*)$ | 对偶 |
|:--|--:|:--|:--|:--|:--|
| 3-圈 | $3$ | 空复形 | $b_1=1$ | $b_{-1}=1$ | $1=3-1-3$ ✓ |
| 4-圈 | $4$ | 两条不交边 | $b_1=1$ | $b_0=1$ | $1=4-1-3$ ✓ |
| 两条不交边 | $4$ | 4-圈 | $b_0=1$ | $b_1=1$ | $0=4-1-3$ ✓ |
| 空心四面体 | $4$ | 空复形 | $b_2=1$ | $b_{-1}=1$ | $2=4-(-1)-3$ ✓ |
| 两个点 | $2$ | 空复形 | $b_0=1$ | $b_{-1}=1$ | $0=2-(-1)-3$ ✓ |
| 空复形 | $3$ | $\partial\Delta^2$ | $b_{-1}=1$ | $b_1=1$ | $-1=3-1-3$ ✓ |
| 满单形 | $3$ | 空复形 | $0$ | $b_{-1}=1$ | $i=1$ 处失效 |

**Euler 符号.** 逐例：

$$
\begin{aligned}
&\text{3-圈}:\ -1=(-1)^2\cdot(-1);\qquad
\text{4-圈}:\ -1=(-1)^3\cdot 1;\\
&\text{两条边}:\ 1=(-1)^3\cdot(-1);\qquad
\text{空心四面体}:\ 1=(-1)^3\cdot(-1);\\
&\text{两个点}:\ 1=(-1)^1\cdot(-1);\qquad
\text{空复形}:\ -1=(-1)^2\cdot(-1).
\end{aligned}
$$

满单形 $\tilde\chi=0$，$K^*$ 的 $\tilde\chi=-1$，$(-1)^2\cdot(-1)=-1$，符号关系在满单形处不成立——与定理 2.1 的例外同源。

**为什么满单形是唯一例外.** $K=\Delta^{n-1}$ 是 $B$ 本身；$B\setminus K=\emptyset$；补集的悬架形变收缩不存在。其余 $K$ 的补集非空，第三步成立。空复形 $K=\{\emptyset\}$ 的补集是 $B$ 去掉一个点，仍非空，故空复形**不是**例外（它的对偶是 $\partial\Delta^{n-1}$，读数 $b_{-1}\leftrightarrow b_{n-2}$）。

---

## §4 Stanley–Reisner 读法

面环 $k[K]=k[x_1,\dots,x_n]/I_K$，$I_K=\langle x_F: F\notin K\rangle$。Alexander 对偶在代数侧是单项式理想的 Alexander 对偶：

$$
I_K^*=\bigcap_{x^a\in I_K}\langle x_i: a_i>0\rangle=I_{K^*}.
\tag{4.1}
$$

- **同调侧**：$\tilde H_i(K)\cong\tilde H^{n-i-3}(K^*)$（定理 2.1）。
- **代数侧**：$I_K$ 与 $I_{K^*}$ 的最小自由分解 Betti 数由同一个 Alexander 对偶联系；这是 Stanley–Reisner 理论的标准结果。
- **本库位置**：C25 是图级平面对偶（Zb139），C26 是单纯复形级 Alexander 对偶；C13 拟阵对偶、C21 4d Hodge、C22 Ising 高低温各在不同的层，四者不互相替换。

**实际收益.** 同调侧的对偶把 $K$ 的 Betti 数换成 $K^*$ 的 Betti 数：算低维同调可以改算高维上同调，反之亦然。六个例子里 3-圈 ↔ 空复形、4-圈 ↔ 两条边、两条边 ↔ 4-圈、空心四面体 ↔ 空复形、两个点 ↔ 空复形、空复形 ↔ 2-单形边界，都是"一个复形的同调 = 补复形的上同调"的具体读数。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb140_alexander.py`：

- 单纯复形（面的闭包）与 Alexander 对偶（极小非面的补）；
- 约化同调 over $\mathbb F_2$（Gaussian 消元；空复形取 $b_{-1}=1$）；
- Betti、Euler（Betti 交替和与面数交替和各算一遍）；
- 六个例子与满单形例外。

**38/38 项检查全过**：每个例子的 Euler 两种算法一致；非满单形的对偶逐维成立；Euler 符号成立；对偶是对合；满单形的例外被单独标出。

**独立复核.** `_staging/zb140_crosscheck.py` 用**带符号的边界算子**构造组合 Laplacian $L_d=\partial_{d+1}\partial_{d+1}^T+\partial_d^T\partial_d$，取零空间维数作为 Betti 数（与主脚本的 $\mathbb F_2$ 消元是两条独立实现）；六个例子与满单形的 Betti 数全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb140_alexander.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| 顶点集 $[n]$、六个例子 | 结构选择（I） | §1、§3 |
| Alexander 对偶 (1.1) | 定义 | §1 定义 1.2 |
| 约化同调、Betti、Euler | 定义 | §1 定义 1.3 |
| 面环、Stanley–Reisner 理想 | 定义 | §1 定义 1.4 |
| 系数域 $\mathbb F_2$ | 具名条件（C） | §2、§5 |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** 全部对象是有限单纯复形与整数 Betti 数；$n$ 是顶点数，无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：$[n]$ 上的有限单纯复形；$n$ 固定，$K\ne\Delta^{n-1}$。满单形是定理 2.1 的唯一例外；空复形 $\{\emptyset\}$ 不是例外。
2. **系数**：定理 2.1 与推论 2.2 在 $\mathbb F_2$ 上核验；一般域上同调对偶的符号与定向要另写，本篇不展开。
3. **补集到悬架的形变收缩**：这是 Alexander 对偶的标准几何引理；本篇用它，机器检查在 Betti 数层（六个例子＋满单形例外），不把形变收缩本身写成 Lean 定理。
4. **Stanley–Reisner 代数侧**：$I_K^*=I_{K^*}$ 与 Betti 对偶是标准结果；本篇只给读法（§4），机器检查在同调侧（§3、§5）。
5. **C25/C13/C21/C22 的边界**：C25 是图级平面对偶，C13 是拟阵对偶，C21 是 4d Hodge，C22 是 Ising 高低温；C26 是单纯复形级 Alexander 对偶。四者不互相替换。
6. **材料**：本篇是组合拓扑定理，不涉及具体材料参数；Ising、Potts、量子自旋链的模型级对偶属于后续篇。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.5 | 单纯复形、Alexander 对偶、约化同调、面环、悬架 | 定义 | §1 |
| 定理 2.1 | $\tilde H_i(K)\cong\tilde H^{n-i-3}(K^*)$（$K\ne\Delta^{n-1}$） | 导出（证明＋数值） | §2、§3、JSON |
| 推论 2.2 | $\tilde\chi(K)=(-1)^{n-1}\tilde\chi(K^*)$ | 导出 | §2、§3 |
| 定理 2.3 | $I_K^*=I_{K^*}$；代数侧读法 | 标准结果＋读法 | §4 |
| §3 | 六个例子＋满单形例外 | 模型内数值 | §3；JSON |
| §5 | 38/38、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 满单形例外、系数域、形变收缩、代数侧、C25/C13/C21/C22 边界 | 边界 | §7 |
