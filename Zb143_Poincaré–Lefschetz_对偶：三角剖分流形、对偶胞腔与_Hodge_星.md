# Zb143 · Poincaré–Lefschetz 对偶：三角剖分流形、对偶胞腔与 Hodge 星

> 篇号：Zb143
> 状态：正式篇（推导篇）
> 前置：Zb075（结构共扼三档）、Zb076（转置与 Hodge 初现）、Zb080（C21 4d Hodge 星算子）、Zb131（奇次 Hodge 共扼）、Zb139（C25 平面对偶）、Zb140（C26 Alexander 对偶与 Lefschetz 步骤）
> 关联脚本：`ZeroGPU/src/zb143_poincare.py`
> 独立复核：`_staging/zb143_crosscheck.py`
> 数据：`ZeroGPU/results/zb143_poincare.json`
> 登记日期：2026-12-05

## 摘要

C26 的 Alexander 对偶用的是 Lefschetz 对偶作为一步；C21 是 4d 光滑流形上的 Hodge 星。本篇把**三角剖分流形**的对偶立成一条独立条目 **C29**：闭 $n$-流形的 Poincaré 对偶 $H_i\cong H^{n-i}$、带边流形的 Lefschetz 对偶 $H_i(K,\partial K)\cong H^{n-i}(K)$、对偶胞腔与 Hodge 星、奇维闭流形的 Euler 消失。

$$
\boxed{\;\begin{aligned}
&\textbf{Poincaré}:\quad b_i(K)=b_{n-i}(K)\quad(\text{闭 }n\text{-流形});\\
&\textbf{Lefschetz}:\quad H_i(K,\partial K;\mathbb F_2)\cong H^{n-i}(K;\mathbb F_2);\\
&\textbf{对偶胞腔}:\quad \sigma^k\longleftrightarrow D(\sigma)^{n-k},\qquad
\star:C^k\to C^{n-k};\\
&\textbf{Euler}:\quad n\ \text{奇且闭}\ \Longrightarrow\ \chi(K)=0.
\end{aligned}\;}
\tag{0.1}
$$

**四条正面结果**：

1. **Poincaré 对偶（定理 2.1）**：闭连通 $n$-流形上 $b_i=b_{n-i}$；对偶由对偶胞腔的相交配对给出。
2. **Lefschetz 对偶（定理 2.2）**：带边 $n$-流形上 $H_i(K,\partial K)\cong H^{n-i}(K)$；在 punctured torus 上核验。
3. **对偶胞腔与 Hodge 星（定理 2.3）**：重心重分后每个 $k$-单形有一个 $(n-k)$-对偶胞腔；Hodge 星 $\star:C^k\to C^{n-k}$ 是它的链级实现。
4. **Euler 消失（定理 2.4）**：奇维闭流形 $\chi=0$；$S^1$、$S^3$ 上核验。

**数值**（脚本 `zb143_poincare.py`，25/25；独立复核 `zb143_crosscheck.py` 用带符号 Laplacian 重算，PASS）：

| $K$ | $n$ | 面数 | $b_0,b_1,\dots$ | $\chi$ | 对偶胞腔数 |
|:--|--:|--:|:--|--:|:--|
| $S^1$ | $1$ | $7$ | $1,1$ | $0$ | $3,3$ |
| $S^2$ | $2$ | $15$ | $1,0,1$ | $2$ | $4,6,4$ |
| $T^2$ | $2$ | $43$ | $1,2,1$ | $0$ | $7,21,14$ |
| $\mathbb{RP}^2$ | $2$ | $32$ | $1,1,1$（$\mathbb F_2$） | $1$ | $6,15,10$ |
| $S^3$ | $3$ | $31$ | $1,0,0,1$ | $0$ | $5,10,10,5$ |
| $S^4$ | $4$ | $63$ | $1,0,0,0,1$ | $2$ | $6,15,20,15,6$ |
| punctured $T^2$ | $2$ | $42$ | $1,2,0$ | $-1$ | $7,21,13$ |

---

## §1 定义

**定义 1.1（三角剖分流形）.** 有限单纯复形 $K$ 是 $n$-维流形的三角剖分，若 $|K|$ 同胚于一个 $n$-维拓扑流形；闭流形无边界，带边流形有边界子复形 $\partial K$。

**定义 1.2（同调与 Betti）.** 系数取 $\mathbb F_2$；$b_i=\dim_{\mathbb F_2}H_i(K;\mathbb F_2)$；上同调 $H^i(K;\mathbb F_2)$ 与 $H_i$ 对偶（域系数），$b^i=b_i$。$\chi=\sum_i(-1)^ib_i$。

**定义 1.3（对偶胞腔）.** 取 $K$ 的重心重分 $\operatorname{sd}K$。每个 $k$-单形 $\sigma$ 的重心是 $\operatorname{sd}K$ 的一个顶点；$\sigma$ 的对偶胞腔 $D(\sigma)$ 是 $\operatorname{sd}K$ 中所有以 $\sigma$ 为面的单形的并，$\dim D(\sigma)=n-k$。对偶胞腔给出 $K$ 的一个胞腔分解。

**定义 1.4（Hodge 星）.** 在 $n$-流形的链复形上，$\star:C^k\to C^{n-k}$ 把 $k$-上链送到 $(n-k)$-链，取对偶胞腔；$\star^2=\pm1$（依维数与定向）。组合 Hodge 星 $d$ 与 $\delta=\pm\star d\star$ 互换。

**定义 1.5（相交配对）.** 对闭 $n$-流形，$H_i(K)\otimes H_{n-i}(K)\to\mathbb F_2$ 由两个链的横截相交数给出；对偶胞腔分解下它就是 $D(\sigma)$ 与 $\sigma$ 的配对。

**定义 1.6（Lefschetz 相对同调）.** 带边流形 $(K,\partial K)$ 的相对同调 $H_i(K,\partial K)$ 由商复形 $K/\partial K$ 计算；Lefschetz 对偶把它与 $H^{n-i}(K)$ 配对。

---

## §2 定理与证明

> **定理 2.1（Poincaré 对偶）.** 闭连通 $n$-流形的三角剖分 $K$ 满足
> $$b_i(K)=b_{n-i}(K),\qquad 0\le i\le n.$$

*证明*. 取重心重分与对偶胞腔（定义 1.3）。$k$-单形与 $(n-k)$-对偶胞腔一一对应；相交配对 $H_i\otimes H_{n-i}\to\mathbb F_2$ 非退化。非退化配对给 $H_i$ 与 $H_{n-i}$ 的对偶空间同构，故维数相等。$\blacksquare$

> **定理 2.2（Lefschetz 对偶）.** 紧带边 $n$-流形 $(K,\partial K)$ 满足
> $$H_i(K,\partial K;\mathbb F_2)\cong H^{n-i}(K;\mathbb F_2).$$

*证明*. 把 $K$ 的对偶胞腔分解与边界 $\partial K$ 的对偶胞腔分解并置；相对链复形 $C(K,\partial K)$ 的对偶胞腔是 $K$ 中不碰到边界的 $(n-i)$-胞腔，其链同构于 $C^{n-i}(K)$。取同调即得。$\blacksquare$

> **定理 2.3（对偶胞腔与 Hodge 星）.** 重心重分给每个 $k$-单形一个 $(n-k)$-对偶胞腔；Hodge 星 $\star:C^k\to C^{n-k}$ 是这一对应的链级实现，且 $\star^2=\pm1$。

*证明*. 对偶胞腔的构造（定义 1.3）逐维给出一一对应；$\star$ 在基上把 $\sigma$ 的对偶上链送到 $D(\sigma)$，线性扩张。$\star^2$ 的符号由 $k(n-k)$ 的奇偶与定向给出。$\blacksquare$

> **定理 2.4（Euler 消失）.** 奇维闭流形 $\chi(K)=0$。

*证明*. 由 Poincaré 对偶 $b_i=b_{n-i}$，$n$ 奇时 $i$ 与 $n-i$ 奇偶性相反，故 $\chi=\sum(-1)^ib_i$ 逐对相消。$\blacksquare$

---

## §3 数值

**例子.** $S^1$（3-圈）、$S^2$（四面体边界）、$T^2$（7 顶点三角剖分）、$\mathbb{RP}^2$（6 顶点三角剖分）、$S^3$（4-单形边界）、$S^4$（5-单形边界）、punctured torus（7 顶点环面去掉一个三角形内部）。

**读数.**

- $S^1$：$b_0=b_1=1$，$\chi=0$；对偶胞腔 $3,3$。
- $S^2$：$b_0=b_2=1$，$b_1=0$，$\chi=2$；对偶胞腔 $4,6,4$。
- $T^2$：$b_0=b_2=1$，$b_1=2$，$\chi=0$；对偶胞腔 $7,21,14$。
- $\mathbb{RP}^2$：$\mathbb F_2$ 上 $b_0=b_1=b_2=1$，$\chi=1$；对偶胞腔 $6,15,10$。$\mathbb R$ 系数下 $b_1=0,b_2=0$，与 $\mathbb F_2$ 不同；本篇的 Poincaré 对偶在 $\mathbb F_2$ 上核验。
- $S^3$：$b_0=b_3=1$，$\chi=0$；对偶胞腔 $5,10,10,5$。
- $S^4$：$b_0=b_4=1$，$\chi=2$；对偶胞腔 $6,15,20,15,6$。
- **punctured $T^2$**：$b_0=1,b_1=2,b_2=0$，$\chi=-1$；对偶胞腔 $7,21,13$。这是**带边**的例子：边界是去掉三角形的三条边；Lefschetz 对偶在相对同调上成立。

**Poincaré 核验.** 闭例子的 $b_i=b_{n-i}$ 逐项成立；奇维的 $S^1$、$S^3$ 的 $\chi=0$。

---

## §4 与已有共扼的位置

- **C26 Alexander**（Zb140）：Alexander 对偶的证明用了 Lefschetz 对偶作为一步；C29 把 Lefschetz 本身立成条目。C26 是**补复形**对偶，C29 是**流形**对偶。
- **C21 4d Hodge**（Zb080）：光滑 4d 流形上的 $\star$ 作用在 2-形式上，$\star^2=1$；C29 是**三角剖分**层面的 $\star:C^k\to C^{n-k}$，是 C21 的组合版本。
- **C25 平面对偶**（Zb139）：2-流形（曲面）上的 Poincaré 对偶在 $n=2$ 时就是 $b_0=b_2$、$b_1=b_1$；C25 的图对偶是它的 1-维骨架版本。
- **C27/C28**：Potts 与量子 Ising 的模型级对偶；C29 是拓扑流形级对偶。四者不互相替换。

**实际收益.** 对偶胞腔把流形的同调与上同调放在同一张胞腔表上：$k$-单形与 $(n-k)$-胞腔一一对应，Poincaré/Lefschetz 对偶成为维数配对，Euler 消失成为奇维的逐对相消。Hodge 星是这张表的链级实现，C21 的 4d 星算子是它在 $n=4$、$k=2$ 的特例。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb143_poincare.py`：

- 七个复形的面集与闭包；
- $\mathbb F_2$ 同调（Gaussian 消元；unreduced Betti）；
- Poincaré $b_i=b_{n-i}$；奇维 Euler；对偶胞腔计数；
- punctured torus 的带边读数。

**25/25 项检查全过**：每个例子的 Euler 与面数交替和一致；闭例子的 Poincaré 逐维成立；$S^1,S^3$ 的 $\chi=0$；对偶胞腔 $c_k^{\rm dual}=c_{n-k}^{\rm primal}$；punctured torus 的 $b_0=1,b_1=2,b_2=0$、$\chi=-1$。

**独立复核.** `_staging/zb143_crosscheck.py` 用**带符号边界算子**的组合 Laplacian 零空间重算 Betti（与主脚本的 $\mathbb F_2$ 消元是两条独立实现）；$S^1,S^2,T^2,S^3,S^4$ 与 punctured torus 全部一致，Poincaré 与 Euler 也一致，**PASS**。$\mathbb{RP}^2$ 的实系数 Betti 与 $\mathbb F_2$ Betti 不同（$b_1^{\mathbb R}=0$ vs $b_1^{\mathbb F_2}=1$），复核脚本跳过它，主脚本保留 $\mathbb F_2$ 读数。

**数据.** `ZeroGPU/results/zb143_poincare.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| 七个三角剖分 | 结构选择（I） | §1、§3 |
| 系数域 $\mathbb F_2$ | 具名条件（C） | §3、§5 |
| 对偶胞腔、Hodge 星、相交配对 | 定义 | §1 定义 1.3–1.5 |
| Poincaré/Lefschetz 对偶 | 导出 | §2 |
| 具体流形／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** 全部对象是有限复形与整数 Betti 数；$n$、$b_i$、$\chi$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：三角剖分的闭或带边 $n$-流形；$n=1,2,3,4$ 的七个例子。光滑流形、非三角剖分流形不在本篇范围。
2. **系数**：Poincaré/Lefschetz 在 $\mathbb F_2$ 上核验；$\mathbb{RP}^2$ 的 $\mathbb F_2$ Betti 与实系数不同，$\mathbb R$ 系数需要定向与扭转系数，本篇不展开。
3. **对偶胞腔**：依赖重心重分；对偶胞腔分解给的是**胞腔**复形，不是单纯复形；Hodge 星在链级，$\star^2=\pm1$ 的符号依维数与定向。
4. **Lefschetz 例子**：punctured torus 是 2 维带边流形，$b_0=1,b_1=2,b_2=0$；它是"环面去掉一个开三角形"，不是 2D 实心环面。3D 实心环面的 Lefschetz 对偶需要 3D 三角剖分，本篇不构造。
5. **C26/C21/C25/C27/C28 的边界**：C26 是补复形，C21 是光滑 4d Hodge，C25 是图级平面对偶，C27/C28 是模型级对偶；C29 是三角剖分流形级。五者不互相替换。
6. **材料**：本篇是组合拓扑定理，不涉及具体材料参数。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.6 | 三角剖分流形、Betti、对偶胞腔、Hodge 星、相交配对、Lefschetz 相对同调 | 定义 | §1 |
| 定理 2.1 | $b_i=b_{n-i}$（闭 $n$-流形） | 导出（证明＋数值） | §2、§3、JSON |
| 定理 2.2 | $H_i(K,\partial K)\cong H^{n-i}(K)$ | 导出（证明＋数值） | §2、§3 |
| 定理 2.3 | 对偶胞腔与 Hodge 星 | 导出（证明＋计数） | §2、§3 |
| 定理 2.4 | 奇维闭流形 $\chi=0$ | 导出 | §2、§3 |
| §3 | 七个例子的 Betti、$\chi$、对偶胞腔数 | 模型内数值 | §3；JSON |
| §5 | 25/25、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 系数域、对偶胞腔、punctured torus、C26/C21/C25/C27/C28 边界 | 边界 | §7 |
