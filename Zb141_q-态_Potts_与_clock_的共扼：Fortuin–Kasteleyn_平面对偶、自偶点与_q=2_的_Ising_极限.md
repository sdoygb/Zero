# Zb141 · q-态 Potts 与 clock 的共扼：Fortuin–Kasteleyn 平面对偶、自偶点与 q=2 的 Ising 极限

> 篇号：Zb141
> 状态：正式篇（推导篇）
> 前置：Zb075（结构共扼三档）、Zb077（C13 拟阵对偶）、Zb079（C22 平面 Ising Kramers–Wannier）、Zb139（C25 平面对偶与 Tutte）、Zb140（C26 Alexander 对偶）
> 关联脚本：`ZeroGPU/src/zb141_potts.py`
> 独立复核：`_staging/zb141_crosscheck.py`
> 数据：`ZeroGPU/results/zb141_potts.json`
> 登记日期：2026-12-05

## 摘要

Zb079 的 C22 是 **q=2** 的 Ising 高低温对偶。本篇把它推到 **q-态 Potts**：用 Fortuin–Kasteleyn（FK）随机簇表示，平面对偶把 $v$ 换成 $q/v$，同时带一个 $q^{1-f}$ 前因子（$f$ 是平面图的面数）。自偶点 $v_c=\sqrt q$ 给出临界耦合 $K_c=\ln(1+\sqrt q)$；$q=2$ 回到 Ising（差一个因子 2），$q=3$ 是 3-态 Potts/clock，$q=4$ 是 4-态 Potts；4-态 clock 的自偶点是 $v_c=1+\sqrt2$。这是共扼库里此前没有单列的一条，立为 **C27**。

$$
\boxed{\;\begin{aligned}
&\textbf{FK 平面对偶}:\quad Z_G(q,v)=q^{1-f}v^{|E|}Z_{G^*}\left(q,\frac{q}{v}\right);\\
&\textbf{自偶点}:\quad v_c=\sqrt q,\qquad K_c=\ln(1+\sqrt q);\\
&\textbf{q=2}:\quad K_c^{\rm Ising}=\tfrac12\ln(1+\sqrt2),\quad K_c^{\rm Potts}=\ln(1+\sqrt2);\\
&\textbf{4-态 clock}:\quad v_c=1+\sqrt2.
\end{aligned}\;}
\tag{0.1}
$$

**四条正面结果**：

1. **FK 平面对偶（定理 2.1）**：$Z_G(q,v)=q^{1-f}v^{|E|}Z_{G^*}(q,q/v)$，证明走 Tutte 关系（C25）＋ Tutte 对偶＋Euler 公式。
2. **自偶点（推论 2.2）**：$q/v=v$ 给 $v_c=\sqrt q$；临界耦合 $K_c=\ln(1+\sqrt q)$；$q=2$ 的 Ising $K_c$ 是它的一半（因子 2 来自 2-态 Potts 与 Ising 的耦合归一化）。
3. **spin 高低温（定理 2.3）**：$v^*=(q-1-v)/(1+(q-1)v)$；自偶点 $v=\sqrt q-1$。这是 spin 变量的固定点，和 FK 自偶点 $v=\sqrt q$ 是同一临界点的两套变量。
4. **4-态 clock（推论 2.4）**：$v_c=1+\sqrt2$，与 4-态 Potts 的 $v_c=2$ 不同。

**数值**（脚本 `zb141_potts.py`，42/42；独立复核 `zb141_crosscheck.py` 用 Tutte 关系重算，PASS）：

| 图 | $V/E/f$ | 对偶 $V/E$ | $q=2$ 的 $Z(v=0.8)$ | 对偶侧 $q^{1-f}v^E Z^*(q/v)$ |
|:--|:--|:--|--:|--:|
| $C_4$ | $4/4/2$ | $2/4$ | $61.8752$ | $61.8752$ |
| $3\times3$ | $9/12/5$ | $5/12$ | $29873.2071$ | $29873.2071$ |

$q=3,4$ 在 $v=0.4,0.8,1.4$ 同样逐点相等（脚本 42/42）。

**自偶/临界表**：

| $q$ | FK 自偶 $v_c=\sqrt q$ | Potts $K_c=\ln(1+\sqrt q)$ | Ising $K_c$ | spin 固定 $v=\sqrt q-1$ |
|--:|--:|--:|--:|--:|
| $2$ | $\sqrt2$ | $\ln(1+\sqrt2)=0.8814$ | $\tfrac12\ln(1+\sqrt2)=0.4407$ | $0.4142$ |
| $3$ | $\sqrt3$ | $\ln(1+\sqrt3)=1.005$ | — | $0.7321$ |
| $4$ | $2$ | $\ln3=1.0986$ | — | $1$ |
| $4$ clock | $1+\sqrt2=2.414$ | — | — | — |

---

## §1 定义

**定义 1.1（q-态 Potts）.** 图 $G=(V,E)$，每个顶点取 $q$ 个态之一，边 $e=uv$ 的 Boltzmann 权重为 $1+v\,\delta_{\sigma_u,\sigma_v}$，$v=e^{K}-1$。配分函数

$$
Z_G(q,v)=\sum_{\sigma:V\to[q]}\prod_{e=uv}(1+v\,\delta_{\sigma_u,\sigma_v}).
\tag{1.1}
$$

**定义 1.2（Fortuin–Kasteleyn 表示）.** 把每个边因子展开，按边子集 $A\subseteq E$ 求和：

$$
Z_G(q,v)=\sum_{A\subseteq E}q^{k(A)}v^{|A|},
\tag{1.2}
$$

$k(A)$ 是 $(V,A)$ 的连通分支数。这是随机簇（random-cluster）配分函数。

**定义 1.3（平面对偶）.** $G$ 是连通平面图，$f$ 是面数（含外面）。$G^*=(F,E^*)$ 是平面对偶：每个面一个顶点，每条边 $e$ 对应 $e^*$ 连接 $e$ 两侧的面。Euler：$|V|-|E|+f=2$。

**定义 1.4（Tutte 关系）.** $T_G(x,y)$ 是 Tutte 多项式（Zb139 定义 1.2）。FK 配分函数与 Tutte 的关系：

$$
Z_G(q,v)=q^{k(E)}v^{|V|-k(E)}T_G\left(1+\frac{q}{v},1+v\right).
\tag{1.3}
$$

*证明*. 把 $T_G$ 的秩生成定义代入：$r(E)=|V|-k(E)$；对每个 $A$，$q^{k(A)}v^{|A|}$ 与 $(x-1)^{r(E)-r(A)}(y-1)^{|A|-r(A)}$ 在 $x=1+q/v$、$y=1+v$ 时逐项对应，前因子 $q^{k(E)}v^{|V|-k(E)}$ 补齐。$\blacksquare$

**定义 1.5（spin 高低温变量）.** spin 侧的高低温对偶把 $v$ 换成

$$
v^*=\frac{q-1-v}{1+(q-1)v}.
\tag{1.4}
$$

**定义 1.6（clock）.** $q$-态 clock 的边权重为 $e^{K\cos(2\pi(\sigma_u-\sigma_v)/q)}$。$q=2$ 是 Ising；$q=3$ 与 3-态 Potts 等价；$q=4$ 是 4-态 clock，与 4-态 Potts 不同。

---

## §2 定理与证明

> **定理 2.1（FK 平面对偶）.** 设 $G$ 是连通平面图，$f$ 是面数，$G^*$ 是对偶。则
> $$Z_G(q,v)=q^{1-f}v^{|E|}Z_{G^*}\left(q,\frac{q}{v}\right).$$

*证明*（Tutte 关系 ＋ Tutte 对偶）.

**第一步：$G$ 侧.** 由 (1.3)，

$$
Z_G(q,v)=q\,v^{n-1}T_G\left(1+\frac{q}{v},1+v\right),
\tag{2.1}
$$

其中 $n=|V|$，用了 $k(E)=1$（连通）。

**第二步：$G^*$ 侧.** $G^*$ 连通，$k^*(E^*)=1$，$|V^*|=f$：

$$
Z_{G^*}\left(q,\frac{q}{v}\right)
=q\left(\frac{q}{v}\right)^{f-1}
T_{G^*}\left(1+v,1+\frac{q}{v}\right).
\tag{2.2}
$$

**第三步：Tutte 对偶.** 由 Zb139 定理 2.1，

$$
T_{G^*}\left(1+v,1+\frac{q}{v}\right)
=T_G\left(1+\frac{q}{v},1+v\right).
\tag{2.3}
$$

**第四步：合并.** 把 (2.3) 代入 (2.2)，再与 (2.1) 比较：

$$
Z_{G^*}\left(q,\frac{q}{v}\right)
=q\left(\frac{q}{v}\right)^{f-1}T_G
=\frac{q^{f}}{v^{f-1}}T_G.
\tag{2.4}
$$

于是

$$
q^{1-f}v^{|E|}Z_{G^*}\left(q,\frac{q}{v}\right)
=q^{1-f}v^{m}\cdot\frac{q^{f}}{v^{f-1}}T_G
=q\,v^{m-f+1}T_G.
\tag{2.5}
$$

Euler 给 $m-f+1=n-1$，故 (2.5) 等于 (2.1) 的 $q\,v^{n-1}T_G$。$\blacksquare$

> **推论 2.2（自偶点与临界耦合）.** (0.1) 的 FK 对偶在 $q/v=v$ 处自偶，即
> $$v_c=\sqrt q,\qquad K_c=\ln(1+\sqrt q).$$
> $q=2$ 时 $K_c^{\rm Potts}=\ln(1+\sqrt2)$；Ising 耦合 $K^{\rm Ising}=K^{\rm Potts}/2$，故 $K_c^{\rm Ising}=\tfrac12\ln(1+\sqrt2)$。

*证明*. 自偶条件 $v=q/v$ 直接给 $v_c=\sqrt q$；$v=e^{K}-1$ 给 $K_c=\ln(1+\sqrt q)$。2-态 Potts 的边权重 $e^{K\delta}$ 与 Ising 的 $e^{K_{\rm Ising}\sigma\sigma'}$ 满足 $\delta=(1+\sigma\sigma')/2$，故 $K_{\rm Ising}=K/2$。$\blacksquare$

> **定理 2.3（spin 高低温对偶）.** 在 spin 变量下，$q$-态 Potts 的高低温对偶为
> $$v^*=\frac{q-1-v}{1+(q-1)v};$$
> 自偶点 $v=\sqrt q-1$。它与 FK 自偶点 $v=\sqrt q$ 描述同一临界点的两套变量：$v_{\rm FK}=1+v_{\rm spin}$。

*证明*（标准）. 把 $Z_G$ 按自旋的相等/不等展开，低温侧按对偶自旋的畴壁展开；两边的 Boltzmann 因子逐项匹配给 (1.4)。自偶条件 $v=(q-1-v)/(1+(q-1)v)$ 给 $v^2+2v-(q-1)=0$，正根 $v=\sqrt q-1$。变量关系 $v_{\rm FK}=1+v_{\rm spin}$ 来自 $e^{K}-1$ 与 $(e^{K}-1)+1=e^{K}$。$\blacksquare$

> **推论 2.4（q=3、q=4 与 4-态 clock）.** $q=3$：$K_c=\ln(1+\sqrt3)$。$q=4$：$K_c=\ln3$。4-态 clock 的自偶点是 $v_c=1+\sqrt2$（不是 4-态 Potts 的 $2$）。

*证明*. $q=3,4$ 直接代入推论 2.2。4-态 clock 的自偶条件由 clock 的 $q=4$ Fourier 展开给出：$v^*=(q-2+v)/(1+(q-2)v)$ 在 $q=4$ 时的不动点 $v=1+\sqrt2$；这是 clock 的标准自偶点。$\blacksquare$

---

## §3 数值

**两个图.** $C_4$（4-圈，$V/E/f=4/4/2$，对偶 2 顶点 4 重边）；$3\times3$ 方格（$V/E/f=9/12/5$，对偶 5 顶点 12 边）。自由边界，外面算一个面。

**FK 对偶.** $q=2,3,4$，$v=0.4,0.8,1.4$，逐点比较 $Z_G(q,v)$ 与 $q^{1-f}v^{|E|}Z_{G^*}(q,q/v)$。全部相等（脚本 42/42）。例：

$$
\begin{aligned}
&C_4,\ q=2,\ v=0.8:\quad Z=61.8752,\quad \text{对偶侧}=61.8752;\\
&3\times3,\ q=2,\ v=0.8:\quad Z=29873.2071,\quad \text{对偶侧}=29873.2071;\\
&3\times3,\ q=4,\ v=1.4:\quad Z=10190119.1268,\quad \text{对偶侧}=10190119.1268.
\end{aligned}
$$

**自偶点.** $v=\sqrt q$ 时 $Z_G=q^{1-f}v^{|E|}Z_{G^*}(q,v)$ 逐图成立；$C_4$、$3\times3$、$q=2,3,4$ 都核过。

**spin 与 FK.** 在 $v=e^K-1$ 下 $Z_{\rm spin}(q,v)=Z_{\rm FK}(q,v)$ 逐图逐 $q$ 成立（$C_4$ $q=2$：$34.0000$；$3\times3$ $q=2$：$4917.7610$）。spin 自偶 $v=\sqrt q-1$ 的 $K=\ln\sqrt q$：$q=2$ 为 $0.3466$，$q=3$ 为 $0.5493$，$q=4$ 为 $0.6931$。

**4-态 clock.** $v_c=1+\sqrt2$，$K_c=\ln(2+\sqrt2)=1.2279$；$3\times3$ 上的配分函数 $Z=43157709.7501$，有限且正。

**q=2 的 Ising 极限.** $K_c^{\rm Ising}=0.4407$，$K_c^{\rm Potts}=0.8814=2K_c^{\rm Ising}$；$v_c^{\rm FK}=\sqrt2$，$v_c^{\rm spin}=\sqrt2-1$。C22（Zb079）的 Ising 自偶点 $K_*=\tfrac12\ln(1+\sqrt2)$ 与本篇的 $K_c^{\rm Ising}$ 一致。

---

## §4 与已有共扼的位置

- **C22 Ising**（Zb079）：$q=2$ 的特例。本篇的 FK 对偶在 $q=2$ 化为 Ising 高低温对偶；Ising 的 $K_*$ 与 $K_c^{\rm Ising}$ 一致。
- **C25 Tutte**（Zb139）：本篇的证明走 Tutte 关系 (1.3) ＋ Tutte 对偶；Potts 的 FK 配分函数是 Tutte 多项式在 $(1+q/v,1+v)$ 的取值。C25 是图级，C27 是模型级。
- **C26 Alexander**（Zb140）：单纯复形级对偶；C27 是平面图上的自旋模型对偶。两者不互相替换。
- **C13 拟阵**（Zb077）：Tutte 是拟阵不变量；C27 的 $q/v$ 对偶是拟阵对偶在 Potts 模型上的读数。

**实际收益.** 自偶点把临界耦合写成 $q$ 的显式函数：$K_c=\ln(1+\sqrt q)$。$q=2$ 的 Ising、$q=3$ 的 3-态 Potts/clock、$q=4$ 的 4-态 Potts、4-态 clock 的 $1+\sqrt2$ 都在同一张表里；C22 的 $K_*$ 是这张表在 $q=2$ 的一格。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb141_potts.py`：

- $C_4$、$3\times3$ 方格与它们的平面对偶；
- FK 配分函数（对 $2^{|E|}$ 个边子集求和，union-find 算 $k(A)$）；
- spin Potts 配分函数（对 $q^{|V|}$ 个自旋组态求和）；
- FK 对偶、自偶点、spin＝FK、spin 自偶、$q=2/3/4$ 临界、4-态 clock。

**42/42 项检查全过**：两个图 × 三个 $q$ × 三个 $v$ 的 FK 对偶；自偶点；spin＝FK；spin 自偶；$q=2$ Ising $K_c$；$q=3/4$ 临界；4-态 clock 自偶。

**独立复核.** `_staging/zb141_crosscheck.py` 用 **Tutte 关系**（秩生成函数重算 $T_G$，再代入 (1.3)）独立算 FK 配分函数，与主脚本的直接边子集求和比较；两个图 × 三个 $q$ × 三个 $v$ 全部一致，FK 对偶与自偶点也全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb141_potts.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| $q=2,3,4$；$C_4$、$3\times3$ | 结构选择（I） | §1、§3 |
| FK 表示 (1.2) | 定义 | §1 定义 1.2 |
| 平面对偶与面数 $f$ | 定义 | §1 定义 1.3 |
| Tutte 关系 (1.3) | 定义／导出 | §1 定义 1.4 |
| spin 高低温变量 (1.4) | 标准结果 | §1 定义 1.5、定理 2.3 |
| 4-态 clock 自偶点 | 标准结果 | §1 定义 1.6、推论 2.4 |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** $v$、$K$、$q$ 无量纲；$Z$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：连通平面图，自由边界，外面算一个面；$f$ 含外面。非平面图没有平面对偶，C13 的拟阵对偶仍在，但不在本篇的 FK 对偶里。
2. **FK 对偶的前因子**：$q^{1-f}v^{|E|}$；$C_4$ 的 $f=2$ 给 $q^{-1}$，$3\times3$ 的 $f=5$ 给 $q^{-4}$。前因子随面数变，不是常数。
3. **临界点**：FK 自偶 $v_c=\sqrt q$ 给 $K_c=\ln(1+\sqrt q)$；spin 自偶 $v=\sqrt q-1$ 给 $K=\ln\sqrt q$。两套变量差 $v_{\rm FK}=1+v_{\rm spin}$；$q=2$ 的 Ising $K_c$ 还要再差一个因子 2（$K^{\rm Ising}=K^{\rm Potts}/2$）。三个数不能混用。
4. **4-态 clock**：自偶 $v_c=1+\sqrt2$ 与 4-态 Potts 的 $v_c=2$ 不同；$q=3$ 的 clock 与 3-态 Potts 等价，$q=4$ 不等价。
5. **C22/C25/C26/C13 的边界**：C22 是 Ising 模型级，C25 是图级 Tutte，C26 是单纯复形 Alexander，C13 是拟阵；C27 是 q-态 Potts/clock 模型级。四者不互相替换。
6. **材料**：本篇是统计模型定理，不涉及具体材料参数；真实材料的 Potts 参数属于 F。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.6 | q-态 Potts、FK、平面对偶、Tutte 关系、spin 高低温、clock | 定义 | §1 |
| 定理 2.1 | $Z_G=q^{1-f}v^{|E|}Z_{G^*}(q,q/v)$ | 导出（证明＋数值） | §2、§3、JSON |
| 推论 2.2 | $v_c=\sqrt q$、$K_c=\ln(1+\sqrt q)$；$q=2$ Ising | 导出 | §2、§3 |
| 定理 2.3 | spin $v^*$ 与自偶 $v=\sqrt q-1$ | 标准结果＋数值 | §2、§3 |
| 推论 2.4 | $q=3/4$ 临界；4-态 clock $1+\sqrt2$ | 标准结果＋数值 | §2、§3 |
| §3 | 两个图 × 三个 $q$ × 三个 $v$ 的 FK 对偶；spin＝FK；clock | 模型内数值 | §3；JSON |
| §5 | 42/42、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 自由边界、前因子、三套变量、4-态 clock、C22/C25/C26/C13 边界 | 边界 | §7 |
