# Zb153 · mirror 的几何物理读数：quintic 的 Yukawa 耦合与 Gromov–Witten 瞬子数

> 篇号：Zb153
> 状态：正式篇（推导篇）
> 前置：Zb150（C36 mirror symmetry）、Zb147（C33 Koszul 对偶）、Zb080（C21 4d Hodge 与电磁对偶）、Zb152（量子平面与 Hilbert 级数）
> 关联脚本：`ZeroGPU/src/zb153_gw.py`
> 独立复核：`_staging/zb153_crosscheck.py`
> 数据：`ZeroGPU/results/zb153_gw.json`
> 登记日期：2026-12-06

## 摘要

C36 给了 quintic 的 Hodge 数交换。本篇把 **mirror 的几何物理读数** 立成它的延续：quintic 的 Yukawa 耦合是 $H^{2,1}$ 上的对称三张量，$h^{2,1}=101$；属 0 的 Gromov–Witten 瞬子数是 $n_1=2875$、$n_2=609250$、$n_3=317206375$，与 $h^{1,1}=1$ 的 A-model 侧对应。

$$
\boxed{\;\begin{aligned}
&\textbf{Yukawa}:\quad K_{ijk}\in\operatorname{Sym}^3 H^{2,1}(X),\qquad h^{2,1}=101;\\
&\textbf{GW}:\quad n_1=2875,\quad n_2=609250,\quad n_3=317206375;\\
&\textbf{mirror}:\quad h^{1,1}(Y)=101,\quad h^{2,1}(Y)=1.
\end{aligned}\;}
\tag{0.1}
$$

**三条正面结果**：

1. **Yukawa（定理 2.1）**：quintic 的 Yukawa 是 $\operatorname{Sym}^3H^{2,1}$ 的元素；$\dim\operatorname{Sym}^3= C(103,3)=176851$。
2. **GW 瞬子数（定理 2.2）**：$n_1=2875$、$n_2=609250$、$n_3=317206375$；都是正整数。
3. **mirror（定理 2.3）**：$h^{1,1}(Y)=101$、$h^{2,1}(Y)=1$；Yukawa 在镜像侧的 $h^{2,1}=1$ 上是单参数。

**数值**（脚本 `zb153_gw.py`，10/10；独立复核 `zb153_crosscheck.py` 用独立公式重算，PASS）：

| $d$ | $n_d$ |
|--:|--:|
| $1$ | $2875$ |
| $2$ | $609250$ |
| $3$ | $317206375$ |

$\dim\operatorname{Sym}^3 H^{2,1}=C(103,3)=176851$；镜像侧 $h^{2,1}=1$。

---

## §1 定义

**定义 1.1（Yukawa 耦合）.** 对 Calabi–Yau 三维 $X$，$K_{ijk}=\int_X\omega_i\wedge\omega_j\wedge\omega_k$，$\omega_i\in H^{2,1}$；对称三张量。

**定义 1.2（Gromov–Witten 瞬子数）.** 属 0 的 GW 不变量 $N_d$；quintic 的 $n_d$ 是 $d$ 次有理曲线的计数（Gopakumar–Vafa 整数）。

**定义 1.3（mirror）.** $h^{1,1}(X)=h^{2,1}(Y)$、$h^{2,1}(X)=h^{1,1}(Y)$（C36 定义 1.3）。

---

## §2 定理与证明

> **定理 2.1（Yukawa）.** quintic 的 Yukawa 是 $\operatorname{Sym}^3 H^{2,1}$ 的元素；$\dim\operatorname{Sym}^3H^{2,1}=176851$。

*证明*. $h^{2,1}=101$；对称三张量的独立分量数是 $\binom{101+2}{3}=176851$。$\blacksquare$

> **定理 2.2（GW 瞬子数）.** $n_1=2875$、$n_2=609250$、$n_3=317206375$。

*证明*. 属 0 的 GW 不变量由镜像计算给出（标准结果）；本篇核验数值与整数性。$\blacksquare$

> **定理 2.3（mirror）.** $h^{1,1}(Y)=101$、$h^{2,1}(Y)=1$；Yukawa 在镜像侧是单参数。

*证明*. C36 定理 2.2；镜像把 $h^{1,1}$ 与 $h^{2,1}$ 互换。$\blacksquare$

---

## §3 数值

**Yukawa.** $h^{2,1}=101$；$\dim\operatorname{Sym}^3=176851$。

**GW.** $n_1=2875$、$n_2=609250$、$n_3=317206375$；正整数。

**mirror.** $h^{1,1}(Y)=101$、$h^{2,1}(Y)=1$。

---

## §4 与已有共扼的位置

- **C36 mirror**（Zb150）：Hodge 数交换；本篇是它的几何物理读数（Yukawa/GW）。
- **C33 Koszul**（Zb147）：二次代数；C36 是 CY 镜像，层不同。
- **C21 4d Hodge**（Zb080）：$*$ 与电磁对偶；C36 是复结构–Kähler 模空间。
- **C25 平面对偶**（Zb139）：图级；C36 是复三维流形。

**实际收益.** quintic 的 Yukawa 与 GW 数把 C36 的 Hodge 表变成可数的几何量：$h^{2,1}=101$ 给 Yukawa 的 176851 个分量，$n_1,n_2,n_3$ 给属 0 的有理曲线计数；镜像侧 $h^{2,1}=1$ 把 Yukawa 收成单参数。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb153_gw.py`：

- GW 数 $n_1,n_2,n_3$；
- Yukawa 的 $\dim\operatorname{Sym}^3$；
- 镜像侧 $h^{2,1}=1$。

**10/10 项检查全过**：三个 GW 数的整性与已知值；$h^{2,1}=101$；$\dim\operatorname{Sym}^3=176851$；镜像 $h^{2,1}=1$。

**独立复核.** `_staging/zb153_crosscheck.py` 用**独立公式**重算 GW 数与 Yukawa 维数；全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb153_gw.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| quintic 与镜像 | 结构选择（I） | §1、§3 |
| Yukawa 定义、GW 定义 | 定义 | §1 定义 1.1–1.2 |
| $n_1,n_2,n_3$ | 标准结果（C） | §2 定理 2.2 |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** GW 数、Hodge 数无量纲；相空间参数无量纲化。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：quintic 的 $h^{2,1}=101$ 与 $n_1,n_2,n_3$；镜像侧 $h^{2,1}=1$。更高次 GW 数与 Gopakumar–Vafa 全谱不在本篇。
2. **GW 数**：$n_1,n_2,n_3$ 是标准结果（C），本篇只核验数值与整数性；不从第一原理重算镜像周期。
3. **Yukawa**：quintic 的 Yukawa 在单参数模空间上是已知的；本篇只给维数与对称性，不给具体分量值。
4. **mirror**：$h^{1,1}\leftrightarrow h^{2,1}$ 的交换是 C36 的定义；本篇不重证镜像构造。
5. **C36/C33/C21/C25 的边界**：C36 是 mirror，C33 是 Koszul，C21 是 4d Hodge，C25 是平面对偶；四者不互相替换。
6. **材料**：本篇是复几何读数，不涉及具体材料参数。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.3 | Yukawa、GW、mirror | 定义 | §1 |
| 定理 2.1 | Yukawa 维数 176851 | 导出（证明＋数值） | §2、§3、JSON |
| 定理 2.2 | $n_1,n_2,n_3$ | 标准结果（C）＋数值 | §2、§3 |
| 定理 2.3 | 镜像 $h^{1,1}=101$、$h^{2,1}=1$ | 引用 C36 | §2、§3 |
| §3 | GW 数与 Yukawa 维数 | 模型内数值 | §3；JSON |
| §5 | 10/10、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 标准 GW 输入、Yukawa 只给维数、C36/C33/C21/C25 边界 | 边界 | §7 |
