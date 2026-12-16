# Zb150 · mirror symmetry：Calabi–Yau 的 Hodge 数交换与 quintic 镜像

> 篇号：Zb150
> 状态：正式篇（推导篇）
> 前置：Zb080（C21 4d Hodge 与电磁对偶）、Zb131（奇次 Hodge 共扼）、Zb139（C25 平面对偶）、Zb143（C29 Poincaré–Lefschetz）、Zb147（C33 Koszul 对偶）
> 关联脚本：`ZeroGPU/src/zb150_mirror.py`
> 独立复核：`_staging/zb150_crosscheck.py`
> 数据：`ZeroGPU/results/zb150_mirror.json`
> 登记日期：2026-12-05

## 摘要

C21 收了 4d Hodge 星，C29 收了 Poincaré/Lefschetz 对偶。本篇把 **Calabi–Yau 的 mirror symmetry** 立成 **C36**：镜像流形把 Hodge 数 $h^{1,1}$ 与 $h^{2,1}$ 互换，Euler 号变号；quintic $X_5\subset\mathbb P^4$ 是最小的例子，$h^{1,1}=1$、$h^{2,1}=101$、$\chi=-200$，镜像 $Y$ 是 $101$、$1$、$+200$。

$$
\boxed{\;\begin{aligned}
&\textbf{镜像}:\quad h^{1,1}(X)=h^{2,1}(Y),\qquad h^{2,1}(X)=h^{1,1}(Y);\\
&\textbf{Euler}:\quad \chi(Y)=-\chi(X);\\
&\textbf{quintic}:\quad h^{1,1}=1,\ h^{2,1}=101,\ \chi=-200;\\
&\textbf{镜像}:\quad h^{1,1}=101,\ h^{2,1}=1,\ \chi=+200.
\end{aligned}\;}
\tag{0.1}
$$

**三条正面结果**：

1. **镜像 Hodge（定理 2.1）**：$h^{1,1}$ 与 $h^{2,1}$ 互换；Euler 号变号。
2. **quintic（定理 2.2）**：$h^{1,1}=1$、$h^{2,1}=101$、$\chi=-200$；镜像 $101,1,+200$。
3. **Hodge diamond（定理 2.3）**：quintic 的 $h^{0,0}=h^{3,0}=h^{0,3}=h^{3,3}=1$，$h^{1,1}=1$，$h^{2,1}=h^{1,2}=101$。

**数值**（脚本 `zb150_mirror.py`，9/9；独立复核 `zb150_crosscheck.py` 用独立公式重算，PASS）：

| 流形 | $h^{1,1}$ | $h^{2,1}$ | $\chi$ |
|:--|--:|--:|--:|
| $X_5$（quintic） | $1$ | $101$ | $-200$ |
| $Y$（镜像） | $101$ | $1$ | $+200$ |

$\chi=2(h^{1,1}-h^{2,1})$ 对两边成立；镜像交换 $h^{1,1}\leftrightarrow h^{2,1}$、$\chi\to-\chi$。

---

## §1 定义

**定义 1.1（Calabi–Yau 三维流形）.** 复三维紧 Kähler 流形，$c_1=0$；Hodge 数 $h^{p,q}=\dim H^{p,q}(X)$。

**定义 1.2（Hodge 数）.** 对 Calabi–Yau 三维，独立的 Hodge 数是 $h^{1,1}$ 与 $h^{2,1}$；$h^{0,0}=h^{3,0}=1$，$h^{3,3}=1$；Euler 号 $\chi=2(h^{1,1}-h^{2,1})$。

**定义 1.3（mirror）.** 对 $X$ 存在镜像 $Y$，使 $h^{1,1}(X)=h^{2,1}(Y)$、$h^{2,1}(X)=h^{1,1}(Y)$；$Y$ 的复结构模空间对应 $X$ 的 Kähler 模空间。

**定义 1.4（quintic）.** $X_5=\{z_0^5+\cdots+z_4^5=0\}\subset\mathbb P^4$；$h^{1,1}=1$、$h^{2,1}=101$。

---

## §2 定理与证明

> **定理 2.1（镜像 Hodge）.** 若 $Y$ 是 $X$ 的镜像，则 $h^{1,1}(X)=h^{2,1}(Y)$、$h^{2,1}(X)=h^{1,1}(Y)$，且 $\chi(Y)=-\chi(X)$。

*证明*. 镜像的定义（1.3）给 Hodge 数交换；Euler 号 $\chi=2(h^{1,1}-h^{2,1})$ 在交换下变号。$\blacksquare$

> **定理 2.2（quintic）.** $X_5$ 的 $h^{1,1}=1$、$h^{2,1}=101$、$\chi=-200$；其镜像 $Y$ 的 $h^{1,1}=101$、$h^{2,1}=1$、$\chi=+200$。

*证明*. 由 quintic 的超曲面 Lefschetz 定理：$h^{1,1}=1$（超平面类），$h^{2,1}=101$；$\chi=2(1-101)=-200$。镜像定义给 $Y$ 的数。$\blacksquare$

> **定理 2.3（Hodge diamond）.** quintic 的独立 Hodge 数为 $h^{1,1}=1$、$h^{2,1}=101$；其余由 Hodge 对称与 Calabi–Yau 条件定出。

*证明*. Calabi–Yau 三维的 Hodge diamond 关于中心对称：$h^{p,q}=h^{q,p}=h^{3-p,3-q}$；已知 $h^{1,1}=1$、$h^{2,1}=101$ 后，$h^{0,0}=h^{3,0}=h^{0,3}=h^{3,3}=1$，$h^{1,0}=h^{0,1}=0$。$\blacksquare$

---

## §3 数值

**quintic.** $h^{1,1}=1$、$h^{2,1}=101$、$\chi=-200$。

**镜像.** $h^{1,1}=101$、$h^{2,1}=1$、$\chi=+200$。

**Hodge diamond.** 行：$k=0$：$1$；$k=1$：$0,0$；$k=2$：$1,0,1$；$k=3$：$1,101,101,1$；$k=4$：$1,0,1$；$k=5$：$0,0$；$k=6$：$1$。

**核验.** 镜像交换 $h^{1,1}\leftrightarrow h^{2,1}$；$\chi$ 变号；$\chi=2(h^{1,1}-h^{2,1})$ 两边一致。

---

## §4 与已有共扼的位置

- **C21 4d Hodge**（Zb080）：$*$ 在 2-形式上 $*^2=1$，给电磁对偶；C36 是 Calabi–Yau 的复结构–Kähler 模空间交换。
- **C29 Poincaré/Lefschetz**（Zb143）：流形的同调对偶；C36 是 Hodge 数的交换，层不同。
- **C25 平面对偶**（Zb139）：图级对偶；C36 是复三维流形的镜像，层不同。
- **C23 Fourier**（Zb077）：交换群对偶；C36 是几何的镜像，层不同。

**实际收益.** mirror symmetry 把 $h^{1,1}$ 与 $h^{2,1}$ 互换，Euler 号变号：quintic 的 $-200$ 与镜像的 $+200$ 是最小的一对读数。C21 的 4d Hodge 在这张表里是 $*$ 的一行，C29 的 Poincaré 是 Hodge 对称的一行，C36 是镜像交换的一行。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb150_mirror.py`：

- quintic 与镜像的 Hodge 数；
- Euler 号 $\chi=2(h^{1,1}-h^{2,1})$；
- Hodge diamond 行；
- 镜像交换与 $\chi$ 变号。

**9/9 项检查全过**：两边 $\chi$ 公式；镜像 Hodge 交换；$\chi$ 变号；quintic 的 $h^{1,1}=1$、$h^{2,1}=101$。

**独立复核.** `_staging/zb150_crosscheck.py` 用**独立公式**重算 Hodge 交换与 $\chi$，与主脚本比较；quintic 与镜像全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb150_mirror.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| quintic 与镜像 | 结构选择（I） | §1、§3 |
| Hodge 数、Euler 号 | 定义 | §1 定义 1.1–1.2 |
| 镜像交换 | 定义 | §1 定义 1.3 |
| quintic 的 Hodge 数 | 标准结果（C） | §1 定义 1.4；标准超曲面 Lefschetz |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** Hodge 数与 Euler 号是整数；$h^{p,q}$、$\chi$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：quintic $X_5\subset\mathbb P^4$ 与其镜像；$h^{1,1}=1,101$ 的读数。一般 Calabi–Yau 的三维镜像构造（Tian–Yau、Batyrev）不在本篇。
2. **quintic 的 Hodge 数**：$h^{1,1}=1$、$h^{2,1}=101$ 是标准结果（超曲面 Lefschetz），本篇把它当输入（C）并核验算术；不重证 Lefschetz 定理。
3. **镜像**：$h^{1,1}\leftrightarrow h^{2,1}$ 的交换是镜像的定义；$\chi\to-\chi$ 是推论。镜像流形的具体构造（ quintic 的 mirror 族）不在本篇计算。
4. **C21/C29/C25/C23 的边界**：C21 是 4d Hodge，C29 是同调对偶，C25 是图对偶，C23 是 Fourier；C36 是 Calabi–Yau 镜像。四者不互相替换。
5. **材料**：本篇是复几何的 Hodge 数读数，不涉及具体材料参数。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.4 | Calabi–Yau、Hodge 数、镜像、quintic | 定义 | §1 |
| 定理 2.1 | 镜像 Hodge 交换与 $\chi$ 变号 | 导出 | §2、§3、JSON |
| 定理 2.2 | quintic 与镜像的 Hodge/Euler | 导出（标准输入＋数值） | §2、§3 |
| 定理 2.3 | Hodge diamond | 导出 | §2、§3 |
| §3 | 两边的 Hodge 数与 diamond | 模型内数值 | §3；JSON |
| §5 | 9/9、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 一般 CY 构造未算、quintic 标准输入、C21/C29/C25/C23 边界 | 边界 | §7 |
