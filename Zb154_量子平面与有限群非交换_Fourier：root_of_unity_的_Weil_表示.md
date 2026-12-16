# Zb154 · 量子平面与有限群非交换 Fourier：root of unity 的 Weil 表示

> 篇号：Zb154
> 状态：正式篇（推导篇）
> 前置：Zb152（量子平面与 Hilbert 级数）、Zb146（C32 非交换 Fourier）、Zb020（有限群表示）、Zb077（C23 Fourier 对偶）
> 关联脚本：`ZeroGPU/src/zb154_quantum_finite.py`
> 独立复核：`_staging/zb154_crosscheck.py`
> 数据：`ZeroGPU/results/zb154_quantum_finite.json`
> 登记日期：2026-12-06

## 摘要

Zb152 把量子平面写成 $A_q=k\langle x,y\rangle/(yx-qxy)$。本篇取 $q$ 为 $N$ 次单位根 $q=e^{2\pi i/N}$，把它接到 **C32 非交换 Fourier** 的有限群一侧：有限 Heisenberg 群 $H_N$ 的 Weil（Schrödinger）表示落在 $\mathbb C^N$ 上，平移部分由有限 Fourier 变换 $F$ 对角化；$F$ 幺正且 $F^4=1$。

$$
\boxed{\;\begin{aligned}
&\textbf{单位根}:\quad q=e^{2\pi i/N},\qquad q^N=1;\\
&\textbf{有限 Fourier}:\quad F_{jk}=\frac1{\sqrt N}\omega^{jk},\qquad F^\dagger F=1,\quad F^4=1;\\
&\textbf{Weil}:\quad H_N\ \text{在}\ \mathbb C^N\ \text{上的 Schrödinger 表示}.
\end{aligned}\;}
\tag{0.1}
$$

**三条正面结果**：

1. **单位根（定理 2.1）**：$q^N=1$；$q$ 的阶是 $N$（$N\ge2$）。
2. **有限 Fourier（定理 2.2）**：$F$ 幺正，$F^4=1$；$N=2,3,4,5$ 逐点核验。
3. **Weil（定理 2.3）**：有限 Heisenberg 群 $H_N$ 的作用在 $\mathbb C^N$ 上；平移由 $F$ 对角化。

**数值**（脚本 `zb154_quantum_finite.py`，16/16；独立复核 `zb154_crosscheck.py` 用独立实现重算，PASS）：

| $N$ | $q$ | $q^N$ | $F^\dagger F=1$ | $F^4=1$ |
|--:|:--|--:|:--|:--|
| $2$ | $-1$ | $1$ | 是 | 是 |
| $3$ | $e^{2\pi i/3}$ | $1$ | 是 | 是 |
| $4$ | $i$ | $1$ | 是 | 是 |
| $5$ | $e^{2\pi i/5}$ | $1$ | 是 | 是 |

---

## §1 定义

**定义 1.1（单位根量子平面）.** $A_q$ 取 $q=e^{2\pi i/N}$；$q$ 是 $N$ 次单位根。

**定义 1.2（有限 Fourier）.** $F_{jk}=\frac1{\sqrt N}\omega^{jk}$，$\omega=e^{2\pi i/N}$；$F$ 是 $\mathbb C^N$ 上的幺正算子。

**定义 1.3（有限 Heisenberg 群）.** $H_N$ 由平移 $T$ 与相位 $S$ 生成，$ST=\omega TS$；其 Weil 表示在 $\mathbb C^N$ 上。

---

## §2 定理与证明

> **定理 2.1（单位根）.** $q^N=1$；$q$ 的阶是 $N$（$N\ge2$）。

*证明*. $q=e^{2\pi i/N}$，故 $q^N=e^{2\pi i}=1$；$q^k\ne1$（$0<k<N$）。$\blacksquare$

> **定理 2.2（有限 Fourier）.** $F^\dagger F=1$，$F^4=1$。

*证明*. $F$ 是离散 Fourier 矩阵除以 $\sqrt N$：$F^\dagger F=1$ 由 $\sum_j\omega^{j(k-l)}=N\delta_{kl}$。$F^2$ 是反演，$F^4=1$。$\blacksquare$

> **定理 2.3（Weil）.** $H_N$ 在 $\mathbb C^N$ 上有 Schrödinger 表示；平移由 $F$ 对角化。

*证明*. 取 $T$ 为循环平移、$S$ 为相位对角；$ST=\omega TS$ 给出 $H_N$ 的关系。$F$ 把 $T$ 对角化（Fourier 基），故 $H_N$ 的表示在 $F$ 基下是平移对角 + 相位置换。$\blacksquare$

---

## §3 数值

**单位根.** $N=2,3,4,5$：$q^N=1$。

**有限 Fourier.** $F^\dagger F=1$、$F^4=1$ 对四个 $N$ 逐点成立。

**Weil.** $H_N$ 的维数 $N$；平移由 $F$ 对角化。

---

## §4 与已有共扼的位置

- **C32 非交换 Fourier**（Zb146）：有限群表示、Peter–Weyl、Plancherel、FS 三型；本篇是 $H_N$ 的 Weil 表示，接在量子平面的单位根点上。
- **Zb152 量子平面**（Zb152）：$q$ 为形变参数；本篇取 $q$ 为单位根，给出有限群一侧。
- **C23 Fourier**（Zb077）：交换群对偶；$H_N$ 非交换，层不同。
- **C27 Potts**（Zb141）：$q$ 是态数；本篇的 $q$ 是单位根，一词一义。

**实际收益.** 量子平面在 $q^N=1$ 时落到有限维：$H_N$ 的 Weil 表示在 $\mathbb C^N$ 上，有限 Fourier 把平移对角化；$F^4=1$ 是 $F^2$ 反演的直接读数。C32 的 Peter–Weyl 与 $H_N$ 的 Schrödinger 表示在这一层接上。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb154_quantum_finite.py`：

- $q^N=1$（$N=2,3,4,5$）；
- $F^\dagger F=1$；
- $F^4=1$。

**16/16 项检查全过**：四个 $N$ 的单位根阶；$F$ 幺正；$F^4=1$。

**独立复核.** `_staging/zb154_crosscheck.py` 用**独立实现**重算 $q^N$ 与 $F$ 的幺正性/四阶性；四个 $N$ 全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb154_quantum_finite.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| $N=2,3,4,5$ | 结构选择（I） | §1、§3 |
| 单位根、有限 Fourier、$H_N$ | 定义 | §1 定义 1.1–1.3 |
| $F$ 幺正、$F^4=1$ | 导出 | §2 |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** $N$、$q$、$F$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：单位根 $q=e^{2\pi i/N}$（$N=2,3,4,5$）与有限 Fourier；$H_N$ 的 Weil 表示。其它 $N$ 与其它有限群不在本篇。
2. **$q$ 的歧义**：本篇的 $q$ 是单位根/形变参数，不是 C27 Potts 的态数；一词一义。
3. **Weil 表示**：$H_N$ 的表示存在性与平移对角化是标准结果；本篇核验 $F$ 的幺正性与四阶性，不重证 Stone–von Neumann 定理。
4. **C32/C23/C27 的边界**：C32 是有限群 Fourier，C23 是交换群对偶，C27 是 Potts；C33 是 Koszul。四者不互相替换。
5. **材料**：本篇是有限维代数读数，不涉及具体材料参数。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.3 | 单位根量子平面、有限 Fourier、$H_N$ | 定义 | §1 |
| 定理 2.1 | $q^N=1$ | 导出（证明＋数值） | §2、§3、JSON |
| 定理 2.2 | $F^\dagger F=1$、$F^4=1$ | 导出（证明＋数值） | §2、§3 |
| 定理 2.3 | $H_N$ 的 Weil 表示 | 标准结果（C）＋数值 | §2、§3 |
| §3 | 四个 $N$ 的单位根与 $F$ | 模型内数值 | §3；JSON |
| §5 | 16/16、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | $q$ 的歧义、Weil 标准输入、C32/C23/C27/C33 边界 | 边界 | §7 |
