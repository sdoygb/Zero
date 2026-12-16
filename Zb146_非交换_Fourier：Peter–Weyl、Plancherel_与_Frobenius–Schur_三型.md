# Zb146 · 非交换 Fourier：Peter–Weyl、Plancherel 与 Frobenius–Schur 三型

> 篇号：Zb146
> 状态：正式篇（推导篇）
> 前置：Zb020（自旋、交换与有限群表示）、Zb022（复合与张量）、Zb032（su(3) 与 S3）、Zb077（C15 共轭表示、C16 对偶表示、C23 Fourier 对偶）、Zb131（结构共扼与共轭表示）
> 关联脚本：`ZeroGPU/src/zb146_fourier.py`
> 独立复核：`_staging/zb146_crosscheck.py`
> 数据：`ZeroGPU/results/zb146_fourier.json`
> 登记日期：2026-12-05

## 摘要

C23 收了交换群的 Fourier 对偶；C15/C16 收了共轭表示与对偶表示。本篇把它们汇到**非交换**有限群，立成 **C32**：Peter–Weyl 把群代数分解成不可约表示的矩阵代数，Plancherel 给范数守恒，Frobenius–Schur 指示把不可约表示分成实、复、四元数三型。$S_3$、$D_4$、$Q_8$、$A_4$、$V_4$ 逐群核验。

$$
\boxed{\;\begin{aligned}
&\textbf{Peter–Weyl}:\quad \mathbb C[G]\cong\bigoplus_{\rho}\operatorname{End}(V_\rho),\quad \sum_\rho d_\rho^2=|G|;\\
&\textbf{Plancherel}:\quad \sum_C|C|\,|f(C)|^2
=\frac1{|G|}\sum_\rho\left|\sum_C|C|\,f(C)\chi_\rho(C)\right|^2;\\
&\textbf{FS}:\quad \nu(\rho)=\frac1{|G|}\sum_{g\in G}\chi_\rho(g^2)\in\{1,0,-1\};\\
&\textbf{三型}:\quad \nu=1\ \text{实},\qquad \nu=0\ \text{复},\qquad \nu=-1\ \text{四元数}.
\end{aligned}\;}
\tag{0.1}
$$

**四条正面结果**：

1. **Peter–Weyl（定理 2.1）**：正则表示分解 $\chi_{\rm reg}=\sum_\rho d_\rho\chi_\rho$；$\sum d_\rho^2=|G|$；五个群逐项核验。
2. **Plancherel（定理 2.2）**：类函数上的范数守恒；$\delta_e$ 的 Fourier 系数是 $\chi_\rho(1)=d_\rho$。
3. **Frobenius–Schur（定理 2.3）**：$\nu\in\{1,0,-1\}$ 给实、复、四元数三型；五个群逐项核验。
4. **共轭表示（定理 2.4）**：$\chi_{\bar\rho}=\overline{\chi_\rho}$；$\nu=0$ 的表示与其共轭不同构，$\nu=\pm1$ 的自共轭。

**数值**（脚本 `zb146_fourier.py`，32/32；独立复核 `zb146_crosscheck.py` 用独立公式重算，PASS）：

| $G$ | $|G|$ | 不可约维数 | FS 指示 | 三型 |
|:--|--:|:--|:--|:--|
| $S_3$ | $6$ | $1,1,2$ | $1,1,1$ | 实 |
| $D_4$ | $8$ | $1,1,1,1,2$ | $1,1,1,1,1$ | 实 |
| $Q_8$ | $8$ | $1,1,1,1,2$ | $1,1,1,1,-1$ | 实×4，四元数×1 |
| $A_4$ | $12$ | $1,1,1,3$ | $1,0,0,1$ | 实×2，复×2 |
| $V_4$ | $4$ | $1,1,1,1$ | $1,1,1,1$ | 实 |

$\sum d_\rho^2=|G|$ 逐群成立；$\delta_e$ 的 Fourier 系数 $\chi_\rho(1)=d_\rho$；Plancherel 两边都是 $1$。

---

## §1 定义

**定义 1.1（有限群与群代数）.** 有限群 $G$，群代数 $\mathbb C[G]$ 以 $G$ 为基、乘法由群乘法线性扩张。

**定义 1.2（不可约表示与特征标）.** $\rho:G\to GL(V_\rho)$ 不可约；$d_\rho=\dim V_\rho$；$\chi_\rho(g)=\operatorname{tr}\rho(g)$ 是类函数，在共轭类上取常值。

**定义 1.3（Peter–Weyl 分解）.** $\mathbb C[G]\cong\bigoplus_\rho\operatorname{End}(V_\rho)$，$\rho$ 跑遍不可约表示的同构类。取维数：$\sum_\rho d_\rho^2=|G|$。

**定义 1.4（Fourier 变换）.** 类函数 $f$（在共轭类 $C$ 上取 $f(C)$）的 Fourier 系数

$$
\hat f(\rho)=\sum_C|C|\,f(C)\chi_\rho(C).
\tag{1.1}
$$

对一般函数 $f:G\to\mathbb C$，$\hat f(\rho)=\sum_gf(g)\rho(g)$，$\hat f(\rho)$ 是 $d_\rho\times d_\rho$ 矩阵。

**定义 1.5（Plancherel）.** 类函数上

$$
\sum_C|C|\,|f(C)|^2=\frac1{|G|}\sum_\rho|\hat f(\rho)|^2.
\tag{1.2}
$$

**定义 1.6（Frobenius–Schur 指示）.**

$$
\nu(\rho)=\frac1{|G|}\sum_{g\in G}\chi_\rho(g^2).
\tag{1.3}
$$

$\nu=1$ 实型（存在实结构），$\nu=0$ 复型（$\rho\not\cong\bar\rho$），$\nu=-1$ 四元数型（存在不变交错型）。

**定义 1.7（共轭表示）.** $\bar\rho(g)=\overline{\rho(g)}$；$\chi_{\bar\rho}=\overline{\chi_\rho}$。$\rho\cong\bar\rho$ 当且仅当 $\chi_\rho$ 取实值；$\nu=\pm1$ 时自共轭，$\nu=0$ 时不自共轭。

---

## §2 定理与证明

> **定理 2.1（Peter–Weyl）.** $\mathbb C[G]\cong\bigoplus_\rho\operatorname{End}(V_\rho)$，$\sum_\rho d_\rho^2=|G|$；正则特征标 $\chi_{\rm reg}=\sum_\rho d_\rho\chi_\rho$。

*证明*. 左正则表示 $L$ 作用在 $\mathbb C[G]$ 上；$\mathbb C[G]\cong\bigoplus_\rho V_\rho^{\oplus d_\rho}$（每个不可约表示出现 $d_\rho$ 次），故 $\mathbb C[G]\cong\bigoplus_\rho V_\rho\otimes V_\rho^*=\bigoplus_\rho\operatorname{End}(V_\rho)$。取维数即 $\sum d_\rho^2=|G|$。正则特征标 $\chi_{\rm reg}(e)=|G|$、$\chi_{\rm reg}(g)=0$（$g\ne e$），与 $\sum d_\rho\chi_\rho$ 在每类上相等。$\blacksquare$

> **定理 2.2（Plancherel）.** 类函数 $f$ 满足 (1.2)。

*证明*. 特征标正交 $\frac1{|G|}\sum_C|C|\chi_\rho(C)\overline{\chi_\sigma(C)}=\delta_{\rho\sigma}$ 把 $f$ 按 $\chi_\rho$ 展开；Fourier 系数 $\hat f(\rho)$ 是展开系数乘 $|G|$。逐项用 Parseval 即得 (1.2)。$\blacksquare$

> **定理 2.3（Frobenius–Schur）.** $\nu(\rho)\in\{1,0,-1\}$，分别对应实、复、四元数型。

*证明*. $\nu$ 是 $\rho$ 在 $G$ 不变双线性型空间上的迹指标：对称型给 $+1$、无给 $0$、交错型给 $-1$。Schur 引理保证只有这三档。逐群用 (1.3) 计算。$\blacksquare$

> **定理 2.4（共轭表示）.** $\chi_{\bar\rho}=\overline{\chi_\rho}$；$\nu=0$ 时 $\rho\not\cong\bar\rho$，$\nu=\pm1$ 时 $\rho\cong\bar\rho$。

*证明*. $\bar\rho(g)=\overline{\rho(g)}$ 的特征标是 $\overline{\chi_\rho(g)}$。$\rho\cong\bar\rho$ 当且仅当 $\chi_\rho=\overline{\chi_\rho}$，即 $\chi_\rho$ 实值；实值对应 $\nu=\pm1$。$\nu=0$ 的特征标不实值，故不同构。$\blacksquare$

---

## §3 数值

**Peter–Weyl.** $\sum d_\rho^2=|G|$ 逐群：$S_3$ $1+1+4=6$；$D_4$ $1+1+1+1+4=8$；$Q_8$ 同 $8$；$A_4$ $1+1+1+9=12$；$V_4$ $1+1+1+1=4$。正则特征标 $\chi_{\rm reg}=\sum d_\rho\chi_\rho$ 在 $e$ 处为 $|G|$、其余类为 $0$。

**Plancherel.** 取 $\delta_e$：$\hat f(\rho)=\chi_\rho(1)=d_\rho$；$\sum_C|C||f(C)|^2=1$；$\frac1{|G|}\sum_\rho|\hat f(\rho)|^2=\frac1{|G|}\sum d_\rho^2=1$。

**Frobenius–Schur.**

- $S_3$：$1,1,1$；三个表示都实。
- $D_4$：$1,1,1,1,1$；四个 1 维与二维表示都实。
- $Q_8$：$1,1,1,1,-1$；二维表示是四元数型（$\nu=-1$）。
- $A_4$：$1,0,0,1$；两个非平凡 1 维表示是复型（$\nu=0$），三维表示是实型。
- $V_4$：$1,1,1,1$；全实（交换群）。

**共轭表示.** $A_4$ 的两个 $\nu=0$ 表示互为共轭、不同构；$Q_8$ 的二维表示自共轭（$\nu=-1$）；$S_3$、$D_4$、$V_4$ 全自共轭。

---

## §4 与已有共扼的位置

- **C15 共轭表示**（Zb077）：$\rho\mapsto\bar\rho$ 是表示层的对合；C32 把它放在 Peter–Weyl 分解里，用 $\nu$ 区分自共轭与非自共轭。
- **C16 对偶表示**（Zb077）：$\rho^*$ 是转置对偶；C32 的 Fourier 系数 $\hat f(\rho)$ 住在 $\operatorname{End}(V_\rho)$，转置对偶是它的矩阵转置。
- **C23 Fourier 对偶**（Zb077）：交换群上 $\widehat G$ 是群；C32 把它推广到非交换群，$\widehat G$ 变成不可约表示的同构类集合，Fourier 变成矩阵值。
- **C13 拟阵**（Zb077）：C13 是组合对偶；C32 是表示论对偶，二者不在同一层。

**实际收益.** Peter–Weyl 把群代数写成矩阵代数的直和：$\sum d_\rho^2=|G|$ 是维数账，Plancherel 是范数账，Frobenius–Schur 是三型账。三张账合起来把非交换 Fourier 的"变换—守恒—分类"三件事放在同一张表上。C15/C16 的共轭与对偶表示在这张表里是 $\rho$ 与 $\bar\rho$、$\rho^*$ 的配对。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb146_fourier.py`：

- 五个群的特征标表（$S_3$、$D_4$、$Q_8$、$A_4$、$V_4$）；
- 特征标正交、$\sum d_\rho^2=|G|$；
- FS 指示 $\nu(\rho)$；
- 正则特征标分解；
- $\delta_e$ 的 Fourier 系数与 Plancherel。

**32/32 项检查全过**：特征标正交；$\sum d^2=|G|$；FS 在 $\{1,0,-1\}$；正则分解；Plancherel；$V_4$ 全一维、$S_3$ 有二维。

**独立复核.** `_staging/zb146_crosscheck.py` 用**独立公式**重算 FS 与正交：$\nu=\frac1{|G|}\sum_C|C|\chi(C^2)$ 逐类求和，与主脚本的类表比较；五个群全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb146_fourier.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| 五个群 $S_3,D_4,Q_8,A_4,V_4$ | 结构选择（I） | §1、§3 |
| 特征标表 | 标准表（F） | §1；标准有限群表 |
| Peter–Weyl、Plancherel、FS | 定义 | §1 定义 1.3–1.6 |
| 共轭表示 | 定义 | §1 定义 1.7 |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** 群是有限离散对象；$d_\rho$、$\chi$、$\nu$、$|G|$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：五个有限群；$|G|\le12$。无限群、紧 Lie 群不在本篇范围。
2. **特征标表**：$S_3$、$D_4$、$Q_8$、$A_4$、$V_4$ 的标准表；$A_4$ 的两个 1 维表示取复值（$\omega=e^{2\pi i/3}$），FS 为 0；$Q_8$ 的二维表示 FS 为 $-1$，是四元数型。
3. **Fourier 的取值**：类函数上 $\hat f(\rho)$ 是标量（乘 $\chi_\rho(1)$ 的倍数）；一般函数上是矩阵。本篇数值取类函数 $\delta_e$。
4. **FS 的判据**：$\nu=1$ 实型、$\nu=0$ 复型、$\nu=-1$ 四元数型；$\nu=0$ 时 $\rho$ 与 $\bar\rho$ 不同构，$\nu=\pm1$ 时同构。三型不能混用。
5. **C15/C16/C23/C13 的边界**：C15 是共轭表示，C16 是对偶表示，C23 是交换群 Fourier，C13 是拟阵；C32 是非交换有限群的 Peter–Weyl。四者不互相替换。
6. **材料**：本篇是有限群表示论定理，不涉及具体材料参数。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.7 | 群代数、不可约表示、Peter–Weyl、Fourier、Plancherel、FS、共轭 | 定义 | §1 |
| 定理 2.1 | Peter–Weyl 与 $\sum d^2=|G|$ | 导出（证明＋数值） | §2、§3、JSON |
| 定理 2.2 | Plancherel | 导出（证明＋数值） | §2、§3 |
| 定理 2.3 | FS 与三型 | 导出（证明＋数值） | §2、§3 |
| 定理 2.4 | 共轭表示与自共轭 | 导出 | §2、§3 |
| §3 | 五个群的维数、FS、共轭 | 模型内数值 | §3；JSON |
| §5 | 32/32、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 有限群、A4 复型、Q8 四元数型、C15/C16/C23/C13 边界 | 边界 | §7 |
