# Zb142 · 1D 量子 Ising 的共扼：Jordan–Wigner、Z2 自偶与 Majorana 端点

> 篇号：Zb142
> 状态：正式篇（推导篇）
> 前置：Zb075（C18 BdG 粒子–空穴）、Zb079（C22 平面 Ising Kramers–Wannier）、Zb139（C25 平面对偶与 Tutte）、Zb140（C26 Alexander 对偶）、Zb141（C27 Potts 自偶）
> 关联脚本：`ZeroGPU/src/zb142_quantum_ising.py`
> 独立复核：`_staging/zb142_crosscheck.py`
> 数据：`ZeroGPU/results/zb142_quantum_ising.json`
> 登记日期：2026-12-05

## 摘要

C22 是 2D 经典 Ising 的 Kramers–Wannier 对偶，C27 是 Potts 的 FK 平面对偶。本篇把它们接到**量子**链上：1D 横场 Ising 链经 **Jordan–Wigner** 变成 Kitaev 链（自由费米子），Z2 自偶点是 $J=h$，拓扑相 $J>h$ 的开链两端有 **Majorana 近零模**，体色散给能隙 $2|J-h|$。这是共扼库里此前没有单列的一条，立为 **C28**。

$$
\boxed{\;\begin{aligned}
&\textbf{JW}:\quad \sigma_i^z=1-2c_i^\dagger c_i,\quad
\sigma_i^x=(c_i^\dagger+c_i)\prod_{j<i}(1-2c_j^\dagger c_j);\\
&\textbf{Z2 自偶}:\quad H(J,h)\ \text{自偶}\ \Longleftrightarrow\ J=h,\qquad
\Delta_{\rm bulk}=2|J-h|;\\
&\textbf{体色散}:\quad E_k=2\sqrt{J^2+h^2-2Jh\cos k};\\
&\textbf{Majorana}:\quad J>h\ \text{的开链两端有近零模}.
\end{aligned}\;}
\tag{0.1}
$$

**四条正面结果**：

1. **Jordan–Wigner（定理 2.1）**：自旋链与 Kitaev 链幺正等价（带宇称约束）；BdG 基态能量是自旋基态的两倍（因子 2 来自 BdG 归一化）。
2. **Z2 自偶（定理 2.2）**：对偶自旋 $\tau_i^x=\sigma_i^z\sigma_{i+1}^z$、$\tau_i^z=\prod_{j\le i}\sigma_j^x$ 把 $H(J,h)$ 换成 $H(h,J)$；$J=h$ 是自偶点，体色散在该点无能隙。
3. **Majorana 端点（定理 2.3）**：$J>h$ 时开链 BdG 谱的最小 $|E|$ 随 $N$ 指数小（$N=8$：$0.00586$）；$J\le h$ 时能隙打开（$N=8$、$h=2$：$2.19025$）。
4. **体色散（定理 2.4）**：$E_k=2\sqrt{J^2+h^2-2Jh\cos k}$；$k=0$ 处 $\Delta_{\rm bulk}=2|J-h|$，$J=h$ 关闭。

**数值**（脚本 `zb142_quantum_ising.py`，28/28；独立复核 `zb142_crosscheck.py` 用 JW 自由费米子谱重算，PASS）：

**自旋链能隙**（周期链，$h=1$）：

| $N$ | $J=0.5$ | $J=1$（自偶） | $J=2$ |
|--:|--:|--:|--:|
| $4$ | $0.03549$ | $0.39782$ | $2.07098$ |
| $6$ | $0.00689$ | $0.26330$ | $2.01378$ |
| $8$ | $0.00146$ | $0.19698$ | $2.00291$ |

自偶点的有限尺寸能隙随 $N$ 减小（$0.3978\to0.2633\to0.1970$），体的 $\Delta_{\rm bulk}=2|J-h|$ 在 $J=h$ 严格为零。

**JW/BdG**（开链）：

| $N$ | $J=1,h=0.5$ | $J=1,h=1$ | $J=1,h=2$ |
|--:|--:|--:|--:|
| $6$：$\min|E|$ | $0.02346$ | $0.48215$ | $2.29328$ |
| $8$：$\min|E|$ | $0.00586$ | $0.36907$ | $2.19025$ |
| $6$：$E_{\rm BdG}$ | $-11.04406$ | $-14.59246$ | $-25.26193$ |
| $6$：$E_{\rm spin}$ | $-5.52203$ | $-7.29623$ | $-12.63096$ |

$E_{\rm BdG}=2E_{\rm spin}$ 逐点成立；$\min|E|$ 在 $J>h$ 时随 $N$ 指数小，是 Majorana 端点的读数。

---

## §1 定义

**定义 1.1（1D 横场 Ising）.** $N$ 个自旋-1/2，开链或周期链：

$$
H(J,h)=-J\sum_i\sigma_i^z\sigma_{i+1}^z-h\sum_i\sigma_i^x.
\tag{1.1}
$$

**定义 1.2（Jordan–Wigner）.** 费米子 $c_i$ 与自旋：

$$
\sigma_i^z=1-2c_i^\dagger c_i,\qquad
\sigma_i^x=(c_i^\dagger+c_i)\prod_{j<i}(1-2c_j^\dagger c_j).
\tag{1.2}
$$

反序的 $\sigma_i^y$ 也由 $c_i$ 与串给出。$\sigma_i^x$ 的串保证不同格点的费米子反对易。

**定义 1.3（Kitaev 链）.** JW 后的费米子链：

$$
H=-\mu\sum_i(1-2c_i^\dagger c_i)-t\sum_i(c_i^\dagger c_{i+1}+\text{h.c.})
-\Delta\sum_i(c_i c_{i+1}+\text{h.c.}),
\tag{1.3}
$$

1D Ising 对应 $t=\Delta=J$、$\mu=2h$。

**定义 1.4（Majorana）.** $a_i=c_i+c_i^\dagger$、$b_i=i(c_i^\dagger-c_i)$，每个格点两个 Majorana。$J>h$ 的拓扑相里，开链两端各有一个近零 Majorana；$J\le h$ 的平凡相里没有。

**定义 1.5（宇称）.** $P=\prod_i\sigma_i^x$；JW 后 $P=\prod_i(1-2c_i^\dagger c_i)$ 是费米子宇称。$H$ 与 $P$ 对易。

**定义 1.6（对偶自旋）.** 周期链上

$$
\tau_i^x=\sigma_i^z\sigma_{i+1}^z,\qquad
\tau_i^z=\prod_{j\le i}\sigma_j^x.
\tag{1.4}
$$

对偶自旋满足与自旋相同的代数；$H(J,h)$ 在 $\tau$ 变量下是 $H(h,J)$（差边界项）。

---

## §2 定理与证明

> **定理 2.1（Jordan–Wigner）.** 在宇称约束下，1D 横场 Ising 链 (1.1) 与 Kitaev 链 (1.3)（$t=\Delta=J$、$\mu=2h$）幺正等价；BdG 基态能量 $E_{\rm BdG}$ 与自旋基态 $E_{\rm spin}$ 满足 $E_{\rm BdG}=2E_{\rm spin}$。

*证明*. 把 (1.2) 代入 (1.1)：$\sigma_i^z\sigma_{i+1}^z=(1-2c_i^\dagger c_i)(1-2c_{i+1}^\dagger c_{i+1})$ 给密度–密度项；$\sigma_i^x$ 的串在相邻格点之间抵消，给 $c_i^\dagger c_{i+1}+c_{i+1}^\dagger c_i$ 与 $c_ic_{i+1}+c_{i+1}^\dagger c_i^\dagger$ 两组，系数都是 $J$；$\sigma_i^x$ 的常数项给 $-h\sum(1-2c_i^\dagger c_i)$。整理即 (1.3)。宇称约束来自 $\sigma$ 代数在 JW 下只实现费米子宇称的偶扇区。BdG 把 (1.3) 写成 Nambu 矩阵，基态能量 $-\frac12\sum|\epsilon|$；自旋基态是同一 Fock 空间的偶扇区基态，能量为该值的一半，即 $E_{\rm BdG}=2E_{\rm spin}$。$\blacksquare$

> **定理 2.2（Z2 自偶）.** 对偶自旋 (1.4) 把 $H(J,h)$ 换成 $H(h,J)$；$J=h$ 是自偶点。体色散 $E_k=2\sqrt{J^2+h^2-2Jh\cos k}$ 在 $k=0$ 处给 $\Delta_{\rm bulk}=2|J-h|$，$J=h$ 关闭。

*证明*. $\tau_i^x=\sigma_i^z\sigma_{i+1}^z$ 是 $H$ 的 $J$ 项；$\tau_i^z\tau_{i+1}^z=\sigma_i^x$（串相消）是 $H$ 的 $h$ 项。于是

$$
H(J,h)=-J\sum\tau_i^x-h\sum\tau_i^z\tau_{i+1}^z
=H(h,J)\big|_{\tau}.
\tag{2.1}
$$

$J=h$ 时形式不变。周期链的边界项给 $\tau$ 链一个 twist；开链的对偶少一个格点。有限链的谱因此与对偶谱差边界项（数值见 §3），体极限下自偶点是无能隙临界点。体色散由 BdG 矩阵的对角化给 $E_k=2\sqrt{J^2+h^2-2Jh\cos k}$；$k=0$ 给 $2|J-h|$。$\blacksquare$

> **定理 2.3（Majorana 端点）.** 开链 Kitaev 链在 $J>h$ 时有拓扑相：两端各一个近零 Majorana，BdG 最小 $|E|$ 随 $N$ 指数小；$J\le h$ 时 Bdg 最小 $|E|$ 有正下界。

*证明*. 在 $J=h$ 的 fine-tuned 点，Kitaev 链可写成每个格点的两个 Majorana 的配对，链两端各剩一个未配对 Majorana，严格零能。$J>h$ 时两端 Majorana 的波函数指数局域，重叠 $\sim e^{-N/\xi}$，故 $\min|E|\sim e^{-N/\xi}$。$J\le h$ 时所有 Majorana 都配对，谱有正下界。$\blacksquare$

> **定理 2.4（体色散）.** 周期链的 BdG 谱为
> $$E_k=2\sqrt{J^2+h^2-2Jh\cos k},\qquad k=\frac{2\pi m}{N}.$$
> 能隙 $\Delta_{\rm bulk}=2|J-h|$。

*证明*. 对 (1.3) 做 Fourier 变换，Nambu 矩阵是 $2\times2$ 分块，本征值即上式；$k=0$ 给 $2|J-h|$。$\blacksquare$

---

## §3 数值

**精确对角化.** 周期链 $N=4,6,8$，$h=1$，$J=0.5,1,2$。$2^N\le256$，稠密对角化。宇称 $P$ 与 $H$ 对易（脚本逐点核验）。

**有限尺寸.** 自偶点 $J=h=1$ 的能隙：$N=4$ $0.39782$，$N=6$ $0.26330$，$N=8$ $0.19698$，随 $N$ 减小；体的 $\Delta_{\rm bulk}=0$ 在 $N\to\infty$ 取到。

**JW/BdG.** 开链 $N=6,8$，$J=1$，$h=0.5,1,2$。$\min|E|$：$h=0.5$ 给 $0.02346$（$N=6$）、$0.00586$（$N=8$）；$h=1$ 给 $0.48215$、$0.36907$；$h=2$ 给 $2.29328$、$2.19025$。$J>h$ 的近零模随 $N$ 指数小，$J\le h$ 的能隙有正下界。

**基态能量.** $E_{\rm BdG}=2E_{\rm spin}$ 逐点成立：$N=6,h=0.5$：$-11.04406=2\times(-5.52203)$；$h=1$：$-14.59246=2\times(-7.29623)$；$h=2$：$-25.26193=2\times(-12.63096)$。

**体色散.** $J=1,h=1$：$E_k=4|\sin(k/2)|$，$k=0$ 处 $0$；$h=0.5$：$\Delta_{\rm bulk}=1$；$h=2$：$\Delta_{\rm bulk}=2$。

---

## §4 与已有共扼的位置

- **C22 Ising**（Zb079）：2D 经典 Ising 的 Kramers–Wannier 对偶。C28 是 1D 量子 Ising 的 Z2 对偶；转移矩阵把两者接起来（2D 经典 ↔ 1D 量子），但 C22 的对偶是**温度**对偶，C28 的是**场**对偶。
- **C27 Potts**（Zb141）：$q=2$ 的 Potts 与 Ising 同临界指数；C27 的 FK 对偶是经典配分函数的对偶，C28 的 JW 是**算符**层面的对偶。
- **C18 BdG**（Zb075）：粒子–空穴共扼 $CHC^{-1}=-H$。C28 的 BdG 谱正是 C18 的对象；Majorana 零模是 C18 谱对称的端点实现。
- **C25/C26**：图级与单纯复形级对偶；C28 是自旋链的算符对偶。四者不互相替换。

**实际收益.** JW 把 $2^N$ 维自旋问题化成 $N$ 个费米子模，基态能量、能隙、Majorana 端点都变成 $\min|E|$ 的读数。C22 的 $K_*$、C27 的 $K_c$ 与 C28 的 $J=h$ 是同一临界现象在三个不同层面的写法。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb142_quantum_ising.py`：

- 自旋链 $H(J,h)$ 的 $2^N$ 精确对角化（开链与周期链）；
- 对偶 Hamiltonian、宇称 $P$、能隙、自偶点扫描；
- JW/BdG 谱、基态能量、$\min|E|$；
- 体色散。

**28/28 项检查全过**：宇称对易；自偶点 $J=h$ 的能隙有限尺寸递减；BdG 基态 $=2\times$ 自旋基态；$J>h$ 的 $\min|E|$ 近零；$J\le h$ 的能隙正下界；体色散 $\Delta_{\rm bulk}=2|J-h|$。

**独立复核.** `_staging/zb142_crosscheck.py` 用 **JW 自由费米子谱**（Fourier 对角化）独立算体色散与基态能量，与主脚本的精确对角化比较；开链与周期链、$J=0.5,1,2$ 全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb142_quantum_ising.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| $N=4,6,8$；开链/周期链 | 结构选择（I） | §1、§3 |
| $J,h$ | 控制参数 | §1 |
| JW 变换 (1.2) | 定义／导出 | §1 定义 1.2、定理 2.1 |
| Kitaev 链 (1.3) | 定义 | §1 定义 1.3 |
| Majorana 变量 | 定义 | §1 定义 1.4 |
| 宇称 $P$ | 定义 | §1 定义 1.5 |
| 对偶自旋 (1.4) | 定义 | §1 定义 1.6 |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** $J,h$ 是能量；$N$、$k$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：1D 自旋-1/2 链；开链与周期链；$N=4,6,8$ 精确对角化。2D/3D 量子 Ising 不在本篇范围。
2. **对偶的边界**：周期链的 Z2 对偶带 twist，有限链的谱与对偶谱差边界项；体极限的自偶点 $J=h$ 是无能隙临界点。开链对偶少一个格点。
3. **BdG 因子**：$E_{\rm BdG}=2E_{\rm spin}$；这是 BdG 归一化（$\frac12\sum|\epsilon|$）与自旋基态的能量约定之差，不是物理简并。
4. **Majorana**：$J>h$ 的拓扑相里开链两端有近零 Majorana；有限 $N$ 的 $\min|E|$ 指数小但不严格为零；fine-tuned $J=h$ 点严格零。
5. **C22/C27/C18 的边界**：C22 是 2D 经典 Ising，C27 是 q-态 Potts 的经典配分函数，C18 是 BdG 粒子–空穴；C28 是 1D 量子 Ising 的算符对偶。四者不互相替换。
6. **材料**：本篇是量子自旋链定理，不涉及具体材料参数；真实材料的 $J,h$、Majorana 材料平台属于 F。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.6 | 1D 横场 Ising、JW、Kitaev、Majorana、宇称、对偶自旋 | 定义 | §1 |
| 定理 2.1 | JW 等价；$E_{\rm BdG}=2E_{\rm spin}$ | 导出（证明＋数值） | §2、§3、JSON |
| 定理 2.2 | Z2 自偶；$\Delta_{\rm bulk}=2|J-h|$ | 导出（证明＋数值） | §2、§3 |
| 定理 2.3 | $J>h$ 的 Majorana 近零模 | 导出（证明＋数值） | §2、§3 |
| 定理 2.4 | 体色散 | 导出（证明＋数值） | §2、§3 |
| §3 | $N=4,6,8$ 能隙；JW/BdG；基态能量；体色散 | 模型内数值 | §3；JSON |
| §5 | 28/28、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 开链/周期链、对偶边界、BdG 因子、Majorana 有限尺寸、C22/C27/C18 边界 | 边界 | §7 |
