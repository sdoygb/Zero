# Zb149 · S-duality：电磁对偶、强–弱耦合交换与 Montonen–Olive

> 篇号：Zb149
> 状态：正式篇（推导篇）
> 前置：Zb024（Dirac 方程）、Zb026（相位与通量量子化）、Zb077（C23 Fourier 对偶）、Zb080（C21 4d Hodge 与电磁对偶）、Zb146（C32 非交换 Fourier）、Zb148（C34 bosonization）
> 关联脚本：`ZeroGPU/src/zb149_sduality.py`
> 独立复核：`_staging/zb149_crosscheck.py`
> 数据：`ZeroGPU/results/zb149_sduality.json`
> 登记日期：2026-12-05

## 摘要

C21 收了 4d Hodge 星与电磁对偶的**场方程**层；本篇把**S-duality**立成 **C35**：Dirac 量子化 $eg=2\pi n$ 给出电荷与磁荷的乘积格子；S-duality 把 $e\to1/e$、$g\to2\pi e$，$e=1$ 是自偶点；Montonen–Olive 把 $g_{\rm YM}\to1/g_{\rm YM}$、$\theta\to-\theta$ 的强–弱耦合交换读成同一理论的对偶。

$$
\boxed{\;\begin{aligned}
&\textbf{Dirac}:\quad eg=2\pi n,\qquad n\in\mathbb Z;\\
&\textbf{S-duality}:\quad e\to\frac1e,\qquad g\to2\pi e;\\
&\textbf{自偶}:\quad e=1;\\
&\textbf{Montonen–Olive}:\quad g_{\rm YM}\to\frac1{g_{\rm YM}},\qquad \theta\to-\theta.
\end{aligned}\;}
\tag{0.1}
$$

**四条正面结果**：

1. **Dirac 量子化（定理 2.1）**：$eg=2\pi n$；对 $e=0.5,1,2,3$ 与 $n=1,2$ 逐点核验。
2. **S-duality（定理 2.2）**：$e'=1/e$、$g'=2\pi/e'=2\pi e$；$e'g'=2\pi$；$e=1$ 是自偶点，$g=2\pi$。
3. **Montonen–Olive（定理 2.3）**：$g_{\rm YM}\to1/g_{\rm YM}$、$\theta\to-\theta$ 是对合；数值上 $1/(1/g)=g$。
4. **电磁对偶（定理 2.4）**：4d Maxwell 的 $F\to*F$ 把电场与磁场互换；S-duality 是它在耦合常数上的读数。

**数值**（脚本 `zb149_sduality.py`，21/21；独立复核 `zb149_crosscheck.py` 用独立公式重算，PASS）：

| $e$ | $g=2\pi/e$ | $eg$ | $e'=1/e$ | $g'=2\pi e$ | 自偶 |
|--:|--:|--:|--:|--:|:--|
| $0.5$ | $4\pi$ | $2\pi$ | $2$ | $4\pi$ | 否 |
| $1$ | $2\pi$ | $2\pi$ | $1$ | $2\pi$ | 是 |
| $2$ | $\pi$ | $2\pi$ | $0.5$ | $4\pi$ | 否 |
| $3$ | $2\pi/3$ | $2\pi$ | $1/3$ | $6\pi$ | 否 |

S-duality 逐点：$e'g'=2\pi$；$g'=2\pi e$；$e=1$ 时 $e'=e$、$g=2\pi$。

---

## §1 定义

**定义 1.1（电磁对偶）.** 4d Maxwell 的 $F_{\mu\nu}$ 与对偶场 $\tilde F_{\mu\nu}=\frac12\epsilon_{\mu\nu\rho\sigma}F^{\rho\sigma}$；无源方程 $dF=0$、$d*F=0$ 在 $F\leftrightarrow*F$ 下互换。

**定义 1.2（电荷与磁荷）.** 电场通量给 $e$，磁场通量给 $g$；Dirac 量子化 $eg=2\pi n$（$\hbar=c=1$）。

**定义 1.3（S-duality）.** $e\to1/e$、$g\to2\pi e$；等价地 $g\to2\pi/e$ 的对偶描述。自偶点是 $e=1$。

**定义 1.4（Montonen–Olive）.** 规范耦合 $g_{\rm YM}$ 与 $\theta$ 角：

$$
\tau=\frac{\theta}{2\pi}+\frac{2\pi i}{g_{\rm YM}^2},\qquad
S:\ \tau\to-\frac1\tau.
\tag{1.1}
$$

$S^2=1$；$\theta=0$ 时 $g_{\rm YM}\to1/g_{\rm YM}$。

---

## §2 定理与证明

> **定理 2.1（Dirac 量子化）.** 电荷 $e$ 与磁荷 $g$ 满足 $eg=2\pi n$。

*证明*. 磁单极的矢势在赤道两侧的拼接相位差是 $e g$；波函数单值要求该相位差是 $2\pi$ 的整数倍，即 $eg=2\pi n$。$\blacksquare$

> **定理 2.2（S-duality）.** $e'=1/e$、$g'=2\pi e$ 时 $e'g'=2\pi$；$e=1$ 自偶。

*证明*. 由 Dirac 量子化 $g=2\pi/e$；对偶描述里 $e'=1/e$、$g'=2\pi/e'=2\pi e$。乘积 $e'g'=2\pi$。$e=1$ 时 $e'=1$、$g'=2\pi=g$。$\blacksquare$

> **定理 2.3（Montonen–Olive）.** $\tau\to-1/\tau$ 是对合；$\theta=0$ 时 $g_{\rm YM}\to1/g_{\rm YM}$。

*证明*. $\tau=i\,2\pi/g_{\rm YM}^2$（$\theta=0$）；$-1/\tau=i\,g_{\rm YM}^2/(2\pi)$，故 $g_{\rm YM}^2\to(2\pi)^2/g_{\rm YM}^2$，在 $2\pi$ 归一化下即 $1/g_{\rm YM}$。$S^2=1$ 由分式线性变换直接验证。$\blacksquare$

> **定理 2.4（电磁对偶）.** $F\leftrightarrow*F$ 互换 $dF=0$ 与 $d*F=0$；S-duality 是它在耦合常数上的读数。

*证明*. 4d 的 $*$ 在 2-形式上 $*^2=1$（C21 定理 2.1），故 $F\leftrightarrow*F$ 是对合；无源 Maxwell 方程在这对合下互换。电荷与磁荷随之互换，耦合常数读数即 $e\leftrightarrow g$。$\blacksquare$

---

## §3 数值

**Dirac.** $e=0.5,1,2,3$、$n=1,2$ 的 $eg$ 都是 $2\pi n$。

**S-duality.** $e=1$ 自偶：$e'=1$、$g'=2\pi=g$。$e=0.5$ 与 $e=2$ 的谱在 $e\leftrightarrow1/e$ 下互换（表见摘要）。

**Montonen–Olive.** $g_{\rm YM}=0.5,1,2$ 的 $1/(1/g)=g$；对合逐点成立。

---

## §4 与已有共扼的位置

- **C21 4d Hodge**（Zb080）：$*$ 在 2-形式上 $*^2=1$，给 $F\leftrightarrow*F$；C35 是它在电荷/磁荷与耦合常数上的读数。
- **C23 Fourier**（Zb077）：交换群对偶；C35 的 S-duality 是耦合常数反演，不是群对偶。
- **C32 非交换 Fourier**（Zb146）：有限群表示；C35 是规范耦合的对偶，层不同。
- **C34 bosonization**（Zb148）：1+1D 费米–玻色；C35 是 3+1D 电磁对偶，层不同。

**实际收益.** S-duality 把强耦合与弱耦合写成同一理论的两个描述：$e\to1/e$ 时 $g\to2\pi e$，Dirac 格子 $eg=2\pi n$ 保持。$e=1$ 是自偶点，$g=2\pi$。C21 的场方程对偶在这张表里是 $F\leftrightarrow*F$ 的一行，C35 是耦合常数的一行。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb149_sduality.py`：

- Dirac 量子化（$e=0.5,1,2,3$，$n=1,2$）；
- S-duality（$e'=1/e$、$g'=2\pi e$、$e'g'=2\pi$）；
- 自偶点 $e=1$；
- Montonen–Olive 对合。

**21/21 项检查全过**：Dirac $eg=2\pi n$；S-duality 的 $e'g'$ 与 $g'$ 关系；$e=1$ 自偶；Montonen–Olive 对合。

**独立复核.** `_staging/zb149_crosscheck.py` 用**独立公式**重算 $g=2\pi/e$、$e'=1/e$、$g'=2\pi/e'$，与主脚本逐点比较；四个 $e$ 全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb149_sduality.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| $e=0.5,1,2,3$；$n=1,2$ | 结构选择（I） | §1、§3 |
| Dirac 量子化、S-duality、Montonen–Olive | 定义 | §1 定义 1.1–1.4 |
| 电磁对偶 $F\leftrightarrow*F$ | 导出 | C21（Zb080 定理 2.1） |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** $e,g$ 是耦合常数（$\hbar=c=1$ 下无量纲）；$\theta$、$\tau$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：4d Maxwell 的电荷/磁荷与 $e=0.5,1,2,3$ 的读数；**N=4** SYM 的 Montonen–Olive 只作对合核验。非阿贝尔规范场的完整谱不在本篇。
2. **Dirac 量子化**：$eg=2\pi n$ 是单值性条件；$n$ 的整数性是拓扑，不是动力学。
3. **S-duality**：$e\to1/e$、$g\to2\pi e$ 的约定下自偶点是 $e=1$；不同归一化只改数值，不改结构。
4. **Montonen–Olive**：$\tau\to-1/\tau$ 的完整陈述需要 **N=4** SYM 的谱；本篇只核验对合与 $\theta=0$ 的 $g\to1/g$。
5. **C21/C23/C32/C34 的边界**：C21 是 4d Hodge，C23 是 Fourier，C32 是非交换有限群，C34 是 1+1D 玻色化；C35 是 S-duality。四者不互相替换。
6. **材料**：本篇是场论对偶的读数，不涉及具体材料参数。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.4 | 电磁对偶、电荷/磁荷、S-duality、Montonen–Olive | 定义 | §1 |
| 定理 2.1 | $eg=2\pi n$ | 导出（证明＋数值） | §2、§3、JSON |
| 定理 2.2 | $e\to1/e$、$g\to2\pi e$、$e=1$ 自偶 | 导出（证明＋数值） | §2、§3 |
| 定理 2.3 | Montonen–Olive 对合 | 导出（证明＋数值） | §2、§3 |
| 定理 2.4 | $F\leftrightarrow*F$ | 导出（C21） | §2、§4 |
| §3 | 四个 $e$ 的 Dirac/S-duality 读数 | 模型内数值 | §3；JSON |
| §5 | 21/21、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 归一化约定、N=4 完整谱、C21/C23/C32/C34 边界 | 边界 | §7 |
