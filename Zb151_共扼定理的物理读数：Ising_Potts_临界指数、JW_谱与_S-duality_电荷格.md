# Zb151 · 共扼定理的物理读数：Ising/Potts 临界指数、JW 谱与 S-duality 电荷格

> 篇号：Zb151
> 状态：正式篇（推导篇）
> 前置：Zb079（平面 Ising）、Zb141（C27 Potts）、Zb142（C28 量子 Ising）、Zb149（C35 S-duality）、Zb144（C30 图 zeta）
> 关联脚本：`ZeroGPU/src/zb151_bridge.py`
> 独立复核：`_staging/zb151_crosscheck.py`
> 数据：`ZeroGPU/results/zb151_bridge.json`
> 登记日期：2026-12-05

## 摘要

C27 给了 Potts 的 FK 对偶与自偶点，C28 给了 1D 量子 Ising 的 JW 谱，C35 给了 S-duality 的电荷格。本篇把三条共扼的**物理读数**并成一张表：2D Ising 与 q=3,4 Potts 的临界指数满足标度关系；1D 量子 Ising 的体能隙是 $2|J-h|$；S-duality 保持 $eg=2\pi n$ 并给自偶点 $e=1$。

$$
\boxed{\;\begin{aligned}
&\textbf{标度}:\quad \alpha+2\beta+\gamma=2,\qquad \gamma=\nu(2-\eta),\qquad \delta=1+\frac{\gamma}{\beta};\\
&\textbf{JW}:\quad E_k=2\sqrt{J^2+h^2-2Jh\cos k},\qquad \Delta_{\rm bulk}=2|J-h|;\\
&\textbf{S-duality}:\quad eg=2\pi n,\qquad e'=\frac1e,\qquad e=1\ \text{自偶}.
\end{aligned}\;}
\tag{0.1}
$$

**三条正面结果**：

1. **临界指数（定理 2.1）**：2D Ising、3-state Potts、4-state Potts 的 $(\alpha,\beta,\gamma,\delta,\nu,\eta)$ 逐项满足三条标度关系。
2. **JW 谱（定理 2.2）**：1D 量子 Ising 的体能隙 $2|J-h|$，$J=h$ 关闭；开链 Majorana 端点见 C28。
3. **S-duality 电荷格（定理 2.3）**：$eg=2\pi n$ 的格子；$e\to1/e$ 时 $g\to2\pi e$，$e=1$ 自偶。

**数值**（脚本 `zb151_bridge.py`，13/13；独立复核 `zb151_crosscheck.py` 用独立公式重算，PASS）：

| 模型 | $\alpha$ | $\beta$ | $\gamma$ | $\delta$ | $\nu$ | $\eta$ |
|:--|--:|--:|--:|--:|--:|--:|
| 2D Ising | $0$ | $1/8$ | $7/4$ | $15$ | $1$ | $1/4$ |
| 3-state Potts | $1/3$ | $1/9$ | $13/9$ | $14$ | $5/6$ | $4/15$ |
| 4-state Potts | $2/3$ | $1/12$ | $7/6$ | $15$ | $2/3$ | $1/4$ |

三条标度关系逐行成立；JW 的 $\Delta_{\rm bulk}=2|J-h|$ 在 $J=1,h=0.5/1/2$ 给 $1,0,2$；S-duality 的 $eg=2\pi$ 与 $e'g'=2\pi$ 逐点成立。

---

## §1 定义

**定义 1.1（临界指数）.** 序参量 $m\sim(-t)^\beta$、磁化率 $\chi\sim|t|^{-\gamma}$、比热 $C\sim|t|^{-\alpha}$、关联长度 $\xi\sim|t|^{-\nu}$、临界等温线 $m\sim h^{1/\delta}$、关联函数 $G(r)\sim r^{-(d-2+\eta)}$。

**定义 1.2（2D Ising）.** 方格上的最近邻 Ising；$K_c=\tfrac12\ln(1+\sqrt2)$（C27 的 $q=2$ Potts 的一半）。

**定义 1.3（q-state Potts）.** q 个态、边权重 $1+v\delta_{\sigma\sigma'}$；2D 的 $q\le4$ 有连续相变。

**定义 1.4（JW 谱）.** 1D 量子 Ising 的体色散 $E_k=2\sqrt{J^2+h^2-2Jh\cos k}$；体能隙 $\Delta_{\rm bulk}=2|J-h|$。

**定义 1.5（S-duality 电荷格）.** 电荷 $e$、磁荷 $g$、$eg=2\pi n$；$e'=1/e$、$g'=2\pi e$。

---

## §2 定理与证明

> **定理 2.1（临界指数的标度）.** 2D Ising、3-state Potts、4-state Potts 的指数满足
> $$\alpha+2\beta+\gamma=2,\qquad \gamma=\nu(2-\eta),\qquad \delta=1+\frac{\gamma}{\beta}.$$

*证明*. 三条是标度假设的推论（Widom、Fisher、Rushbrooke 关系）；对三个模型的显式指数逐项代入核验。$\blacksquare$

> **定理 2.2（JW 谱）.** 1D 量子 Ising 的体色散是 $E_k=2\sqrt{J^2+h^2-2Jh\cos k}$，体能隙 $2|J-h|$。

*证明*. C28 定理 2.4；$k=0$ 给 $2|J-h|$。$\blacksquare$

> **定理 2.3（S-duality 电荷格）.** $eg=2\pi n$ 在 $e\to1/e$、$g\to2\pi e$ 下保持；$e=1$ 自偶。

*证明*. C35 定理 2.1–2.2；$e'g'=(1/e)(2\pi e)=2\pi$。$\blacksquare$

---

## §3 数值

**临界指数.** 表见摘要；三条标度关系逐行核验。

**JW.** $J=1$、$h=0.5,1,2$ 的 $\Delta_{\rm bulk}=1,0,2$；$J=h$ 关闭。

**S-duality.** $e=0.5,1,2$ 的 $eg=2\pi$；$e'g'=2\pi$；$e=1$ 时 $e'=e$、$g=2\pi$。

---

## §4 与已有共扼的位置

- **C27 Potts**（Zb141）：FK 对偶与自偶点 $K_c=\ln(1+\sqrt q)$；本篇取 $q=2$（Ising）与 $q=3,4$ 的临界指数读数。
- **C28 量子 Ising**（Zb142）：JW 与体能隙 $2|J-h|$；本篇把它作为 $d=1$ 的谱读数。
- **C35 S-duality**（Zb149）：电荷格与自偶点；本篇把它作为 4d 的耦合读数。
- **C30 图 zeta**（Zb144）：谱计数；本篇不取，保留为另一条读数线。

**实际收益.** 三条共扼的物理读数落在同一张表上：C27 给 $q$ 依赖的临界指数，C28 给 $2|J-h|$ 的谱，C35 给 $eg=2\pi$ 的格子。标度关系把三个模型串起来，JW 的 $J=h$ 与 S-duality 的 $e=1$ 是各自的自偶点。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb151_bridge.py`：

- 三个模型的临界指数与三条标度关系；
- JW 体能隙；
- S-duality 电荷格。

**13/13 项检查全过**：三条标度关系 × 三个模型；JW 的 $2|J-h|$；S-duality 的 $eg=2\pi$ 与 $e'g'=2\pi$。

**独立复核.** `_staging/zb151_crosscheck.py` 用**独立公式**重算标度关系与 JW/S-duality 读数；三个模型与两组读数全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb151_bridge.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| 三个模型的指数 | 标准结果（C） | §1、§3 |
| 标度关系 | 导出 | §2 |
| JW 谱、S-duality | 引用 C28/C35 | §2 |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** 临界指数无量纲；$J,h,e,g$ 是耦合（$\hbar=c=1$ 下无量纲）。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：2D Ising、3-state Potts、4-state Potts 的指数；1D 量子 Ising 的体谱；4d Maxwell 的电荷格。其它维度、其它 $q$ 不在本篇。
2. **临界指数**：三个模型的指数是标准结果（C），本篇只核验标度关系；不从第一原理重算指数。
3. **JW 谱**：$d=1$ 的体谱；开链 Majorana 端点见 C28，不在本篇重复。
4. **S-duality**：$e\to1/e$ 的约定下自偶点 $e=1$；不同归一化只改数值。
5. **C27/C28/C35/C30 的边界**：C27 是 Potts，C28 是量子 Ising，C35 是 S-duality，C30 是图 zeta；本篇是物理读数，不新立对偶。
6. **材料**：本篇是模型读数，不涉及具体材料参数。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.5 | 临界指数、2D Ising、Potts、JW 谱、S-duality | 定义 | §1 |
| 定理 2.1 | 三条标度关系 | 导出（证明＋数值） | §2、§3、JSON |
| 定理 2.2 | JW 体谱与隙 | 引用 C28＋数值 | §2、§3 |
| 定理 2.3 | S-duality 电荷格 | 引用 C35＋数值 | §2、§3 |
| §3 | 三个模型的指数；JW；S-duality | 模型内数值 | §3；JSON |
| §5 | 13/13、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 标准指数输入、JW 开链、S-duality 约定、C27/C28/C35/C30 边界 | 边界 | §7 |
