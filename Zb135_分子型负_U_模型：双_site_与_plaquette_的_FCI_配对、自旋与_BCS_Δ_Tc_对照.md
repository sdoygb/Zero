# Zb135 · 分子型负 U 模型：双 site 与 plaquette 的 FCI 配对、自旋与 BCS Δ/Tc 对照

> 篇号：Zb135
> 状态：正式篇（推导篇）
> 前置：Zb134（负 U 粒子–空穴字典、FCI 分块与 BCS 填充对称）、Zb037（BCS 能隙）、Zb063（有限谱 BCS 阈值）、Zc035（舞台谱到 Tc）、Zc047（FCI 组态图）、Zc048（FCI 分块）、Zc052（稀疏 Lanczos）
> 关联脚本：`ZeroGPU/src/zb135_mol_negU.py`
> 独立复核：`_staging/zb135_crosscheck.py`
> 数据：`ZeroGPU/results/zb135_mol_negU.json`
> 登记日期：2026-12-05

## 摘要

Zb134 的负 U 字典在**分子型**模型上落地：双 site dimer 与 2×2 plaquette（4-cycle），半满，有效 $U<0$。FCI 给**精确**配对与自旋；同一舞台的 BCS 给 $\Delta$ 与 $T_c$；两者对照，给出**分子结超导**的可算入口。

$$
\boxed{\;\begin{aligned}
&\textbf{分块}:\quad [H,P]=0,\quad \dim P_\pm=\tfrac12\dim
 \quad(\text{dimer }4\to2/2,\ \text{plaquette }36\to18/18);\\
&\textbf{负 U 字典}:\quad
\langle\eta_i^\dagger\eta_j\rangle_{-U}=\langle S_i^+S_j^-\rangle_{+U},\quad
\operatorname{spec}H(-U)=\operatorname{spec}H(U)+\tfrac{UL}{2};\\
&\textbf{BCS 阈值}:\quad V_c=\frac{2}{\sum_k|\varepsilon_k|^{-1}}
 \quad(\text{dimer }1,\ \text{plaquette }0\ \text{因零能级});\\
&\textbf{配对／能隙}:\quad
\frac{|\langle\eta^\dagger\eta\rangle|}{\Delta}
=0.209\to0.110\ (\text{dimer}),\quad
0.436\to0.205\to0.109\ (\text{plaquette});\\
&\textbf{引线展宽}:\quad T_c(\Gamma)\ \text{随}\ \Gamma\ \text{下降}
 \quad(\text{dimer }1.958\to1.655,\ \text{plaquette }3.959\to3.543).
\end{aligned}\;}
\tag{0.1}
$$

**三条正面结果**：

1. **分子型 FCI 分块（定理 2.1）**：dimer 与 plaquette 都是二分图、半满，粒子–空穴 $P$ 与 $H$ 对易；dimer 的 4 维分成 $2/2$，plaquette 的 36 维分成 $18/18$；基态 $P$ 宇称 $\pm1$。负 U 与正 U 共用同一套矩阵。
2. **配对↔自旋字典（定理 2.2）**：$U\to-U$ 时谱平移 $UL/2$，配对与自旋互换；dimer 与 plaquette 的差都 $\le5\times10^{-15}$。
3. **FCI 配对 vs BCS Δ/Tc（定理 4.1）**：同一舞台的 BCS 给出 $\Delta$ 与 $T_c$；FCI 配对随 $|U|$ 增长，但**慢于** BCS 的 $\Delta$，故 $|\text{pair}|/\Delta$ 随 $|U|$ 下降。dimer 在 $U=-1$ 已过 BCS 阈值（$V_c=1$）但 FCI 配对仍非零、BCS $\Delta=0$——有限尺寸的配对关联不依赖平均场能隙。

**实际收益**：对负 U 分子，FCI 的配对是**精确**的入口；BCS 的 $\Delta/T_c$ 是**平均场**标尺；两者之比是**校准因子**；引线展宽 $\Gamma$ 给**分子结**的 $T_c$ 趋势。**边界**：有限尺寸、BCS 平均场、$T_c$ 不是相变、plaquette 的零能级、引线只作展宽；proximity/Andreev 是下一步。

---

## §1 模型

**双 site dimer.** 两个格点、一条键；半满 $N=2$：
$$
H=-t\sum_\sigma(c_{1\sigma}^\dagger c_{2\sigma}+\text{h.c.})+U\sum_{i=1,2}n_{i\uparrow}n_{i\downarrow}.
\tag{1.1}
$$
$S_z=0$ 的 FCI 空间 4 维：$|↑↓,0\rangle$、$|0,↑↓\rangle$、$|↑,↓\rangle$、$|↓,↑\rangle$。

**2×2 plaquette.** 四个格点、四条键成 4-cycle；半满 $N=4$：
$$
H=-t\sum_{\langle i,j\rangle,\sigma}(c_{i\sigma}^\dagger c_{j\sigma}+\text{h.c.})+U\sum_{i=1}^{4}n_{i\uparrow}n_{i\downarrow}.
\tag{1.2}
$$
$S_z=0$ 的 FCI 空间 36 维。紧束缚谱为 $\{-2t,0,0,2t\}$——两个**零能级**。

**负 U.** 本篇取 $U<0$（吸引）；$t=1$ 为能量单位。$U=-1,-2,-4$ 扫描；$U=+4$ 作字典对照。

**分子结.** 中心区是上述 dimer/plaquette；引线用**洛伦兹展宽** $\Gamma$ 进入中心能级：
$$
A(\omega)=\frac1\pi\sum_k\frac{\Gamma/2}{(\omega-\varepsilon_k)^2+(\Gamma/2)^2}.
\tag{1.3}
$$
这是**中心区**的展宽模型；真正的 proximity gap 与 Andreev 束缚态是下一步。

**FCI.** 组态基、Slater–Condon 三块与粒子–空穴 $P$ 按 Zc047／Zc048／Zb134；配对
$$
\eta_i=(-1)^i c_{i\uparrow}c_{i\downarrow},\qquad
S_i^+=c_{i\uparrow}^\dagger c_{i\downarrow}.
\tag{1.4}
$$
FCI 配对与自旋取 $\sum_{i<j}\langle\eta_i^\dagger\eta_j\rangle$、$\sum_{i<j}\langle S_i^+S_j^-\rangle$。

**BCS.** 同一紧束缚舞台；有限谱能隙方程
$$
1=V\sum_k\frac{1}{2\sqrt{(\varepsilon_k-\mu)^2+\Delta^2}},\qquad
1=V\sum_k\frac{\tanh(|\varepsilon_k-\mu|/2T_c)}{2|\varepsilon_k-\mu|},
\tag{1.5}
$$
半满 $\mu=0$；$V=|U|$。阈值（Zb063 定理 2.2）
$$
V_c=\frac{2}{\sum_k|\varepsilon_k|^{-1}}.
\tag{1.6}
$$
dimer 的 $\varepsilon=\pm1$，$V_c=1$；plaquette 有零能级，$V_c=0$。

---

## §2 FCI：分块、字典与配对

> **定理 2.1（dimer/plaquette 的 P 块）.** dimer 与 2×2 plaquette 都是二分图、半满 $N=L$；粒子–空穴 $P$ 满足 $[H(U),P]=0$，对 $U>0$ 与 $U<0$ 同时成立。FCI 矩阵按 $P=\pm1$ 分成等维两块：dimer $4\to2/2$，plaquette $36\to18/18$。

*证明.* 由 Zb134 定理 2.1：二分格点、半满、$U$ 项的一次项成常数；dimer 与 4-cycle 都是二分图。$\blacksquare$

**数值（脚本 `zb135_mol_negU.py`）.**

| 模型 | $L$ | 维数 | $U=-4$ 的 $E_0$ | FCI 配对 | FCI 自旋 | $P$ 块 | 基态宇称 |
|:--|--:|--:|--:|--:|--:|--:|--:|
| dimer | 2 | 4 | $-4.828427$ | $-0.426777$ | $-0.073223$ | 2／2 | $-1$ |
| plaquette | 4 | 36 | $-10.102748$ | $-0.856337$ | $-0.143663$ | 18／18 | $+1$ |

$[H,P]$ 最大元 $0$；dimer/plaquette 的 $P$ 块都等维。

> **定理 2.2（负 U 字典在分子型模型上）.** 对 dimer 与 plaquette，$U\to-U$ 时
$$
\operatorname{spec}H(-U)=\operatorname{spec}H(U)+\frac{UL}{2},
\tag{2.1}
$$
且
$$
\langle\eta_i^\dagger\eta_j\rangle_{-U}=\langle S_i^+S_j^-\rangle_{+U},\qquad
\langle S_i^+S_j^-\rangle_{-U}=\langle\eta_i^\dagger\eta_j\rangle_{+U}.
\tag{2.2}
$$

*证明.* 由 Zb134 定理 3.1 的 SO(4) 字典；dimer/plaquette 都是二分图、半满。L=2/4 的全谱与关联在 §5 逐项核验。$\blacksquare$

**数值（$U=\pm4$）.** dimer：$U=+4$ 的配对 $-0.073223$、自旋 $-0.426777$；$U=-4$ 的配对 $-0.426777$、自旋 $-0.073223$——互换差 $\le5\times10^{-16}$。plaquette：$U=+4$ 的配对 $-0.143663$、自旋 $-0.856337$；$U=-4$ 的配对 $-0.856337$、自旋 $-0.143663$——互换差 $\le2\times10^{-15}$。谱平移：dimer $4/2=4$，plaquette $4/2=8$；最大偏差 $\le5.3\times10^{-15}$。

**读法（分块的实际大小）.** dimer 的 4 维降到 2 维；plaquette 的 36 维降到 18 维。负 U 分子与正 U 分子共用同一套 FCI 矩阵；吸引侧的**配对**就是排斥侧的**自旋**，谱只差常数。对分子型模型，这是**精确**的，不是平均场。

**配对随 $|U|$ 的趋势.** dimer：$|U|=1,2,4$ 的 $|\text{pair}|=0.310634,0.361803,0.426777$；plaquette：$0.711006,0.773459,0.856337$。配对随 $|U|$ 增长、但增速变缓；自旋同时下降（dimer $0.189366\to0.073223$；plaquette $0.288994\to0.143663$）。

---

## §3 BCS：同一舞台的 Δ 与 Tc

> **定理 3.1（有限谱 BCS 的阈值与 Δ/Tc）.** 方程 (1.5) 在 $\Delta>0$ 有解当且仅当 $V>V_c$；$V_c$ 由 (1.6) 给。$T_c$ 是线性化方程的正根；$\Delta(T=0)$ 是能隙方程的正根。

*证明.* 见 Zb063 定理 2.2：$F(\Delta)=V\sum_k1/(2\sqrt{\varepsilon_k^2+\Delta^2})$ 连续、严格递减，$F(0)=V/V_c$，$F(\infty)=0$；$V>V_c$ 时介值定理给唯一正解；$T_c$ 同理由线性化方程给。$\blacksquare$

**数值（$t=1$，半满 $\mu=0$，$V=|U|$）.**

| 模型 | $U$ | $V_c$ | $\Delta$ | $T_c$ | FCI 配对 | $|\text{pair}|/\Delta$ |
|:--|--:|--:|--:|--:|--:|--:|
| dimer | $-1$ | $1$ | $0$ | $0$ | $-0.310634$ | —（阈值） |
| dimer | $-2$ | $1$ | $1.732051$ | $0.910239$ | $-0.361803$ | $0.208887$ |
| dimer | $-4$ | $1$ | $3.872983$ | $1.957615$ | $-0.426777$ | $0.110193$ |
| plaquette | $-1$ | $0$ | $1.632293$ | $0.851541$ | $-0.711006$ | $0.435588$ |
| plaquette | $-2$ | $0$ | $3.766407$ | $1.918287$ | $-0.773459$ | $0.205357$ |
| plaquette | $-4$ | $0$ | $7.876982$ | $3.958514$ | $-0.856337$ | $0.108714$ |

**读法（三个数各是什么）.**

- **阈值**：dimer 的 $V_c=1$；$U=-1$ 正好在阈值，BCS $\Delta=0$、$T_c=0$；但 FCI 配对 $-0.3106$ 仍非零——有限尺寸的**配对关联**不依赖平均场能隙。
- **零能级**：plaquette 的紧束缚谱有 $\varepsilon=0$ 两个态，$V_c=0$；任何 $V>0$ 都给 $\Delta>0$，$T_c$ 也高（$U=-4$ 时 $3.959$）。这是 4-cycle 的**模型特征**，不是材料预言。
- **$\Delta$ 与 $T_c$ 的比值**：dimer/plaquette 的 $2\Delta/T_c$ 约 $3.8$–$4.0$，接近 BCS 的 $3.53$；有限谱的修正把比值抬高。

**引线展宽 $\Gamma$.** 用 (1.3) 的 Lorentz 展宽，BCS 的 $T_c$ 随 $\Gamma$ 下降：

| 模型 | $\Gamma=0$ | $0.5$ | $1.0$ | $2.0$ |
|:--|--:|--:|--:|--:|
| dimer | $1.958$ | $1.881$ | $1.804$ | $1.655$ |
| plaquette | $3.959$ | $3.854$ | $3.749$ | $3.543$ |

展宽把中心能级的尖锐结构抹平，$T_c$ 下降；这是**分子结环境**的一阶趋势，不是 proximity 计算。

---

## §4 FCI 配对 vs BCS Δ/Tc：对照与入口

> **定理 4.1（分子型模型的配对／能隙比）.** 对 dimer 与 plaquette，FCI 配对的绝对值随 $|U|$ 增长，但慢于 BCS 的 $\Delta$；故
$$
\frac{|\langle\eta^\dagger\eta\rangle|}{\Delta}
\ \text{随}\ |U|\ \text{下降}.
\tag{4.1}
$$
dimer：$0.2089\to0.1102$（$|U|=2\to4$）；plaquette：$0.4356\to0.2054\to0.1087$（$|U|=1,2,4$）。

*证明.* 由 §2／§3 的表逐项读出；FCI 是精确对角化，BCS 是平均场；两者的归一化不同（配对是关联，$\Delta$ 是能隙），比值是**校准因子**，不是等式。$\blacksquare$

**读法（校准因子）.** 平均场的 $\Delta$ 随 $|U|$ 近似线性增长（dimer $1.732\to3.873$；plaquette $1.632\to7.877$），而 FCI 配对增长变缓（dimer $0.362\to0.427$；plaquette $0.711\to0.856$）。故在强耦合端，BCS 的 $\Delta$ **高估**了精确配对；$|\text{pair}|/\Delta$ 从 $0.2$–$0.4$ 降到 $0.1$ 量级。对分子结设计，这个比值是**把 FCI 的精确配对换算成 BCS 标尺**的因子；它依赖 $|U|$ 与模型，不是普适常数。

**有限尺寸效应（dimer 的 $U=-1$）.** BCS 在阈值给 $\Delta=0$，但 FCI 配对非零。原因是 FCI 的配对是**有限尺寸的关联**，BCS 的 $\Delta$ 是**平均场能隙**；在阈值处两者分离。这条分离是**分子型**模型的真实特征：小分子的配对关联可以在没有平均场能隙时存在。

**零能级效应（plaquette）.** 4-cycle 的零能级使 $V_c=0$、$T_c$ 偏高；这是图的谱，不是材料。plaquette 的 $|\text{pair}|/\Delta$ 起点更接近 $0.44$，下降更快；零能级放大了平均场的 $\Delta$。

**分子结入口.** 中心区的 FCI 给精确配对；同一舞台的 BCS 给 $\Delta/T_c$；引线展宽 $\Gamma$ 给 $T_c$ 的环境趋势。三步合起来是**可算入口**：

1. 用 FCI 算中心分子的配对（负 U）与自旋（正 U）；粒子–空穴字典保证两者一致；
2. 用同一紧束缚舞台解 BCS $\Delta/T_c$；用 $|\text{pair}|/\Delta$ 校准平均场；
3. 用 $\Gamma$ 扫描引线展宽，读分子结的 $T_c$ 趋势；真正的 proximity/Andreev 是下一步。

---

## §5 机器核验

**脚本与数据.** `ZeroGPU/src/zb135_mol_negU.py`；**51/51** 项检查通过；数据 `ZeroGPU/results/zb135_mol_negU.json`。独立复核 `_staging/zb135_crosscheck.py`：**PASS**。

**FCI 复核.** 用**全 Fock 空间**的 Jordan–Wigner 二次量子化重建 Hubbard $H$ 与粒子–空穴 $P$，投影到半满 $S_z=0$ 扇区；dimer/plaquette 的 $E_0$、配对、自旋与主脚本逐位相同（差 $\le2\times10^{-15}$）；$[H,P]=0$；$P$ 块 $2/2$、$18/18$。

**BCS 复核.** 用**高斯展宽的 DOS 直方图**代替离散能级，解 $\Delta/T_c$；dimer 的 $\Delta=3.8727$ vs $3.8730$、$T_c=1.9575$ vs $1.9576$；plaquette 的 $\Delta=7.8768$ vs $7.8770$、$T_c=3.9585$ vs $3.9585$。两种方法在 $0.1\%$ 内一致。

**关键读数.**

- dimer：$[H,P]$ 最大元 $0$；$P$ 块 $2/2$；$U=-4$ 的 $E_0=-4.828427$、配对 $-0.426777$、自旋 $-0.073223$；$U=+4$ 的配对／自旋互换；谱平移 $4$。
- plaquette：$[H,P]$ 最大元 $0$；$P$ 块 $18/18$；$U=-4$ 的 $E_0=-10.102748$、配对 $-0.856337$、自旋 $-0.143663$；$U=+4$ 互换；谱平移 $8$。
- BCS：dimer $V_c=1$、$\Delta(U=-4)=3.873$、$T_c=1.958$；plaquette $V_c=0$、$\Delta(U=-4)=7.877$、$T_c=3.959$；$|\text{pair}|/\Delta$ 见表 §4。
- 引线：dimer $T_c$ $1.958\to1.655$（$\Gamma=0\to2$）；plaquette $3.959\to3.543$。

**一处口径.** 有限谱的 BCS $T_c$ 是**平均场标尺**，不是相变温度；plaquette 的零能级让 $V_c=0$，$T_c$ 偏高是图谱的结果。FCI 是有限尺寸的精确解，不给 $T_c$。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| 图（dimer／4-cycle）、半满 | 结构选择（I） | §1；Zc047 组态图 |
| $t$ | 单位（锚） | 本篇取 $1$ |
| $U<0$（有效吸引） | 具名条件（C） | 分子型模型的有效参数；材料映射为 F |
| FCI 组态基与 $S_z=0$ | 结构选择（I） | Zc047 定义 1.2 |
| 粒子–空穴 $P$ | 由格点／粒子数结构给出 | Zb134 §1 |
| BCS $V=|U|$ | 具名条件（C） | 平均场配对强度；与 FCI 的 $U$ 同源 |
| 引线展宽 $\Gamma$ | 具名条件（C） | (1.3) 的中心区展宽模型 |
| $\Delta$、$T_c$ | 计算值（模型内） | §3；JSON |
| 真实材料的 $U$、$\Gamma$、proximity | 观测／文献（F） | 不在本篇 |

**量纲.** $t$ 是能量单位；$U$、$\Delta$、$T_c$、$\Gamma$ 以 $t$ 为单位；$L$、配对／自旋无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：双 site dimer 与 2×2 plaquette 的**中心区**；半满；有效 $U<0$。更大的分子、非半满、非二分图不在本篇。
2. **FCI**：精确但小（dimer 4 维、plaquette 36 维）；只到 $L=4$。配对是 $\eta_i=(-1)^i c_{i\uparrow}c_{i\downarrow}$ 的关联，不是分子超导的 $T_c$ 预言。
3. **BCS**：平均场、常数 $V=|U|$、有限谱；$T_c$ 是**标尺**，不是相变温度。plaquette 的零能级使 $V_c=0$；dimer 的 $V_c=1$。有限尺寸的配对关联可以在 $\Delta=0$ 时非零（dimer $U=-1$）。
4. **分子结**：引线只作 Lorentz 展宽 $\Gamma$；proximity gap、Andreev 束缚态、多引线相位不在本篇。$\Gamma$ 的扫描给趋势，不给真实结的谱。
5. **材料**：$U$、$\Gamma$、proximity 是有效参数；真实材料的映射是 F／C，不是本篇的定理。中心区的 FCI 配对是**可算入口**；把它变成材料预言要另一套参数与实验对照。
6. **实际范围**：本篇解决的是**分子型负 U 模型**的 FCI 配对／自旋、BCS $\Delta/T_c$ 对照与 $\Gamma$ 趋势；一般分子的指数墙不因这条字典而降低，分子结的 proximity 是下一步。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| §1 | dimer/plaquette、FCI、BCS、引线展宽 | 模型定义 | §1 |
| 定理 2.1 | 分子型 FCI 的 $P$ 块 | 导出＋数值 | §2；Zb134 定理 2.1 |
| 定理 2.2 | 负 U 字典在分子型模型上 | 导出＋数值 | §2；Zb134 定理 3.1 |
| 定理 3.1 | 有限谱 BCS 的阈值与 $\Delta/T_c$ | 导出＋数值 | §3；Zb063 定理 2.2 |
| 定理 4.1 | 配对／能隙比随 $|U|$ 下降 | 数值（dimer/plaquette） | §4；JSON |
| §4 | 分子结入口（FCI→BCS→$\Gamma$） | 判定 | §4 |
| §5 | 51 项检查、独立复核 | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
