# Zd050 · 电阻等于浴对电流的位置退相干：五步的 Zero 化与档位

> 篇号：Zd050
> 状态：正式篇（判定篇）
> 前置：Zb072（$D[J]$、判据一/二、$2\Delta$ 门槛、I_bath）、Zb005（舞台色散）、Zb019（时间）、Zb037（能隙）、Zb025（GKSL）、Zb004（整数流）
> 登记日期：2026-12-04

## 摘要

本篇把“电阻”写成 Zero 舞台上的一个**位置退相干**问题，而不是“电子撞到原子”的外部图像。五步各有库内出处：

1. **舞台（时空）**：电子在舞台图上运动，色散 $\varepsilon_k=t\lambda_k-2dt$（Zb005 定理 1.2）；“分子”的振动不是背景里的机械振动，而是舞台自己的声子支。
2. **浴**：系统-浴耦合取 $H_{\rm int}=g\,A\otimes B$，浴的谱形与截止由舞台声子支给（Zb072 的 I_bath），只有 $g$ 是具名条件（C）。
3. **电阻**：电流的衰减由 $D[J]=\sum_k\gamma_k(A_k^\ast JA_k-\tfrac12\{A_k^\ast A_k,J\})$ 完全给出；电阻在这一层就是 $-\langle D[J]\rangle/\langle J\rangle$（Zb072 §7.2），与 Drude 对接 $\rho=m_e\Gamma/(n\cdot4\pi\alpha)$（Zb072 §10）。
4. **零电阻**：配对项与电流对易（$[H_{\rm BCS},J]=0$），偶算符谱权在 $0<\omega<2\Delta$ 上为零；$\Gamma=\int_{2\Delta}^\infty S_A n_{\rm bath}$，热浴给 $\Gamma\le C'e^{-2\Delta/T}$（Zb072 命题 9.3–9.4、推论 9.5）。
5. **两条判据**：浴对电流透明（$[A_k,J]=0$）或状态对浴透明（基态是只能往下掉的浴的不动点），各自给不衰减的电流（Zb072 §8–§9）。

**判定**：电阻的**形式**在 Zero 里是导出的（给定 GKSL 与浴模型）；“零电阻”是 $T\to0$ 的极限，有限温下是 $e^{-2\Delta/T}$；耦合 $g$ 与吸引是 C，GKSL 与浴模型是 I。$\blacksquare$

## §1 五步

**第一步：舞台（时空）.** 舞台是图，电子是舞台上的激发；色散由 Zb005 定理 1.2 给。时间不是外部背景，而是舞台上的演化（Zb019）。**“分子在振动”在 Zero 里的读法是：质子的位移是舞台顶点/边的位移，声子是舞台的振动模式**——不是“振动发生在时空里”，而是“振动就是舞台的一部分”。

**第二步：浴 = 舞台的声子支.** Zb072 的 I_bath 取声子 $\omega_k=c\sqrt{\lambda_k}$，浴谱 $J(\omega)=g^2\rho_\omega(\omega)$，三维低端 $\rho_\omega\propto\omega^2$，截止 $\omega_{\max}=2c\sqrt d$（命题 9.6）。**谱形与截止导出，耦合 $g$ 是 C。**

**第三步：电阻 = 浴对电流的耗散.** 在 GKSL 演化下
$$
\frac{d}{dt}\langle J\rangle=\langle D[J]\rangle,\qquad
D[J]=\sum_k\gamma_k\bigl(A_k^\ast JA_k-\tfrac12\{A_k^\ast A_k,J\}\bigr).
\tag{1.1}
$$
电阻定义为 $-\langle D[J]\rangle/\langle J\rangle$；$\Gamma:=-\langle D[J]\rangle/\langle J\rangle$ 给 Drude 的 $1/\tau$，$\rho=m_e\Gamma/(n\cdot4\pi\alpha)$（Zb072 §7.2、§10）。**正常态的位置退相干**：$A_i=|i\rangle\langle i|$ 给 $D[J]=-\gamma J$，$\langle J\rangle(t)=\langle J\rangle(0)e^{-\gamma t}$（命题 8.3）。

**第四步：零电阻 = 能隙门槛.** 配对项与电流对易（$[H_{\rm BCS},J]=0$，数值 $8.9\times10^{-16}$）；偶算符谱权在 $0<\omega<2\Delta$ 上为零（命题 9.4，Mattis–Bardeen 数值 $0.0$）。于是
$$
\Gamma=\int_{2\Delta}^{\infty}S_A(\omega)\,n_{\rm bath}(\omega)\,d\omega\ \le\ C'e^{-2\Delta/T}.
\tag{1.2}
$$
**零电阻是门槛，不是绝对零**：$T\to0$ 时指数压到零；有限温下是“指数小”。

**第五步：两条判据.** 判据一（浴对电流透明）：$[A_k,J]=0\Rightarrow D[J]=0$（定理 8.1）。判据二（状态对浴透明）：基态携流、浴只取走能量 $\Rightarrow$ 电流不动（定理 9.1）；配对把基态与激发隔开 $2\Delta$，这是判据二的门槛。

## §2 档位表

| 项 | 档位 | 依据 |
|:--|:--|:--|
| 舞台色散 $\varepsilon_k$ | 导出 | Zb005 定理 1.2 |
| 声子谱 $\omega_k=c\sqrt{\lambda_k}$、$\omega_{\max}$ | 导出 | Zb006 定理 2.3、Zb072 命题 9.6 |
| 浴谱 $J(\omega)=g^2\rho_\omega$ | 导出（谱形）；$g$＝C | Zb072 的 I_bath |
| $D[J]$ 与 $\Gamma=-\langle D[J]\rangle/\langle J\rangle$ | 导出（给定 GKSL） | Zb072 §7.2、定理 7.1 |
| GKSL 形式 | 结构选择（I3） | Zb025（已登记） |
| $\rho=m_e\Gamma/(n\cdot4\pi\alpha)$ | 导出（给定 $\Gamma,n$） | Zb072 §10 |
| 能隙 $\Delta$ | 导出（给定吸引）；吸引＝C | Zb037 定理 2.2 |
| $S_A(\omega)=0$（$0<\omega<2\Delta$） | 导出 | Zb072 命题 9.4 |
| $\Gamma\le C'e^{-2\Delta/T}$ | 导出 | Zb072 推论 9.5 |
| 判据一、二 | 导出 | Zb072 §8–§9 |
| $g$（耦合）、$\beta$、$n$ | 具名条件（C） | 表外 |

## §3 测量（Zb072 的核验）

- $L=4$ 周期链：动量基浴给 $\max|D[J]|=0$、$\langle J\rangle(t)\equiv1.0$；位置基浴给 $D[J]=-\gamma J$，$\langle J\rangle(8)=3.35\times10^{-4}$，与 $e^{-\gamma t}$ 逐点相等。
- 8 模环、$V=1$：$\max|[H_{\rm BCS},J]|=8.9\times10^{-16}$。
- Mattis–Bardeen：$\omega<2\Delta$ 上 $\sigma_1/\sigma_n$ 的最大值 $0.0$；$1.01\cdot2\Delta$ 处 $0.140$；$\Delta=0$ 时 $\omega=0.01$ 给 $1.0$。
- $64^3$ 格：$\omega_{\max}=3.464102=2\sqrt3$，累积模数幂次 $3.022$。

## §4 边界

1. **有限温**：$\Gamma\le C'e^{-2\Delta/T}$ 是平均场层面的指数压低；精确谱下 $2\Delta$ 不是精确阈值（Zb072 命题 9.8–9.9），$2\Delta$ 是标尺。
2. **$g$ 是 C**：浴谱形导出，耦合强度是输入；这是“电阻全 Zero 化”后剩下的唯一外部耦合数。
3. **GKSL 是 I3**：换浴模型，$D[J]$ 的形式会变；“电阻＝浴对电流的耗散”这条分解不变。
4. **$\Delta$ 的吸引是 C**（Zb037 定理 2.2）；$\beta$、$n$ 是材料量（C）。
5. **舞台选择是 I**：图/维度/边界条件由材料定；给定舞台，色散与声子支是导出。

## §5 记账与自检

| 项 | 类别 | 说明 |
|:--|:--|:--|
| 五步（§1） | 推导链 | 每步引 Zb072/Zb005/Zb019/Zb037 |
| 档位表（§2） | 记账 | C/I/导出逐条 |
| 测量（§3） | 数据 | Zb072 的核验数 |
| 边界（§4） | 边界 | 五条 |

| 条目 | 内容 | 类别 | 依据 |
|:--|:--|:--|:--|
| §1 第一/二步 | 舞台与浴 | 导出/形式 | Zb005、Zb072 |
| §1 第三/四步 | 电阻与零电阻 | 导出（给定 C/I） | Zb072 §7.2、§9 |
| §2 表 | 档位 | 记账 | — |
| §3 | 测量 | 数据 | Zb072 |
| §4 | 边界 | 边界 | 五条 |

**一句话**：在 Zero 里，电阻不是“电子撞到原子”，而是“舞台的浴测量了电流的位置”；零电阻不是“电子不受阻”，而是“能隙让浴在 $2\Delta$ 以下没有谱权可交换”。分子振动、时空、浴是同一个舞台的三面。
