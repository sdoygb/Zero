# Zc031 · 核力的 Zero 基座：能量标度、色选择与一个输入

> 篇号：Zc031 ｜ 状态：定稿（Zc 系列第三十一篇；不占 Zb 号，不进库）｜ 日期：2026-11-21
> 依据：Zb028（纤维）、Zb032（$\mathfrak{su}(3)$ 与色单态）、Zb034（强子多重态）、Zb039（$A^2$ 质量单元）、Zb042（$q_{\rm slot}$、$2q/8q$、四段结构）、Zb065（质子质量）
> 输入分类：纤维 $\Gamma_{16}$ 的构造＝I；$1/r$ 极限与格距 $a$＝I；标量-同位旋标量（$\sigma$）的质量与耦合＝**C（本理论的唯一输入）**
> 定位：把「核力」拆成**能量标度**（导出）、**色选择**（导出）、**机制**（以 $\sigma$ 为具名输入）三块。

---

## §0 结论（五条）

1. **能量标度是导出的**：Zb042 的每格能量 $q_{\rm slot}=A^2\sqrt5\theta_\kappa^2=1.099271$ MeV 给出两个锚点——氘核 $2q_{\rm slot}=2.1985$ MeV（$-1.17\%$）、饱和 $8q_{\rm slot}=8.7942$ MeV（$-0.005\%$）。这一层不需要新输入。
2. **强子结构是导出的**：Zb034 给介子 $q\bar q=\mathbf 8\oplus\mathbf 1$、重子 $\mathbf 3^{\otimes3}=\mathbf{10}\oplus\mathbf 8\oplus\mathbf 8\oplus\mathbf 1$、$\mathbf 6^{\otimes3}=56\oplus70\oplus70\oplus20$；介子质量数值不在库内（Zb034 自检表明说）。
3. **色选择是导出的**：纤维 $\Gamma_{16}=K_4\square K_2\square K_2$ 的谱为 $\{0,2,4,6,8\}$（重数 $1,2,4,6,3$）；$K_4$ 三重态（色八重态）在色单态核子间的交换矩阵元为零（$\operatorname{tr}T^a=0$），有效模只剩 $K_4$ 单态的 $\{0,2_{\rm spin},2_{\rm iso},4_{\sigma\tau}\}$。
4. **机制差一个输入**：在标准算符指派下，氘核道（$S=1,T=0$）的净符号是 $+12/16=+3/4$（**排斥**）；中心吸引以**标量-同位旋标量**道（$\sigma$）的质量与耦合为具名条件（C）。
5. **边界**：本理论给的是**能量标度＋多重态＋色选择＋单玻色交换型势的形状**；氘核束缚的吸引道（标量-同位旋标量）以 $\sigma$ 的质量与耦合为具名条件（C）。

---

## §1 能量标度（Zb042）

$$
q_{\rm slot}=A^2c_N,\qquad c_N=\sqrt5\,\theta_\kappa^2,\qquad \theta_\kappa=\frac\pi{12}-\frac29 ,
\tag{1.1}
$$

$$
2q_{\rm slot}=2.1985\ \text{MeV}\ (\text{氘核 }2.2246,\ -1.17\%),\qquad
8q_{\rm slot}=8.7942\ \text{MeV}\ (\text{饱和 }8.7946,\ -0.005\%).
\tag{1.2}
$$

**读法**：$2q$ 是"一个未配对同位旋格"，$8q$ 是"$16/2$ 格"——两个都是**计数**；它们给核力的能量刻度，力的形状见 §3–§4。

## §2 强子结构（Zb034）

| 对象 | 分解 | 状态 |
|:--|:--|:--|
| 介子 | $q\bar q=\mathbf 8\oplus\mathbf 1$；$J=0/1$ 四族 | 导出 |
| 重子 | $\mathbf 3^{\otimes3}=\mathbf{10}\oplus\mathbf 8\oplus\mathbf 8\oplus\mathbf 1$ | 导出 |
| $SU(6)$ | $\mathbf 6^{\otimes3}=\mathbf{56}\oplus\mathbf{70}\oplus\mathbf{70}\oplus\mathbf{20}$ | 导出 |
| 介子质量数值 | — | **不在库内**（Zb034 明说） |

## §3 纤维与耦合谱（本文的计算）

**构造（I）**：在每个舞台顶点取纤维 $\Gamma_{16}=K_4\square K_2\square K_2$（色 4 × 自旋 2 × 同位旋 2）。

**谱（导出，给定图）**：$\operatorname{spec}=\{0,2,4,6,8\}$，重数 $(1,2,4,6,3)$，和 $16$。

**核子嵌入（构造＋计算）**：核子是 $qqq$ 的 $\varepsilon$ 单态（Zb034 定理 2.2），在 $K_4$ 上取 $n=\frac1{\sqrt3}(0,1,1,1)$；配自旋 $1/2$、同位旋 $1/2$。耦合谱：

$$
g_\lambda=\Bigl\{\tfrac3{16},\ \tfrac38,\ \tfrac14,\ \tfrac18,\ \tfrac1{16}\Bigr\}\quad(\lambda=0,2,4,6,8),\qquad \sum_\lambda g_\lambda=1 .
\tag{3.1}
$$

**核验**：$16\times16$ 图 Laplacian 对角化、按 $\lambda$ 分组求 $|\langle\psi_N|\phi_k\rangle|^2$ 之和，得 $\{0.1875,0.375,0.25,0.125,0.0625\}$——逐项一致。

## §4 色选择与氘核道

**色选择（导出，给定 $\mathfrak{su}(3)$）**：$K_4$ 三重态模的交换顶点是 $\langle n|T^a|n\rangle=\frac13\operatorname{tr}T^a=0$；故有效模集

$$
\Lambda_{\rm eff}=\{0,\ 2_{\rm spin},\ 2_{\rm iso},\ 4_{\sigma\tau}\},\qquad g_\lambda=\tfrac3{16}\ \text{每个}.
\tag{4.1}
$$

**氘核道（$S=1,T=0$）**：

| 模 | $O$ | 期望 | 符号 |
|:--|:--|--:|--:|
| $\lambda=0$ | $1$ | $1$ | $-3/16$（吸引） |
| $\lambda=2_{\rm spin}$ | $\sigma\cdot\sigma$ | $+1$ | $-3/16$（吸引） |
| $\lambda=2_{\rm iso}$ | $\tau\cdot\tau$ | $-3$ | $+9/16$（排斥） |
| $\lambda=4$ | $\sigma\tau$ | $-3$ | $+9/16$（排斥） |
| 合计 | | | $\mathbf{+12/16=+3/4}$（排斥） |

**读法**：在标准算符指派下净和为正（$+3/4$）；中心吸引以**标量-同位旋标量**道（$\sigma$）为具名输入（C）。

**算符层面的读法**：四模合成 $-\frac34 q_{\rm slot}P_\sigma P_\tau$（自旋-同位旋交换，Majorana 型）；氘核（$S=1,T=0$）落在 $P_\sigma P_\tau=-1$ 的排斥本征值上。

## §5 一个输入：$\sigma$

单玻色交换型势：

$$
V_{NN}(r)=-\frac{g_\sigma^2}{4\pi}\frac{e^{-m_\sigma r}}{r}
+\frac{g_\omega^2}{4\pi}\frac{e^{-m_\omega r}}{r}
+\text{（}\pi,\rho\text{ 的张量/自旋项）}.
\tag{5.1}
$$

Zero 侧能提供的：能量标度 $q_{\rm slot}$、多重态、色选择、力程的形式 $a/\sqrt\lambda$。**输入**：$m_\sigma$、$g_\sigma$（标量-同位旋标量）按具名条件（C）记——这是本理论的唯一输入。

**中心道的量级**：纤维的 $\lambda=0$ 中心模给 $\frac3{16}q_{\rm slot}=0.206$ MeV 的 $1/r$ 吸引——比氘核结合能 $2.2246$ MeV 小 $10.8$ 倍；相干增强需 $N_v\sim117$ 个舞台顶点，$N_v$ 无库内来源。故中心吸引记为**输入（C）**，不是纤维单粒子模的导出结果。

**判定**：本理论是"**Zero 基座＋一个输入**"的核力理论：能量刻度与选择规则可导出，机制的核心参数是 C。单玻色交换型势本身是「介子参数输入」的有效理论；本文写明哪一件是输入。

## §6 记账

| 项 | 类别 | 说明 |
|:--|:--|:--|
| $q_{\rm slot}$、$2q$、$8q$ | 导出／读数 | Zb042；$2q/8q$ 的核对应是计数读数 |
| 介子/重子多重态 | 导出 | Zb034 |
| 纤维 $\Gamma_{16}$ 构造 | 结构选择（I） | 色×自旋×同位旋的笛卡尔积 |
| 谱 $\{0,2,4,6,8\}$ | 导出（给定图） | 本文核验 |
| 耦合谱 $g_\lambda$ | 导出（给定嵌入） | 核子 $qqq$ $\varepsilon$ 单态 |
| 色选择 $\Lambda_{\rm eff}$ | 导出（给定 $\mathfrak{su}(3)$） | $\operatorname{tr}T^a=0$ |
| $m_\sigma$、$g_\sigma$ | **具名条件（C）** | 本理论唯一输入 |
| 夸克相位 $\theta_{u,d}$ | C | 六夸克式用；未在库内 |
| 格距 $a$ | I | 力程 $a/\sqrt\lambda$ 的尺度 |

## §7 复跑

```bash
cd /Users/oygb/Downloads/Zero261114
python3 src/fiber_gamma16.py
```

**核对数**：谱 $\{0,2,4,6,8\}$（重数 $1,2,4,6,3$）；$g_\lambda=\{0.1875,0.375,0.25,0.125,0.0625\}$；氘核道净和 $+12/16$；$q_{\rm slot}=1.099271$ MeV；$2q=2.198542$、$8q=8.794169$。
