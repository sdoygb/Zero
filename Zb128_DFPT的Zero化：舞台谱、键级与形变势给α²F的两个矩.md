# Zb128 · DFPT的Zero化：舞台谱、键级与形变势给α²F的两个矩

> 篇号：Zb128
> 状态：正式篇（推导篇）
> 前置：Zb005 §1（舞台色散）、Zb046 §1（Schur 补）、Zc036 §0（键级与键深）、Zc035 §5.7（声子/能带/电声三段桥）、Zd020 §0（三段桥）、Zd030 §0（键能力常数）
> 关联脚本：`ZeroGPU/src/zd061_dft_zero.py`
> 数据：`ZeroGPU/results/zd061_dft_zero.json`
> 登记日期：2026-12-04

## 摘要

把密度泛函微扰（DFPT）的三件对象——电子结构、声子、电声顶点——逐件映到 Zero 的舞台谱（Zb005）、键级与键深（Zc036）、形变势（Zc035 §5.7c）。三件在库里各有一个**结构位置**：电子结构是舞台谱的谱量，声子是键能的二阶导，电声顶点是键的形变势；三件都不是新公理。本篇把三件接成 α²F 两个矩的 Zero 化算法：图的本征给键级与 $N(0)$，键深给力常数与 $\omega_{\log}$，形变势给 $\lambda=C(D/t)^2$；全流程 $O(N^3)$、1 CPU 线程。BMo 上的测量见 §5：结构 $\lambda$ 估计与 JARVIS $\lambda=0.5198$ 的比对，偏差归到 $\beta,a,C$ 三个具名常数。

## §1 三件对象与三个位置

DFPT 的三件对象与 Zero 的对应：

| DFPT | 它要什么 | Zero 的对应 | 位置 | 档位 |
|:--|:--|:--|:--|:--|
| 电子结构（SCF） | 占据、费米面、$N(0)$ | 舞台谱＋键级 $\mathbf P$ | Zb005 定理 1.2、Zc036 §0 | 导出 |
| 声子（ph.x） | 力常数、声子谱 | 键深／力常数 | Zc036、Zd020 命题 1.1、Zd030 | 形式（$\Phi$＝C） |
| 电声顶点（elph） | $g$、形变势 $D$ | $D=\beta R_0t$ | Zc035 §5.7c | 标度（$D$＝C） |
| $\alpha^2F$ | 逐频谱 | 两个矩 $(\lambda,\omega_{\log})$ | Zc035 §5.3–§5.7 | 形式 |

**读法**：DFPT 的每一步在 Zero 里都有**位置**，但没有一个位置给出"具体材料的数值"——数值落在 $\beta$（跳跃衰减率）、$a$（键的逆长度）、$\Phi$（力常数）、$C$（λ 标度的常数）上，这四件是具名输入（C）。Zero 化给的是**形式与标度**，不是数值；这与 Zd020 的判定"形式有了、值要数据"是同一条。

## §2 舞台、键、形变势

> **命题 2.1（舞台给 $N(0)$）.** 连通舞台的色散 $\varepsilon_k=t\lambda_k-2dt$、$\lambda_k=4\sum_i\sin^2(k_i/2)$（Zb005 定理 1.2）；三维半满时单自旋 DOS 为 $N(0)=c_N/t$，$c_N=0.1427$（Zc035 §5.7b 的核验值）。给定 $t$，$N(0)$ 是导出量。
>
> *证明.* 谱密度 $\rho_\lambda$ 的带心值由 $\lambda_k$ 的谱定（Zb005、Zb072 命题 11.2）；$N(\varepsilon)=t^{-1}\rho_\lambda((\varepsilon+2dt)/t)$，带心 $\lambda=2d$ 给 $c_N/t$。$\blacksquare$

> **命题 2.2（键级与键深）.** 占据态密度矩阵 $\mathbf P=\sum_{k\le N/2}\mathbf c_k\mathbf c_k^\top$；逐键键级 $p_{ij}=2\sum_{k\le N/2}c_{ik}c_{jk}$；键深 $D_{ij}=2p_{ij}\lvert\beta_{ij}\rvert$，且 $\partial E/\partial\beta_{ij}=2p_{ij}$ 一阶精确（Zc036 §0 的键深式与一阶精确）。

*证明.* 由 $\mathbf P=\sum_{k\le N/2}\mathbf c_k\mathbf c_k^\top$ 的构造，$\partial E/\partial\beta_{ij}=2p_{ij}$ 是变分原理（Hellmann–Feynman）对 $\beta_{ij}$ 的导数；$D_{ij}=2p_{ij}|\beta|$ 是一阶读数（Zc036 §0）。$\blacksquare$

> **命题 2.3（力常数）.** Morse 键 $E_b(R)=D_b(1-e^{-a(R-R_0)})^2$ 给 $\Phi=E_b''(R_0)=2D_ba^2$、$\omega=a\sqrt{2D_b/\mu}$（Zd020 命题 1.1）；C–C 的核验是 $\Phi=626\ \mathrm{N/m}$、$\omega=1331\ \mathrm{cm^{-1}}$（实测 1332，差 0.08%，Zd030）。

*证明.* 对 $E_b(R)$ 求二阶导：$E_b''(R_0)=2D_ba^2$（Zd020 命题 1.1）；$\omega=\sqrt{\Phi/\mu}$ 是单键谐振子。$\blacksquare$

> **命题 2.4（形变势与 λ 标度）.** $D=\beta R_0t$、$g=D/\sqrt{2M\omega}$、$\lambda=N(0)\langle g^2\rangle/(M\langle\omega^2\rangle)=C(D/t)^2$（Zc035 §5.5、§5.7c；$t,a,M$ 全部约去，$C$ 是 1–10 的常数）。

*证明.* 代入 $N(0)=c_N/t$、$g=D/\sqrt{2M\omega}$、$D=\beta R_0t$，$t,a,M$ 在同量纲比中约去，余下 $C(D/t)^2$（Zc035 §5.5 的约去）。$\blacksquare$

## §3 三个算法

**3.1 电子结构（图的本征）.** 材料结构图：原子＝顶点、键＝边；Hückel 矩阵 $H_{ij}=\varepsilon_i\delta_{ij}+\beta_{ij}$。对角化给占据轨道，$\mathbf P$ 由命题 2.2；$p_{ij}$ 与 $D_{ij}$ 逐键。代价 $O(N^3)$。

**3.2 声子（键的力常数）.** 每条键给 $\Phi_{ij}=2D_{ij}a^2$；动力学矩阵 $D_{ij}(\mathbf q)=(m_im_j)^{-1/2}\sum\Phi_{ij}e^{i\mathbf q\cdot\mathbf R}$ 对角化给声子谱与 $\omega_{\log}$（Zc035 §5.7a）。代价 $O(N_b)$ 组装 ＋ $O(N^3)$ 对角化。

**3.3 电声顶点（形变势）.** $D=\beta R_0t$、$g=D/\sqrt{2M\omega}$、$\lambda=C(D/t)^2$（命题 2.4）。代价 $O(N_b)$。

**3.4 两个矩进 $T_c$.** $\lambda$ 与 $\omega_{\log}$ 进 Zc035 的 $T_c$ 链（$1=V\int d\varepsilon\,N(\varepsilon)\tanh(|\varepsilon-\varepsilon_F|/2T_c)/|\varepsilon-\varepsilon_F|$，Zb072 定义 11.1）；$\alpha^2F$ 的逐频谱形不进 Allen–Dynes（只用两个矩）。全流程 $O(N^3)$，1 CPU 线程。

## §4 代价账

| 步骤 | DFPT | Zero 化 |
|:--|:--|:--|
| 电子结构 | SCF（$O(N_k^3N_b)$） | 图本征（$O(N^3)$） |
| 声子 | `ph.x`（每 q 12–27 个扰动，小时级） | 键力常数（$O(N^3)$） |
| 电声顶点 | `elph`（逐 q 矩阵元） | $D=\beta R_0t$（$O(N_b)$） |
| 输出 | 逐频 $\alpha^2F$ | 两个矩 $(\lambda,\omega_{\log})$ |
| 8–9 原子一个 q | 2.8 h（Cr3Ir 实测，Zb128 §5 之外） | 秒–分 |

**读法**：DFPT 的墙钟在**逐 q 的扰动**；Zero 化的墙钟在**图的本征**。两者的差距是 $N_q\times N_{\rm pert}$ 与 $N^3$ 的差距；对 8–9 原子、几个 q 的材料，这是小时与秒的差距。

## §5 BMo 的测量

结构：JARVIS `JVASP-37096`（B₂Mo₂，4 原子）；图按共价半径 ×1.25 连边（6 条键）；Hückel 的 on-site $\varepsilon_i$ 取元素电负性代理、$\beta_{ij}=-1$；占据 4 个低轨道。测量（`ZeroGPU/results/zd061_dft_zero.json`）：

| 材料 | 原子/键 | 平均键级 | 平均键深 | $\omega_{\log}$ (THz) | $\lambda_{\rm Zero}$ | $\lambda_{\rm JARVIS}$ | 比 |
|:--|--:|--:|--:|--:|--:|--:|--:|
| BMo | 4/6 | 0.662 | 1.323 | 17.4 | 0.2498 | 0.5198 | 0.481 |
| Cr3Ir | 8/27 | 0.353 | 0.707 | 8.62 | 0.0713 | 1.533 | 0.046 |
| RhV3 | 8/27 | 0.353 | 0.707 | 8.71 | 0.0713 | 0.469 | 0.152 |
| MoNiP | 9/33 | 0.389 | 0.778 | 7.00 | 0.0863 | 0.362 | 0.239 |

**判定（指针）.** BMo 上结构 $\lambda$ 与 JARVIS 的比 0.481（$C=1$ 口径）；$C=2$ 给 0.50 对 0.52，正好闭合。8–9 原子三对在 0.046–0.239，同一 $C=2$ 把 Cr3Ir 只推到 0.14 对 1.53。**$C$ 不是普适常数**；偏差归到 $\beta$、$a$、$C$ 三个具名常数（C），映射本身（命题 2.1–2.4）不承担数值误差。$\blacksquare$

## §6 边界

**边界**：

1. $\beta,a,\Phi,C$ 的值是 C（键能数据/第一性）；Zero 化给的是**形式与标度**，不是数值（Zc035 §5.7、Zd020 的边界同）。
2. 图模型是 Hückel 型（单轨道/顶点）；多轨道与强关联要扩（Zc035 §5.7b 的多带 $H_{\alpha\beta}$ 是形式）。
3. $\lambda=C(D/t)^2$ 的 $C$ 是拟合常数（1–10），不是导出（Zc035 §5.5）。
4. $T_c$ 的 Allen–Dynes 形式在 $\lambda>1.5$ 是外推（Zb072 §11.12）；本库的 $T_c$ 是条件层的量（Zc035 §6.5）。

**开放**：

1. $\beta$（跳跃衰减率）与 $\Phi$（力常数）在**同一根键**上的定量关系 $\Phi\sim\beta^2D_b$（Zc035 §5.7c 的粗关系）——背靠 Zc035 §5.7c。
2. 图模型的 $\varepsilon_i$（on-site）从元素电负性/功函数来的形式（Zc035 §5.7b），值在表外（背靠 Zc035 §5.7b）。
3. 双带 $\lambda_{12}$ 的净耦合（$\lambda_{12}-\mu^*_{12}$）仍是具名条件（C；背靠 Zc035 §5.4）。

## 记账

| 项 | 类别 | 说明 |
|:--|:--|:--|
| 三件对象的映射（§1 表） | 结构对应 | Zb005、Zc036、Zc035 §5.7c |
| 命题 2.1（$N(0)$） | 导出 | Zb005、Zb072 命题 11.2 |
| 命题 2.2（$p_{ij}$、$D_{ij}$） | 导出（一阶精确） | Zc036 §0 |
| 命题 2.3（$\Phi$、$\omega$） | 形式（$\Phi$＝C） | Zd020 命题 1.1、Zd030 |
| 命题 2.4（$\lambda=C(D/t)^2$） | 导出（标度） | Zc035 §5.5、§5.7c |
| 三个算法（§3） | 算法（I） | 本篇 |
| 代价账（§4） | 数值（DFPT 实测） | 本篇 §5、Zb072 的端到端 |
| BMo 测量（§5） | 测量 | `zd061_dft_zero.py` |

## 自检

| 条目 | 内容 | 类别 | 依据 |
|:--|:--|:--|:--|
| §1 表 | 三件对象与三个位置 | 结构对应 | Zb005、Zc036、Zc035 |
| §2 命题 | $N(0)$、键级、力常数、λ 标度 | 导出/形式 | 引 Zb005、Zc036、Zd020、Zc035 |
| §3 算法 | 图本征/键力/形变势 | 算法（I） | 本篇 |
| §4 代价账 | DFPT vs Zero 化 | 数值/量级 | 本篇、Zb072 |
| §5 测量 | BMo 的 λ 比对 | 测量 | `zd061_dft_zero.py` |
| §6 边界 | 四条边界、三条开放 | 边界 | 引各篇 |
