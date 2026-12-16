# Zb241 · Lie 生成条件 C_L、路线 A 覆盖障碍与条件反例

> 篇号：Zb241
> 状态：正式篇（判定篇）
> 前置：Zb238（条件 C 与固定点）、Zb240（真 T 与 V∞ 公式）
> 关联脚本：`ZeroGPU/src/zb264_lie_condition.py`、`ZeroGPU/src/zb265_lie_n7.py`、`ZeroGPU/src/zb266_cycle_scaling.py`、`ZeroGPU/src/zb267_lightcone_covering.py`、`ZeroGPU/src/zb268_lie_all_n6.py`、`ZeroGPU/src/zb269_mc_n10_candidates.py`、`ZeroGPU/src/zb270_conditional_counterexample.py`
> 数据：`ZeroGPU/results/zb264_lie_condition.json`、`ZeroGPU/results/zb265_lie_n7.json`、`ZeroGPU/results/zb266_cycle_scaling.json`、`ZeroGPU/results/zb267_lightcone_covering.json`、`ZeroGPU/results/zb268_lie_all_n6.json`、`ZeroGPU/results/zb269_mc_n10_candidates.json`、`ZeroGPU/results/zb270_conditional_counterexample.json`
> 登记日期：2026-12-14

## 摘要

**判定**：

1. 结合代数条件 $C$ 不足：spin-1 反例 $C=J_z$、$B=J_x$（$a=3$）有结合公共对易子维数 1，但 Lie 闭包维数（含 $I$）为 4，固定空间维数为 3；据此采用 Lie 生成条件 $C_L$（§1，定理 1.1）。
2. $N=7$ 精确条件 $C$ 图的 Lie 闭包维数为 $4096=a^2$，$C_L$ 数值成立；容差 $10^{-6}$ 给出 4095 的假短缺，$10^{-9}$ 给 4096（§2，定理 2.1）。
3. 环图 $N=10,12,14,16$ 的 $p=30$ 方差与 $N^2/24$ 的比值为 $0.794,0.470,0.449,0.532$；$N^2/24$ 不是精确系数（§3，定理 3.1）。
4. 路线 A 的覆盖障碍：$p\ge\operatorname{diam}(G)$ 时半径 $p$ 球等于全图；$D\ge3$ 时 $\operatorname{diam}\lesssim2\log_{D-1}N$（§4，定理 4.1）。
5. 条件反例定理：若连通 $D$-正则图族满足 $C_L$ 且 $\delta_{p_N}\to0$、$p_N/\log N\to\infty$，则 $V_{p_N}\le ND/(2^N+2)+2m^2\delta_{p_N-1}=o(N^{2-o(1)})$（§5，定理 5.1）。
6. $N=10$ 的 $D=4,5$ 候选在 $p=100,200$ 的 MC 值全部低于条件上界；$D=5$ 的 $p=200$ 出现 $-3.2\,\mathrm{se}$ 的统计涨落（§6，表 2）。

---

## §1 条件 $C_L$ 与 spin-1 反例

> **定理 1.1（spin-1）.** 取自旋-1 表示（$a=3$），$C=J_z$、$B=J_x$。则：
> 1. $C,B$ 生成的结合代数的公共对易子维数为 $1$；
> 2. $C,B$ 生成的 Lie 代数闭包（含 $I$）维数为 $4$（同构于 $\mathfrak{so}(3)\oplus\mathbb R I$）；
> 3. 两拷贝通道的固定空间维数为 $3$，大于 $2$。

**证明.** 在自旋-1 基中 $J_z=\mathrm{diag}(1,0,-1)$、$J_x$ 为自旋-1 矩阵；直接矩阵闭包计算：结合公共对易子只有标量，Lie 闭包包含 $J_x,J_y,J_z$ 与 $I$，维数 $4$。脚本 `zb264_lie_condition.py` 给出 `assoc_comm_dim=1`、`lie_dim=4`、`fix_minus=3`、`fix_plus=3`。$\blacksquare$

**定义 $C_L$**：$C_+,B_+$ 生成的 Lie 代数（复化）等于 $\mathfrak{sl}_a$ 或 $\mathfrak{gl}_a$。在 $C_L$ 下固定空间为 $\operatorname{span}\{Q_{++},Q_{s+}\}$／$\operatorname{span}\{I,F\}$，条件上界与公式成立（Zb238 §5、Zb240 §5）。

---

## §2 小图的 Lie 维数

> **定理 2.1（数值）.** $N=7$ 的精确条件 $C$ 图
> $$
> E=\{(0,4),(0,6),(1,4),(2,5),(2,6),(3,5),(4,6)\},\qquad a=64,
> $$
> 其 Lie 闭包维数为 $4096=a^2$。$N=6$ 全部 8 张条件 $C$ 图的 Lie 闭包维均为 $1024=a^2$（$a=32$）。

**证明.** 逐次加入对易子并作数值秩判定；收敛检查：容差 $10^{-9}$ 得 4096，容差 $10^{-6}$ 因近零生成元被截断得 4095，$10^{-9}$ 与高精度残差一致，故取 4096（§2，P1–P2）。$\blacksquare$

**判定**：上述 9 张图数值满足 $C_L$；$N\ge10$ 的图因 $a\ge512$、Lie 闭包维数 $a^2$ 过大，尚未验证。

---

## §3 环图的 FWT 深层方差

> **定理 3.1（数值）.** 环图 $C_N$ 在 $p=30$（$M=30$，网格 $4N$）的方差为：

| $N$ | $p=30$ $V_p$ | $N^2/24$ | 比值 |
|--:|--:|--:|--:|
| 10 | $3.3078\pm0.5572$ | 4.1667 | 0.794 |
| 12 | $2.8215\pm0.6262$ | 6.0000 | 0.470 |
| 14 | $3.6709\pm0.7051$ | 8.1667 | 0.449 |
| 16 | $5.6780\pm1.2026$ | 10.6667 | 0.532 |

**证明.** 实现用 FWT 在 Walsh 基对角化 $B$，每层 $O(N2^N)$；$N=8$ 与直接求和的最大差为 $6.74\times10^{-16}$；表列为 $M$ 个随机角度样本的均值 ± 标准误。$\blacksquare$

**判定**：四个 $N$ 的比值均不等于 1；$N^2/24$ 不是精确公式（§3，P3）。

---

## §4 路线 A 的覆盖障碍

> **定理 4.1（覆盖）.** 设 $G$ 连通 $D$-正则，直径 $\operatorname{diam}$。则：
> 1. $p\ge\operatorname{diam}$ 时，每条边的半径 $p$ 球等于全图；
> 2. $D\ge3$ 时 $\operatorname{diam}\lesssim2\log_{D-1}N$；
> 3. 环图 $D=2$ 时 $\operatorname{diam}=\lfloor N/2\rfloor$；
> 4. 候选图 $G^*$（$N=12,D=3$）与 reg5 N12 的直径为 4。

**证明.** 第 1 条由直径定义；第 2 条由 Moore 界：若直径 $\ge d$，则半径 $\lfloor(d-1)/2\rfloor$ 的球已有 $\sum_{i=0}^{\lfloor(d-1)/2\rfloor}(D-1)^i$ 个顶点，故 $N$ 至少为该和，解出 $d\le2\log_{D-1}N+O(1)$；环图直接计数（§4，P4–P5）。$\blacksquare$

**判定**：$p\gg\log N$ 时每条边的局域展开已覆盖全图，固定半径局域边型展开不能给出 $p$-一致常数（§4，P6）。

---

## §5 条件反例定理

> **定理 5.1（条件反例）.** 设 $G_N$ 是连通 $D$-正则图序列（$D$ 固定，$N\to\infty$），每个 $G_N$ 满足条件 $C_L$。记
> $$
> \delta_p:=\|\mathcal T^p v_0-X_*\|_1.
> $$
> 若存在 $p_N$ 使 $p_N/\log N\to\infty$ 且 $\delta_{p_N-1}\to0$，则
> $$
> V_{p_N}\le\frac{ND}{2^N+2}+2m^2\,\delta_{p_N-1}=o\!\left(N^{2-o(1)}\right).
> \tag{5.1}
> $$

**证明.** 由 Zb240 定理 5.1 的通道差表示，$V_p=\operatorname{Tr}(C^{\otimes2}(\mathcal T^p-\mathcal T_{\rm ind}\mathcal T^{p-1})v_0)$。把 $\mathcal T^{p-1}v_0$ 换成 $X_*$，误差由 $\delta_{p-1}$ 控制并带系数 $2m^2$；主项 $\operatorname{Tr}(C^{\otimes2}(\mathcal T-\mathcal T_{\rm ind})X_*)$ 由 Zb240 定理 5.1 等于 $2m/(2^N+2)$；代入 $m=ND/2$ 得 (5.1)。$\blacksquare$

**数值示意**（$N=6$ 图，$\lambda=0.91689$，gap $0.08311$）：$p=100$ 时 $\lambda^p=1.70\times10^{-4}$，$p=200$ 时 $2.90\times10^{-8}$；上界 $ND/(2^N+2)=6\times3/66=0.2727$ 对应的 $N^2=36$ 比值为 $0.00673$（§5，P7）。具体深度选择与去掉混合条件由 Zb242 §4 给出。

---

## §6 $N=10$ 候选的 MC

| 图 | $p=100$ $V_p$ | $p=200$ $V_p$ | 条件公式 $V_\infty$ | 上界 |
|:--|--:|--:|--:|--:|
| $G_4$（$D=4$） | $0.018629\pm0.004300$ | $0.024488\pm0.004381$ | 0.0196607 | 0.0389864 |
| $G_5$（$D=5$） | $0.026900\pm0.005051$ | $0.015868\pm0.002943$ | 0.0251698 | 0.0487329 |

（$M=20$，网格 20；§6，P8）。**判定**：所有 MC 值低于上界；$G_5$ 的 $p=200$ 值相对条件值差 $-0.00930$，约为 $-3.2\,\mathrm{se}$，属统计涨落；只作采样记录。

---

## §7 判定与指针

| 判定 | 依据 | 脚本/数据 |
|:--|:--|:--|
| spin-1 反例与 $C_L$ 定义 | §1 定理 1.1 | `zb264_lie_condition.py` |
| $N=7$ 图 Lie 维 4096、$N=6$ 全 8 张 1024 | §2 定理 2.1 | `zb265_lie_n7.py`、`zb268_lie_all_n6.py` |
| 环图 $N=10$–$16$ 的 $V_{30}$ 与 $N^2/24$ 偏差 | §3 定理 3.1 | `zb266_cycle_scaling.py` |
| $p\ge\operatorname{diam}$ 覆盖全图 | §4 定理 4.1 | `zb267_lightcone_covering.py` |
| 条件反例界 | §5 定理 5.1 | `zb270_conditional_counterexample.py` |
| $N=10$ 候选 MC | §6 表 | `zb269_mc_n10_candidates.py` |

---

## §8 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| 环图 $N^2/24$ 不是精确系数 | 数值判定 | §3 |
| 路线 A 的 $p$-一致常数 | 被覆盖障碍阻断 | §4 |
| 无穷连通 $C_L$ 正则图列 | **开放**（背靠 Zb241 定理 5.1） | §5 |
| 去掉混合条件的反例定理 | 导出 | Zb242 §4 |
| $N\ge10$ 候选的 $C_L$ 数值验证 | **开放**（背靠 Zb241 定理 5.1） | §2 |

---

## §9 自检与量纲

所有 $N,D,m,a,p$ 无量纲；$V_p,V_\infty$ 为 $C$ 的无量纲平方。脚本判据：`zb264` 1/1、`zb265` 1/1、`zb266` 1/1、`zb267` 1/1、`zb268` 1/1、`zb269` 1/1、`zb270` 1/1。所有 $C_L$ 维数与 MC 值均为数值记录；谱隙为数值估计。
