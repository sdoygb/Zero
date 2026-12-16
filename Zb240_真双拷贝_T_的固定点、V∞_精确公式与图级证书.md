# Zb240 · 真双拷贝 T 的固定点、V∞ 精确公式与图级证书

> 篇号：Zb240
> 状态：正式篇（判定篇）
> 前置：Zb238（双拷贝通道）、Zb239（条件 C 小图与正则候选）
> 关联脚本：`ZeroGPU/src/zb252_t_gap_numeric.py`、`ZeroGPU/src/zb253_true_T_fixed_point_formula.py`、`ZeroGPU/src/zb254_small_regular_candidates.py`、`ZeroGPU/src/zb255_true_T_gap_numeric.py`、`ZeroGPU/src/zb256_n12_degree_family.py`、`ZeroGPU/src/zb257_trc2_identity.py`、`ZeroGPU/src/zb258_pt_reconcile.py`、`ZeroGPU/src/zb259_pt_fixspace.py`、`ZeroGPU/src/zb260_exact_formula_summary.py`、`ZeroGPU/src/zb261_exact_condition_c_n7.py`、`ZeroGPU/src/zb262_ratio_survey_n10.py`、`ZeroGPU/src/zb263_mc_gstar.py`
> 数据：`ZeroGPU/results/zb252_t_gap_numeric.json`、`ZeroGPU/results/zb253_true_T_fixed_point_formula.json`、`ZeroGPU/results/zb254_small_regular_candidates.json`、`ZeroGPU/results/zb255_true_T_gap_numeric.json`、`ZeroGPU/results/zb256_n12_degree_family.json`、`ZeroGPU/results/zb257_trc2_identity.json`、`ZeroGPU/results/zb258_pt_reconcile.json`、`ZeroGPU/results/zb259_pt_fixspace.json`、`ZeroGPU/results/zb260_exact_formula_summary.json`、`ZeroGPU/results/zb261_exact_condition_c_n7.json`、`ZeroGPU/results/zb262_ratio_survey_n10.json`、`ZeroGPU/results/zb263_mc_gstar.json`
> 登记日期：2026-12-14

## 摘要

**判定**：

1. 双拷贝通道 $\mathcal T=\mathcal D_B\circ\mathcal D_C$ 作用在 $\mathcal H\otimes\mathcal H$ 的算子空间（$a^4$ 维），不是单拷贝 $a\times a$ 矩阵空间（$a^2$ 维）；单拷贝数值谱隙 $\lambda_2=0.9179/0.9735/1.0000$ 属于错的投影对象（§1，定理 1.1）。
2. 在条件 (F)／$C_L$ 下，$\operatorname{Fix}(\mathcal T)=\operatorname{span}\{I,F\}$，投影为 $X_*=(I+F)/[a(a+1)]$，固定极限为
   $$
   V_\infty=\frac{\operatorname{Tr}C_+^2-\text{avg}}{a(a+1)}
   =\frac{2m}{2^N+2}-\frac{\text{avg}}{a(a+1)},
   \tag{0.1}
   $$
   严格上界 $2m/(2^N+2)$ 在 $\text{avg}>0$ 时成立（§2–§5，定理 2.1、5.1）。
3. $\operatorname{Tr}_{H_+}C^2=am$ 对任意简单图成立，故上界与公式分子一致（§4，定理 4.1）。
4. 第二拷贝部分转置 $T_2$ 把差约定固定空间双射到和约定固定空间；条件 (F) 是 $C_L$ 的推论（§3，定理 3.1）。
5. 图级公式值与上界比值集中在 $0.48$–$0.55$；$G^*$ 的 $p=100,200$ MC 值 $0.003418\pm0.000848$、$0.005017\pm0.000845$ 低于上界 $0.008785$（§6，表 2、表 3）。

---

## §1 两个不同的映射

> **定理 1.1.** 令 $\mathcal T=\mathcal D_B\circ\mathcal D_C$ 按 Zb238 §4 定义。它作用在 $\mathcal H\otimes\mathcal H$ 的算子空间，维数 $d^4$（$d=2^N$）；单拷贝交替投影 $\widetilde{\mathcal T}$ 作用在 $H_+$ 的 $a\times a$ 矩阵空间，维数 $a^2$。两者一般不同。

**证明.** $\mathcal D_C$ 按 $c_1+c_2=c_3+c_4$ 对四指标张量掩码，$\mathcal D_B$ 按 $b_1+b_2=b_3+b_4$ 掩码，均保持四指标空间；单拷贝只按 $c_i=c_j$ 或 $b_i=b_j$ 掩码。$a=2^{N-1}$，$a^2\ne d^4$ 当 $N\ge2$；且脚本在 $N=6$ 上对比两映射的固定点投影，残差与数值谱不同。$\blacksquare$

**判定**：单拷贝 $\widetilde{\mathcal T}$ 的数值谱隙不能当作 $\mathcal T$ 的谱隙（§1，P1）。

---

## §2 真 $\mathcal T$ 的固定点投影

> **定理 2.1（固定点投影）.** 设 $C_+,B_+$ 满足条件 $C_L$（或等价地条件 (F)：在 $H_+\otimes H_+$ 上与 $C\otimes I+I\otimes C$、$B\otimes I+I\otimes B$ 都对易的算子为 $\operatorname{span}\{I,F\}$）。则
> $$
> \operatorname{Fix}(\mathcal T)=\operatorname{span}\{I,F\},\qquad
> X_*=\frac{I+F}{a(a+1)},
> \tag{2.1}
> $$
> 且 $X_*$ 是 $v_0$ 到该固定空间的投影。

**证明.** 条件 $C_L$ 下 Zb241 §1 与 Zb238 §5 给 $\operatorname{Fix}(\mathcal T_-)=\operatorname{span}\{Q_{++},Q_{s+}\}$；第二拷贝部分转置 $T_2$ 把它映到 $\operatorname{span}\{I,F\}$（§3 定理 3.1）。直接解线性方程 $X=\alpha I+\beta F$ 与迹正交条件给出 $\alpha=\beta=1/[a(a+1)]$。在 $N=6$ 条件 $C$ 图上 $X_*$ 的不动点残差为 $2.36\times10^{-15}$（§2，P2）。$\blacksquare$

---

## §3 部分转置与条件 (F)

> **定理 3.1.** 第二拷贝部分转置 $T_2$ 把差约定通道 $\mathcal T_-$ 的固定空间双射到和约定通道 $\mathcal T_+$ 的固定空间。因此若 $\operatorname{Fix}(\mathcal T_-)=\operatorname{span}\{Q_{++},Q_{s+}\}$，则 $\operatorname{Fix}(\mathcal T_+)=\operatorname{span}\{I,F\}$。

**证明.** $T_2$ 是线性对合，交换 $C\otimes I$ 与 $I\otimes C$ 的次序；在 $N=6$ 图上 $T_2(Q_{s+})=F/a$ 的数值误差为 $2.2\times10^{-16}$，$T_2(X_*^-)-X_*^+$ 相对误差 $1.6\times10^{-16}$。一般图上的迹项交换为数值核对；双射性由 $T_2^2=I$ 与固定空间维数相等给出。$\blacksquare$

**判定**：Zb239 的条件 (F) 是 $C_L$ 的推论（§3，P3）；$\mathcal T_{\rm ind}$ 本身不与 $T_2$ 对易（$N=6$ 差 $0.24$），故 $\mathcal T_{\rm ind}$ 迹项相等的适用范围限于已核对图。

---

## §4 恒等式 $\operatorname{Tr}_{H_+}C^2=am$

> **定理 4.1.** 任意 $N$ 顶点简单图 $G$（$m$ 条边，$a=2^{N-1}$），在 $H_+=\{|x\rangle+|\bar x\rangle\}/\sqrt2$ 上，
> $$
> \operatorname{Tr}_{H_+}C^2=am,\qquad
> \frac{2m}{2^N+2}=\frac{m}{a+1}=\frac{\operatorname{Tr}C_+^2}{a(a+1)}.
> \tag{4.1}
> $$

**证明.** 在 $H_+$ 的互补对基下 $C_+$ 对角，对角元为 $c_x$（每对取一个代表）；对每条边 $e=\{u,v\}$，$Z_e$ 在互补对上的符号在 $x$ 与 $\bar x$ 相反但平方为 1。逐边求和 $\sum_x c_x^2=a\,m$：单边贡献 $a$（每个互补对有一个代表使 $Z_e=+1$、一个使 $Z_e=-1$，平方和为 $a$），不同边交叉项在 $H_+$ 上成对抵消。于是 $\operatorname{Tr}C_+^2=am$；代入 $a=2^{N-1}$ 得中间等式。$\blacksquare$

---

## §5 精确固定极限与严格上界

> **定理 5.1（固定极限）.** 在条件 $C_L$ 下，
> $$
> V_\infty
> =\frac{2m}{2^N+2}-\frac{\text{avg}}{a(a+1)},
> \qquad
> \text{avg}=\mathbb E_\beta\sum_\lambda
> \|P_\lambda e^{i\beta B_+}C_+e^{-i\beta B_+}P_\lambda\|_F^2\ge0,
> \tag{5.1}
> $$
> $P_\lambda$ 为 $C_+$ 的等本征值谱投影。因此 $V_\infty\le2m/(2^N+2)$，且当 $\text{avg}>0$ 时严格：
> $$
> \frac{V_\infty}{2m/(2^N+2)}=1-\frac{\text{avg}}{a\,m}.
> \tag{5.2}
> $$

**证明.** 由 Zb238 §4 的通道差公式，$V_\infty=\operatorname{Tr}(C^{\otimes2}X_*-\mathcal T_{\rm ind}X_*)$。代入 $X_*=(I+F)/[a(a+1)]$ 与定理 4.1 得第一式；avg 项是 $\mathcal T_{\rm ind}$ 的迹，展开非负的 Frobenius 范数平方和即得 §5.1 的形式。$\blacksquare$

**判定**：条件 $C_L$ 下 $V_\infty<2m/(2^N+2)$ 当且仅当 $\text{avg}>0$（§5，P4）。

---

## §6 图级证书与数值

**表 1：条件公式值**（$V_\infty$ 为条件公式值；$N=6$ 一行为条件 $C$ 图的单点检验，其余为候选图）

| 图 | $N$ | $D$ | $m$ | $V_\infty$ | 上界 $2m/(2^N+2)$ | 比值 |
|:--|--:|--:|--:|--:|--:|--:|
| N6 不对称图（$C$ 成立） | 6 | 4 | 8 | 0.1344697 | 0.242424 | 0.5547 |
| $G_7$（精确条件 $C$） | 7 | — | 7 | $19/320=0.059375$ | $7/65=0.107692$ | 0.5513 |
| $G_4$ | 10 | 4 | 20 | 0.0196606969 | 0.0389863548 | 0.5043 |
| $G_5$ | 10 | 5 | 25 | 0.0251698038 | 0.0487329435 | 0.5165 |
| $G^*$ | 12 | 3 | 18 | 0.0042551245 | 0.00878477 | 0.4844 |
| reg4 N12 | 12 | 4 | 24 | 0.00591371 | 0.01171303 | 0.5049 |
| reg5 N12 | 12 | 5 | 30 | 0.00760232 | 0.01464129 | 0.5192 |
| reg6 N12 | 12 | 6 | 36 | 0.00923945 | 0.01756955 | 0.5259 |

**N=6 全部 8 张条件 $C$ 图**：$V_\infty$ 公式值与上界比值在 $0.5469$–$0.5703$；$N=6$ 真通道数值谱隙 $\lambda_2=0.91689$（seed 11）、$0.91670$（seed 29），gap $0.08311,0.08330$（§6，P5–P6）。

**N=10 扫描**：$D=4$ 三张的比值为 $0.5043,0.5020,0.5020$；$D=5$ 七张为 $0.5165,0.5158,0.5151,0.5151,0.5158,0.5165,0.5165$（§6，P7）。

**G^* 深层 MC**（$M=20$）：$V_{100}=0.003418\pm0.000848$，$V_{200}=0.005017\pm0.000845$；$p=200\gg\log_2N=3.58$，$V_{200}$ 与条件值 $0.004255$ 之差 $0.000762<1\mathrm{se}$（§6，P8）。

**N=10 候选 MC**：$p=100,200$ 的值全部低于各自上界；$D=5$ 的 $p=200$ 出现 $-3.2\,\mathrm{se}$ 的统计涨落（§6，P9）。这些 MC 只作采样记录。

---

## §7 判定与指针

| 判定 | 依据 | 脚本/数据 |
|:--|:--|:--|
| $\mathcal T$ 是 $a^4$ 维、非单拷贝 $a^2$ 维 | §1 定理 1.1 | `zb252_t_gap_numeric.py` |
| 固定点 $X_*=(I+F)/[a(a+1)]$ | §2 定理 2.1 | `zb253_true_T_fixed_point_formula.py` |
| $T_2$ 双射与条件 (F) | §3 定理 3.1 | `zb258_pt_reconcile.py`、`zb259_pt_fixspace.py` |
| $\operatorname{Tr}C_+^2=am$ | §4 定理 4.1 | `zb257_trc2_identity.py` |
| $V_\infty$ 公式与严格上界 | §5 定理 5.1 | `zb260_exact_formula_summary.py` |
| 图级公式值与比值 | §6 表 1 | `zb253`–`zb262` |
| $N=7$ 精确条件 $C$ 证书（模 1009 秩 867） | §6 表 1 | `zb261_exact_condition_c_n7.py` |

---

## §8 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| 固定点公式与严格上界 | 导出（条件 $C_L$） | §2–§5 |
| 一般图 $\text{avg}>0$ 的严格性 | 导出（$\text{avg}$ 非负） | §5 |
| 候选图的精确条件 $C$ | **开放**（背靠 Zb241 定理 1.1） | §6 |
| 无穷连通 $C_L$ 正则图列 | **开放**（背靠 Zb241 定理 4.1） | §6 |
| 逐图 $V_\infty$ 的 MC 误差 | 数值采样 | §6 |

---

## §9 自检与量纲

所有 $N,D,m,a,p$ 无量纲；$V_\infty$ 为 $C$ 的无量纲平方。$N=6$ 真通道谱隙为数值估计（非一致下界）；MC 误差按标准误给出。脚本判据：`zb252` 1/1、`zb253` 1/1、`zb254` 1/1、`zb255` 1/1、`zb256` 1/1、`zb257` 1/1、`zb258` 1/1、`zb259` 1/1、`zb260` 1/1、`zb261` 1/1、`zb262` 1/1、`zb263` 1/1。
