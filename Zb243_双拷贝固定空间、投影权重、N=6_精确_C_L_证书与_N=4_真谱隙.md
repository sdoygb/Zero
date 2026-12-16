# Zb243 · 双拷贝固定空间、投影权重、N=6 精确 C_L 证书与 N=4 真谱隙

> 篇号：Zb243
> 状态：正式篇（推导·判定·核查汇编）
> 前置：Zb238、Zb240、Zb241、Zb242（按节引用）
> 关联脚本：`ZeroGPU/src/zb243_rep_classification.py`、`ZeroGPU/src/zb244_projection_weights.py`、`ZeroGPU/src/zb245_exact_cl_n6.py`、`ZeroGPU/src/zb246_true_gap_n4.py`
> 数据：`ZeroGPU/results/zb243_rep_classification.json`、`ZeroGPU/results/zb244_projection_weights.json`、`ZeroGPU/results/zb245_exact_cl_n6.json`、`ZeroGPU/results/zb246_true_gap_n4.json`
> 登记日期：2026-12-14

## 摘要

**判定**：

1. 双拷贝固定空间可写成对角 Lie 作用 $\operatorname{Fix}(\mathcal T)=\rho_2(U(\mathfrak g))'$，其维数由张量平方重数给出 $\dim\operatorname{Fix}(\mathcal T)=\sum_\nu(\dim W_\nu)^2$（§1）；固定空间维数相同不决定 $V_\infty$：$N=6$ 全部 8 张条件 $C$ 图均有 $\dim\operatorname{Fix}(\mathcal T)=2$，$V_\infty$ 却在 $0.103693$ 到 $0.149148$ 间变化，spin-1 例中初态权重把 $V_\infty$ 从 $1/6$ 改到 $4/27$（§2）；$N=6$ 全部 8 张条件 $C$ 图在模 $1009$ 下给出精确秩证书 $\operatorname{Lie}(C_+,B_+)=\mathfrak{sl}_{32}$（§3）；$N=4$ 全部 6 张连通图的真双拷贝通道谱隙均大于 $0$、且与单拷贝投影谱隙相差 $>0.06$（最大 $0.3125$，$K_4$），单拷贝投影谱隙不可替代真双拷贝谱隙（§4）。

---

## 收录 1 · 双拷贝固定空间的表示论分类：Lie 分解与张量平方重数

### 摘要

**判定**：

1. 设 $V=H_+$（$\dim V=a$），$\mathfrak g=\operatorname{Lie}(C_+,B_+)$（复化），$H_C=C_+\otimes I+I\otimes C_+$、$H_B=B_+\otimes I+I\otimes B_+$。双拷贝通道 $\mathcal T=\mathcal D_B\circ\mathcal D_C$ 的固定空间为
   $$
   \operatorname{Fix}(\mathcal T)
   =\{X\in\operatorname{End}(V\otimes V):[X,H_C]=[X,H_B]=0\}
   =\rho_2(U(\mathfrak g))',
   \tag{0.1}
   $$
   即对角 $\mathfrak g$-作用在 $V\otimes V$ 上的对易子（§1，定理 1.1）。
2. 将 $V$ 分解为不可约 $\mathfrak g$-模 $V=\bigoplus_\lambda V_\lambda\otimes M_\lambda$，并把张量平方分解为
   $$
   V\otimes V\cong\bigoplus_\nu V_\nu\otimes W_\nu,\qquad
   W_\nu=\bigoplus_{\lambda,\mu}N_{\lambda\mu}^\nu\otimes M_\lambda\otimes M_\mu,
   \tag{0.2}
   $$
   则
   $$
   \operatorname{Fix}(\mathcal T)\cong\bigoplus_\nu\operatorname{End}(W_\nu),\qquad
   \dim\operatorname{Fix}(\mathcal T)=\sum_\nu(\dim W_\nu)^2
   =\int_G|\chi_V(g)|^4\,dg.
   \tag{0.3}
   $$
   （§2，定理 2.1。）
3. 条件 $C_L$（$\mathfrak g=\mathfrak{sl}_a$ 或 $\mathfrak{gl}_a$）下 $V$ 为标准不可约模，$V\otimes V=\operatorname{Sym}^2V\oplus\Lambda^2V$，故 $\dim\operatorname{Fix}(\mathcal T)=2$，固定空间为 $\operatorname{span}\{I,F\}$（§3，推论 3.1）。
4. spin-1 例子（$\mathfrak g=\mathfrak{sl}_2$，$V=V_2$）的 $V_2\otimes V_2=V_4\oplus V_2\oplus V_0$ 给 $\dim\operatorname{Fix}(\mathcal T)=3$，与 Zb241 定理 1.1 的数值 3 一致（§3，推论 3.2）。
5. 数值检验：五个抽象表示论例子的直接固定空间维数与公式预测全部一致（$3,2,32,14,19$）；$N=4$ 的四个图的直接维数为 $K_4:295$、$C_4:356$、$P_4:21$、$K_4-e:55$（§4）。

---

### §1 固定空间的对易子刻画

记 $V=H_+$（$a=2^{N-1}$），$C=C_+$、$B=B_+$，$H_C=C\otimes I+I\otimes C$、$H_B=B\otimes I+I\otimes B$ 为 $V\otimes V$ 上的算子。

> **定理 1.1（对易子刻画）.** 双拷贝通道 $\mathcal T=\mathcal D_B\circ\mathcal D_C$ 的固定空间满足 (0.1)。其中 $\rho_2$ 是 $\mathfrak g$ 在 $V\otimes V$ 上的对角作用 $X\mapsto X\otimes I+I\otimes X$。

**证明.** $\mathcal D_C$ 是 $V\otimes V$ 算子空间上按 $H_C$ 本征值块的对角化（pinching）正交投影，固定空间为 $\{X:[X,H_C]=0\}$；$\mathcal D_B$ 类似。对两个正交投影 $P,Q$，$PQX=X$ 蕴含 $\|X\|=\|PQX\|\le\|QX\|\le\|X\|$，故 $QX=X$ 且 $PX=X$；于是 $\operatorname{Fix}(\mathcal T)=\operatorname{Fix}(\mathcal D_C)\cap\operatorname{Fix}(\mathcal D_B)$。$C,B$ 生成 $\mathfrak g$ 为 Lie 代数，故 $C\otimes I+I\otimes C$ 与 $B\otimes I+I\otimes B$ 生成的对角结合代数正是 $\rho_2(U(\mathfrak g))$，其公共对易子为 $\rho_2(U(\mathfrak g))'$。$\blacksquare$

**判定**：$\operatorname{Fix}(\mathcal T)$ 只由 $V$ 作为 $\mathfrak g$-模的结构决定，不由 $C,B$ 的具体矩阵元决定（§1，定理 1.1）。

---

### §2 完全可约性与重数公式

> **引理 2.1（完全可约）.** 令 $\mathfrak g_{\mathbb R}$ 为 $iC,iB$ 在 $\mathfrak{gl}(V)$ 中生成的实 Lie 代数。则 $\mathfrak g_{\mathbb R}$ 的每个元素都是斜厄米矩阵，故它是紧 Lie 代数；$V$ 作为 $\mathfrak g$-模完全可约。

**证明.** $iC,iB$ 是斜厄米矩阵；斜厄米矩阵的换位子仍是斜厄米的（$(AB-BA)^\dagger=BA-AB=-(AB-BA)$），故 $\mathfrak g_{\mathbb R}$ 中每个元素斜厄米。实斜厄米矩阵生成的 Lie 代数是紧 Lie 代数，其复化为约化 Lie 代数；有限维复表示在约化 Lie 代数下完全可约（Weyl 完全可约定理）。$\blacksquare$

于是可写
$$
V=\bigoplus_\lambda V_\lambda\otimes M_\lambda,
\tag{2.1}
$$
其中 $V_\lambda$ 为互不同构的不可约 $\mathfrak g$-模，$M_\lambda$ 为多重空间。

> **定理 2.1（重数公式）.** 设 (2.1) 成立，并令 $V_\lambda\otimes V_\mu\cong\bigoplus_\nu N_{\lambda\mu}^\nu V_\nu$。则
> $$
> V\otimes V\cong\bigoplus_\nu V_\nu\otimes W_\nu,\qquad
> W_\nu=\bigoplus_{\lambda,\mu}N_{\lambda\mu}^\nu\otimes M_\lambda\otimes M_\mu,
> \tag{2.2}
> $$
> 且
> $$
> \operatorname{Fix}(\mathcal T)\cong\bigoplus_\nu\operatorname{End}(W_\nu),\qquad
> \dim\operatorname{Fix}(\mathcal T)=\sum_\nu(\dim W_\nu)^2.
> \tag{2.3}
> $$
> 等价地，对紧群 $G$（Lie 代数 $\mathfrak g_{\mathbb R}$）的 $V$ 特征标 $\chi_V$，
> $$
> \dim\operatorname{Fix}(\mathcal T)
> =\langle\chi_V^{\otimes2},\chi_V^{\otimes2}\rangle_G
> =\int_G|\chi_V(g)|^4\,dg.
> \tag{2.4}
> $$

**证明.** 对角作用 $\rho_2$ 是 $\mathfrak g$ 在张量积 $V\otimes V$ 上的表示；把 (2.1) 代入并按 Clebsch–Gordan 分解 $V_\lambda\otimes V_\mu$ 得 (2.2)。由定理 1.1，$\operatorname{Fix}(\mathcal T)$ 是 $\rho_2(U(\mathfrak g))$ 的对易子；在每个等型分量 $V_\nu\otimes W_\nu$ 上，$\mathfrak g$ 只作用在 $V_\nu$，故由 Schur 引理对易子为 $I_{V_\nu}\otimes\operatorname{End}(W_\nu)$，直和即 (2.3)。特征标内积式：对有限维酉表示 $W$，$\dim\operatorname{End}_G(W)=\langle\chi_W,\chi_W\rangle_G$；取 $W=V\otimes V$，$\chi_W(g)=\chi_V(g)^2$，代入得 (2.4)。$\blacksquare$

**极限的形式**：设 $v_0=\rho_0^{\otimes2}$，$\mathcal T^p v_0\to X_*$ 为 $v_0$ 到 $\operatorname{Fix}(\mathcal T)$ 的正交投影；在分解 (2.2) 下
$$
X_*=\bigoplus_\nu I_{V_\nu}\otimes\rho_\nu,\qquad \rho_\nu\in\operatorname{End}(W_\nu),
\tag{2.5}
$$
其中 $\rho_\nu$ 由 $v_0$ 与 $\mathfrak g$-模结构共同确定。$V_\infty=\operatorname{Tr}[C^{\otimes2}(X_*-\mathcal T_{\rm ind}X_*)]$ 依赖 $\rho_\nu$ 的权重，不只依赖 $\dim\operatorname{Fix}(\mathcal T)$。

---

### §3 两个已知特例与一个可约例子

> **推论 3.1（条件 $C_L$）.** 若 $\mathfrak g=\mathfrak{sl}_a$ 或 $\mathfrak{gl}_a$，则 $V$ 是标准不可约模，$V\otimes V=\operatorname{Sym}^2V\oplus\Lambda^2V$，两分量互不同构；于是
> $$
> \dim\operatorname{Fix}(\mathcal T)=2,\qquad
> \operatorname{Fix}(\mathcal T)=\operatorname{span}\{I,F\}.
> \tag{3.1}
> $$

**证明.** 对 $a\ge2$，$\operatorname{Sym}^2V$ 与 $\Lambda^2V$ 是标准模张量平方的两个不可约分量（$a=2$ 时维数 $3$ 与 $1$）。由定理 2.1，每个分量的多重空间维数 $1$，故 $\dim\operatorname{Fix}=1^2+1^2=2$。$I$ 与交换算子 $F$ 都是对易子且线性无关，故它们张成该二维空间。$\blacksquare$

**判定**：Zb240 定理 2.1 的固定空间 $\operatorname{span}\{I,F\}$ 是推论 3.1 的特例（§3，P1）。

> **推论 3.2（spin-1）.** 取 $\mathfrak g=\mathfrak{sl}_2$、$V=V_2$（自旋-1，维数 3），则 $V_2\otimes V_2=V_4\oplus V_2\oplus V_0$，故
> $$
> \dim\operatorname{Fix}(\mathcal T)=3.
> \tag{3.2}
> $$

**证明.** $\mathfrak{sl}_2$ 的 Clebsch–Gordan 分解 $V_2\otimes V_2=V_4\oplus V_2\oplus V_0$ 中每个不可约分量重数为 $1$，由定理 2.1 得 $\dim\operatorname{Fix}=1+1+1=3$。与 Zb241 定理 1.1 的 $C=J_z,B=J_x$ 的数值固定维数 $3$ 一致。$\blacksquare$

**可约例子**：若 $\mathfrak g=\mathfrak{gl}_3$、$V=W\oplus W$（$W$ 为标准 3 维模的两份拷贝），则 $V\otimes V$ 中 $\operatorname{Sym}^2W$ 与 $\Lambda^2W$ 各出现于多重空间 $\mathbb C^2\otimes\mathbb C^2$（维数 4），故
$$
\dim\operatorname{Fix}(\mathcal T)=4^2+4^2=32.
\tag{3.3}
$$
若 $\mathfrak g=\mathfrak{sl}_2$、$V=V_2\oplus V_0$，则 $V\otimes V$ 中 $V_4$ 重数 $1$、$V_2$ 重数 $3$、$V_0$ 重数 $2$，故
$$
\dim\operatorname{Fix}(\mathcal T)=1^2+3^2+2^2=14.
\tag{3.4}
$$

---

### §4 数值检验

脚本 `zb243_rep_classification.py` 在 $Z=H_C+tH_B$ 的本征块内直接解线性方程 $[H_C,X]=[H_B,X]=0$，得到固定空间维数；对每个例子取三个 $t=0.731,1.123,0.377$，结果一致。

**表 1：抽象表示论例子**（直接维数 vs 公式预测）

| 例子 | $V$ 与 $\mathfrak g$ | 预测 | 直接维数（三个 $t$） |
|:--|:--|--:|:--|
| spin1 | $V_2$，$\mathfrak{sl}_2$ | 3 | $3,3,3$ |
| gl3 标准模 | $W$，$\mathfrak{gl}_3$ | 2 | $2,2,2$ |
| 两份标准模 | $W\oplus W$，$\mathfrak{gl}_3$ | 32 | $32,32,32$ |
| spin1 ⊕ 平凡 | $V_2\oplus V_0$，$\mathfrak{sl}_2$ | 14 | $14,14,14$ |
| $u(1)$ 权 $0,1,2$ | 三个 1 维权空间 | 19 | $19,19,19$ |

**表 2：$N=4$ 图的直接固定空间维数**（$a=8$，数值记录；三个 $t$ 一致）

| 图 | $N$ | $a$ | $\dim\operatorname{Fix}(\mathcal T)$ |
|:--|--:|--:|--:|
| $K_4$ | 4 | 8 | 295 |
| $C_4$ | 4 | 8 | 356 |
| $P_4$ | 4 | 8 | 21 |
| $K_4-e$ | 4 | 8 | 55 |

**$N=6$ 不对称图**（Zb241 的精确条件 $C$ 图）：脚本验证 $I$ 与 $F$ 都在 $\operatorname{Fix}(\mathcal T)$ 中（残差 $0$）；结合该图 Lie 闭包维数 $1024=a^2$（Zb241 定理 2.1），推论 3.1 给出 $\dim\operatorname{Fix}(\mathcal T)=2$（§4，P2）。

**判定**：表 1 的五个公式预测与直接维数全部一致（§4，P1–P5）；表 2 显示固定空间维数在对称图之间也不单调（$C_4$ 的 $356$ 大于 $K_4$ 的 $295$），固定空间由张量平方的重数结构而非单纯的对称群大小决定（§4，P6）。

---

### §5 判定与指针

| 判定 | 依据 | 脚本/数据 |
|:--|:--|:--|
| $\operatorname{Fix}(\mathcal T)=\rho_2(U(\mathfrak g))'$ | §1 定理 1.1 | `zb243_rep_classification.py` |
| 完全可约与重数公式 (2.2)–(2.4) | §2 引理 2.1、定理 2.1 | — |
| $C_L$ 下 $\dim\operatorname{Fix}=2$、$\operatorname{span}\{I,F\}$ | §3 推论 3.1 | `zb243_rep_classification.py` |
| spin-1 的维数 $3$ | §3 推论 3.2 | `zb243_rep_classification.py` |
| 可约例子 $32,14,19$ | §3、§4 表 1 | `zb243_rep_classification.py` |
| $N=4$ 图的直接维数 $295,356,21,55$ | §4 表 2 | `zb243_rep_classification.py` |
| $N=6$ 不对称图的 $I,F$ 固定 | §4 | `zb243_rep_classification.py` |

---

### §6 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| 一般 $\mathfrak g$ 的固定空间重数公式 | 导出（§2 定理 2.1） | 定理 1.1、2.1 |
| 条件 $C_L$ 与 spin-1 的固定维数 | 导出（推论 3.1、3.2） | §3 |
| $N\le4$ 图的直接固定维数 | 数值（块线性系统，三个 $t$ 一致） | §4 表 2 |
| $N=6$ 不对称图的固定维数 | 数值 + $C_L$（Lie 维数 1024，Zb241 定理 2.1） | §4 |
| 图族的 $\mathfrak g$-分解与重数 | **开放**（背靠 Zb241 定理 5.1） | §5 |
| 无限连通 $C_L$ 正则图列 | **开放**（背靠 Zb241 定理 5.1） | §5 |
| 二维环面 $n\ge5$、$p\to\infty$ 标度 | **开放**（背靠 Zb241 定理 5.1） | §5 |
| $\tau_N$ 的 $N$-增长（混合速度） | **开放**（背靠 Zb242 定理 5.1） | §5 |

---

### §7 自检与量纲

所有 $N,a,\dim V_\lambda,\dim M_\lambda$ 为无量纲整数；$\dim\operatorname{Fix}(\mathcal T)$ 为无量纲整数；$\chi_V$ 为无量纲特征标。$N=4$ 表为数值线性代数结果，容差 $10^{-7}$（本征块分组）与 $10^{-9}$（秩判定）；三个 $t$ 给出相同维数。脚本判据 11/11 通过。
## 收录 2 · 固定空间维数不决定 V∞：投影权重、独立退相干项与同维数反例

### 摘要

**判定**：

1. 对任意有限图，设 $V=H_+$ 的 $\mathfrak g$-分解为 $V=\bigoplus_\nu V_\nu\otimes W_\nu$；令 $P_\nu$ 为 $V\otimes V$ 上到 $V_\nu\otimes W_\nu$ 的正交投影，$v_0=\rho_0^{\otimes2}$。则固定点 $X_*$ 的投影权重为
   $$
   X_*=\bigoplus_\nu \frac{I_{V_\nu}}{\dim V_\nu}\otimes\rho_\nu,\qquad
   \rho_\nu=\operatorname{Tr}_{V_\nu}(P_\nu v_0 P_\nu),
   \tag{0.1}
   $$
   且
   $$
   V_\infty=\operatorname{Tr}\Bigl[C^{\otimes2}\bigl(X_*-\mathcal T_{\rm ind}X_*\bigr)\Bigr],
   \quad
   \mathcal T_{\rm ind}=\mathcal D_B(\mathcal E_C\otimes\mathcal E_C).
   \tag{0.2}
   $$
   （§1，定理 1.1、1.2。）
2. $\dim\operatorname{Fix}(\mathcal T)$ 相同不推出 $V_\infty$ 相同：$N=6$ 的全部 8 张条件 $C$ 图均有 $\dim\operatorname{Fix}(\mathcal T)=2$（$C_L$），但 $V_\infty$ 从 $0.103693$ 到 $0.149148$，跨度 $0.045455$（§2，表 1）。
3. spin-1 抽象例子（固定 $C=J_z$、$B=J_x$，$\dim\operatorname{Fix}=3$）中，初态 $\rho_0=|0\rangle\langle0|$ 给 $V_\infty=1/6=0.166667$，$\rho_0=|+\rangle\langle+|$ 给 $V_\infty=4/27=0.148148$；同一 Lie 代数、同一固定空间维数，初态投影权重改变 $V_\infty$（§3，表 2）。

---

### §1 固定点的投影权重与 $V_\infty$

> **定理 1.1（投影权重）.** 设 $V=\bigoplus_\nu V_\nu\otimes W_\nu$ 为 $\mathfrak g=\operatorname{Lie}(C_+,B_+)$ 的不可约分解，$v_0=\rho_0^{\otimes2}\in\operatorname{End}(V\otimes V)$。若 $X_*$ 是 $v_0$ 到 $\operatorname{Fix}(\mathcal T)$ 的正交投影，则 (0.1) 成立。

**证明.** 由 Zb243 定理 2.1，$\operatorname{Fix}(\mathcal T)=\bigoplus_\nu I_{V_\nu}\otimes\operatorname{End}(W_\nu)$。对任意 $Y\in\operatorname{End}(W_\nu)$，正交投影条件要求
$$
\operatorname{Tr}\bigl((I_{V_\nu}\otimes Y)^\dagger(X_*-v_0)\bigr)=0.
$$
把 $X_{*,\nu}=\frac{1}{d_\nu}I_{V_\nu}\otimes\rho_\nu$（$d_\nu=\dim V_\nu$）代入，左端第一项为
$$
\frac{1}{d_\nu}\operatorname{Tr}\bigl((I\otimes Y^\dagger)(I\otimes\rho_\nu)\bigr)=\operatorname{Tr}(Y^\dagger\rho_\nu).
$$
第二项用 $P_\nu$ 投影并循环迹：
$$
\operatorname{Tr}\bigl((I\otimes Y^\dagger)v_0\bigr)
=\operatorname{Tr}\bigl((P_\nu\otimes Y^\dagger)P_\nu v_0 P_\nu\bigr)
=\operatorname{Tr}\bigl(Y^\dagger\operatorname{Tr}_{V_\nu}(P_\nu v_0 P_\nu)\bigr).
$$
故 $\rho_\nu=\operatorname{Tr}_{V_\nu}(P_\nu v_0 P_\nu)$。各 $\nu$ 分量互为正交直和，投影相加得 (0.1)。$\blacksquare$

> **定理 1.2（$V_\infty$ 的精确表达）.** 记 $\mathcal E_C$ 为单拷贝 $C$-退相干，$\mathcal D_B$ 为两拷贝 $B$-本征基退相干，$\mathcal T_{\rm ind}=\mathcal D_B(\mathcal E_C\otimes\mathcal E_C)$。若 $\mathcal T^p v_0\to X_*$，则 (0.2) 成立。

**证明.** 由 Zb238 §4 的通道差公式，$V_p=\operatorname{Tr}[C^{\otimes2}(\mathcal T^p-\mathcal T_{\rm ind}\mathcal T^{p-1})v_0]$。取 $p\to\infty$：$\mathcal T^p v_0\to X_*$，且 $\mathcal T_{\rm ind}\mathcal T^{p-1}v_0\to\mathcal T_{\rm ind}X_*$（有限维线性映射连续），得 (0.2)。$\blacksquare$

**判定**：$V_\infty$ 由 $X_*$ 的**权重** $\rho_\nu$ 与独立退相干项 $\mathcal T_{\rm ind}$ 共同决定；$\dim\operatorname{Fix}(\mathcal T)$ 只给出 $I_{V_\nu}\otimes Y$ 的自由度数目，不给出 $\rho_\nu$（§1）。

---

### §2 $N=6$ 的同维数反例

Zb241 定理 2.1 给 $N=6$ 全部 8 张条件 $C$ 图的 Lie 闭包维数为 $1024=a^2$，即满足条件 $C_L$。由 Zb243 推论 3.1，这 8 张图的固定空间维数全部为
$$
\dim\operatorname{Fix}(\mathcal T)=2.
$$
但数据文件 `zb268_lie_all_n6.json` 的 $V_\infty$ 数据如下（$a=32$）：

| 图序号 | 边数 $m$ | $\dim\operatorname{Fix}(\mathcal T)$ | $V_\infty$ | 上界 $2m/(2^N+2)$ |
|--:|--:|--:|--:|--:|
| 1 | 6 | 2 | 0.10369318 | 0.18181818 |
| 2 | 7 | 2 | 0.11837121 | 0.21212121 |
| 3 | 7 | 2 | 0.11837121 | 0.21212121 |
| 4 | 7 | 2 | 0.11837121 | 0.21212121 |
| 5 | 8 | 2 | 0.13446970 | 0.24242424 |
| 6 | 8 | 2 | 0.13304924 | 0.24242424 |
| 7 | 8 | 2 | 0.13304924 | 0.24242424 |
| 8 | 9 | 2 | 0.14914773 | 0.27272727 |

**判定**：固定空间维数全为 2，$V_\infty$ 的跨度仍为
$$
0.149148-0.103693=0.045455>0.04.
$$
差异来自 $\rho_\nu$ 的权重与独立退相干项，不由 $\dim\operatorname{Fix}$ 决定（§2，P1–P2）。

---

### §3 spin-1 的初态权重实验

取 $V=V_2$（$\mathfrak g=\mathfrak{sl}_2$），$C=J_z$、$B=J_x$。Zb243 推论 3.2 给 $\dim\operatorname{Fix}(\mathcal T)=3$，与初态无关。取两个初态 $\rho_0$：

| 初态 | $\dim\operatorname{Fix}$ | $V_\infty$ | 不动点残差 |
|:--|--:|--:|---:|
| $\rho_0=|0\rangle\langle0|$ | 3 | $1/6=0.166667$ | $6.66\times10^{-16}$ |
| $\rho_0=|+\rangle\langle+|$ | 3 | $4/27=0.148148$ | $6.51\times10^{-16}$ |

（$|+\rangle=(1,1,1)/\sqrt3$；脚本直接由 (0.2) 计算，§3，P3–P4。）

**判定**：同一 $C,B$、同一固定空间维数 3，初态投影权重不同则 $V_\infty$ 不同；仅凭 $\dim\operatorname{Fix}(\mathcal T)$ 不能给出 $V_\infty$。

---

### §4 条件 $C_L$ 下的特殊化

若 $V$ 为标准模、$\mathfrak g=\mathfrak{sl}_a$ 或 $\mathfrak{gl}_a$，则 $V\otimes V=\operatorname{Sym}^2V\oplus\Lambda^2V$，固定空间为 $\operatorname{span}\{I,F\}$，投影为 $X_*=(I+F)/[a(a+1)]$（Zb240 定理 2.1、Zb243 推论 3.1）。代入 (0.2) 得
$$
V_\infty=\frac{2m}{2^N+2}-\frac{\text{avg}}{a(a+1)},\qquad
\text{avg}=\mathbb E_\beta\sum_\lambda\|P_\lambda e^{i\beta B_+}C_+e^{-i\beta B_+}P_\lambda\|_F^2,
\tag{4.1}
$$
即 Zb240 定理 5.1。此时 $\dim\operatorname{Fix}=2$ 固定，但 $V_\infty$ 仍随 $m$ 与 avg 变化（§2 表 1 即实例）。

---

### §5 判定与指针

| 判定 | 依据 | 脚本/数据 |
|:--|:--|:--|
| 固定点权重公式 (0.1) | §1 定理 1.1 | — |
| $V_\infty$ 的精确表达 (0.2) | §1 定理 1.2 | `zb244_projection_weights.py` |
| $N=6$ 八图同维数 2、$V_\infty$ 跨度 0.045455 | §2 表 1 | `zb244_projection_weights.py`、`zb268_lie_all_n6.json` |
| spin-1 同维数 3、两个初态 $V_\infty$ 不同 | §3 表 2 | `zb244_projection_weights.py` |
| $C_L$ 特殊化 (4.1) | §4 | Zb240 定理 5.1 |

---

### §6 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| 投影权重公式与 $V_\infty$ 精确表达 | 导出（任意有限图） | §1 |
| 同维数反例（$N=6$ 与 spin-1） | 导出（数值/精确公式） | §2、§3 |
| $N=6$ 图的具体 $\rho_\nu$ 逐项分解 | 数值（由块线性系统） | §2 |
| 一般大图的 $\rho_\nu$ 计算 | **开放**（背靠 Zb241 定理 5.1） | §1 |
| 有限采样、噪声、局部极小、初始化下的成功率 | **开放**（背靠 Zb241 定理 5.1） | §1 |
| 固定 $D$ 的 $p\gg\log N$ 判定 | **开放**（背靠 Zb241 定理 5.1） | §2 |

---

### §7 自检与量纲

所有 $N,a,m$ 为无量纲整数；$V_\infty$、$V_p$ 为 $C$ 的无量纲平方；$\rho_\nu$ 为无量纲算子。spin-1 计算残差 $<10^{-15}$；$N=6$ 数据取 `zb268_lie_all_n6.json` 的精确固定点迭代值（残差 $<10^{-12}$）。脚本判据 4/4 通过。
## 收录 3 · N=6 全部八张条件 C 图的精确模 1009 证书：C_L 从数值维数升级为有理数判定

### 摘要

**判定**：$N=6$ 的全部 8 张连通不对称图（即全部条件 $C$ 图）满足精确条件 $C_L$：

1. 在 $H_+$ 互补对基下，$C_+$ 为整数对角矩阵、$B_+$ 为 0/1 整数矩阵，且
   $$
   \operatorname{Tr}C_+=\operatorname{Tr}B_+=0.
   \tag{0.1}
   $$
2. 在模 $1009$ 下，由 $I,C_+,B_+$ 出发做 Lie 括号闭包，8 张图都逐次找到 $1024=a^2$ 个线性无关矩阵；每张图用固定种子 1、迭代 $1021$ 次完成（脚本 `zb245_exact_cl_n6.py`，§2 表 1）。
3. 每条候选矩阵都是已确认元素的 Lie 括号（线性组合仍在张成空间内），所以是 $\operatorname{Lie}(C_+,B_+)+$ $\mathbb C I$ 中的元素；模 $p$ 的 $1024$ 个线性无关元素在 $\mathbb Q$ 上也线性无关。于是
   $$
   \dim_{\mathbb C}\bigl(\operatorname{Lie}(C_+,B_+)+\mathbb C I\bigr)=a^2=1024.
   \tag{0.2}
   $$
   由 (0.1)，$\operatorname{Lie}(C_+,B_+)\subseteq\mathfrak{sl}_{32}$（维数至多 $1023$），故 (0.2) 给
   $$
   \operatorname{Lie}(C_+,B_+)=\mathfrak{sl}_{32},
   \tag{0.3}
   $$
   即条件 $C_L$ 在 $\mathbb Q$ 上精确成立（§2，定理 2.1）。

这把 $N=6$ 的 $C_L$ 从 Zb241 的数值 Lie 维数升级为**有限域秩证书**；$N=7$ 及更大图仍开放（§4）。

---

### §1 整数 $H_+$ 表示

取互补对基
$$
b_x=\frac{|x\rangle+|\bar x\rangle}{\sqrt2},\qquad x=0,\dots,2^{N-1}-1,
\tag{1.1}
$$
其中 $\bar x=x\oplus(2^N-1)$。

- $C_+$ 对角，对角元为 $c_x=\sum_{e=\{u,v\}}(-1)^{x_u+x_v}$（整数）。
- $B_+$ 的矩阵元为 0/1 整数：$B_+|b_x\rangle$ 在第 $i$ 位翻转后落入互补对 $r$；每个 $i$ 贡献一个 1，行和 $N$。
- 由 $P C P=C$、$P B P=B$ 得 $\operatorname{Tr}C_+=\operatorname{Tr}B_+=0$：全空间迹为 0 且两边各占一半，故 $H_+$ 上迹为 0（脚本逐图核对，表中 `traceC=traceB=0`）。

**判定**：$C_+,B_+$ 可精确取为整数矩阵，不需要浮点本征基；模 $p$ 运算与有理数运算直接对应（§1，P1）。

---

### §2 模 1009 的精确 Lie 证书

#### 2.1 算法

从 $I,C_+,B_+$ 开始，维护模 $p=1009$ 下的**约化行阶梯基**（1024 维矩阵空间）；每步取当前基的两个随机线性组合 $X,Y$，加入新元素
$$
Z=[X,Y]\pmod{1009}.
$$
$Z$ 是已有元素的 Lie 括号，故严格属于 $\operatorname{Lie}(C_+,B_+)+\mathbb C I$。用行阶梯消元判断 $Z$ 是否与已有元素线性无关；只加入独立元素。达到 $1024$ 维即停止。随机性只用于**寻找**候选，不用于判定正确性：找到的独立性是精确的有限域线性代数。

#### 2.2 结果

8 张图均由 `nx.graph_atlas_g()` 中 $N=6$、连通、自同构数 1 的图按固定顺序取出；每张图用种子 1，迭代 1021 次，得到 $\dim=1024$。边数分布为 $6,7,7,7,8,8,8,9$（与 Zb239 的穷举一致）。

| 图序号 | 边数 $m$ | $\operatorname{Tr}C_+$ | $\operatorname{Tr}B_+$ | 模 1009 维数 | 迭代次数 | 种子 |
|--:|--:|--:|--:|--:|--:|--:|
| 0 | 6 | 0 | 0 | 1024 | 1021 | 1 |
| 1 | 7 | 0 | 0 | 1024 | 1021 | 1 |
| 2 | 7 | 0 | 0 | 1024 | 1021 | 1 |
| 3 | 7 | 0 | 0 | 1024 | 1021 | 1 |
| 4 | 8 | 0 | 0 | 1024 | 1021 | 1 |
| 5 | 8 | 0 | 0 | 1024 | 1021 | 1 |
| 6 | 8 | 0 | 0 | 1024 | 1021 | 1 |
| 7 | 9 | 0 | 0 | 1024 | 1021 | 1 |

（§2，表 1；脚本 `ZeroGPU/src/zb245_exact_cl_n6.py`，数据 `ZeroGPU/results/zb245_exact_cl_n6.json`；总运行约 126 秒。）

> **定理 2.1（$N=6$ 的精确 $C_L$）.** 对 $N=6$ 的每张连通不对称图，$\operatorname{Lie}(C_+,B_+)=\mathfrak{sl}_{32}$。

**证明.** 模 $1009$ 下找到 1024 个线性无关矩阵，它们都属于 $\operatorname{Lie}(C_+,B_+)+\mathbb C I$；由于模素数秩不超过有理数秩，$\dim_{\mathbb C}(\operatorname{Lie}(C_+,B_+)+\mathbb C I)\ge1024$。而该空间 $\subseteq\mathfrak{gl}_{32}$（维数 $1024$），故等号成立。又 $\operatorname{Tr}C_+=\operatorname{Tr}B_+=0$，$\operatorname{Lie}(C_+,B_+)\subseteq\mathfrak{sl}_{32}$（维数 $1023$），所以 $\operatorname{Lie}(C_+,B_+)=\mathfrak{sl}_{32}$。$\blacksquare$

---

### §3 与既有结果的关系

- Zb241 定理 2.1 用浮点容差给出这 8 张图的 Lie 闭包维数 $1024$；本篇把它升级为模 $1009$ 的精确秩证书，并补上“$\operatorname{Lie}=\mathfrak{sl}_{32}$ 而非仅含 $I$ 的 $\mathfrak{gl}_{32}$”的迹论证（§2）。
- Zb243 推论 3.1 因此在 $N=6$ 的 8 张图上成为无条件结论：$\dim\operatorname{Fix}(\mathcal T)=2$、$\operatorname{Fix}(\mathcal T)=\operatorname{span}\{I,F\}$。
- Zb243 的 $N=6$ 同维数反例（8 张图 Fix 维数均为 2、$V_\infty$ 跨度 $0.045455$）不依赖浮点条件判断，其前提现已被精确证书覆盖。

**判定**：$N=6$ 全部 8 张条件 $C$ 图的 $C_L$ 与 $\dim\operatorname{Fix}=2$ 均为精确结论（§3，P2）。

---

### §4 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| $N=6$ 八图的 $C_L$ 与 $\dim\operatorname{Fix}=2$ | 导出（模 1009 精确秩） | §2 定理 2.1 |
| $N=7$ 图的 $C_L$ | 数值（Lie 维数 4096，容差 1e-9） | Zb241 定理 2.1 |
| $N\ge10$ 候选的 $C_L$ | **开放**（背靠 Zb241 定理 5.1） | §2 |
| 一般大图/固定 $D$ 无限 $C_L$ 图族 | **开放**（背靠 Zb241 定理 5.1） | §2 |
| 精确证书的规模扩展 | 开放（$a$ 增大时 1024² 维消元成本增长） | §2 |

**开放（背靠 Zb241 定理 5.1）**：本证书只覆盖 $N=6$（$a=32$）；$N=7$（$a=64$）的精确证书需要 4096 维矩阵空间，$N\ge10$ 的无穷图族与一般大图判定仍在 Zb241 定理 5.1 的条件反例路线之外。  

---

### §5 自检与量纲

所有 $N,a,m$ 为无量纲整数；模 $p$ 维数为无量纲整数。脚本判据 1/1 通过（8/8 图 dim=1024，traceC=traceB=0，seed=1，迭代 1021）；运行时间约 126 秒。无浮点容差参与精确性判定（仅用于图枚举的自同构计数）。
## 收录 4 · 双拷贝真谱隙的 N=4 全图测量：单拷贝投影谱隙不可替代

### 摘要

**判定**：对 $N=4$ 的全部 6 张连通图，直接测量**真双拷贝通道** $\mathcal T=\mathcal D_B\circ\mathcal D_C$（作用在 $\operatorname{End}(H_+\otimes H_+)$，维数 $a^4=4096$）的谱隙，并与单拷贝投影 $\widetilde{\mathcal T}$（作用在 $\operatorname{End}(H_+)$，维数 $a^2=64$）的谱隙对比：

| 图 | $\dim\operatorname{Fix}(\mathcal T)$ | 真 $\lambda_2$ | 真 gap | 单拷贝 $\lambda_2$ | 单拷贝 gap | 差 |
|:--|--:|--:|--:|--:|--:|--:|
| $K_4$ | 295 | 0.750000000 | 0.250000000 | 0.437500000 | 0.562500000 | 0.312500 |
| diamond | 55 | 0.853553391 | 0.146446609 | 0.606347632 | 0.393652368 | 0.247206 |
| $C_4$ | 356 | 0.562500000 | 0.437500000 | 0.500000000 | 0.500000000 | 0.062500 |
| paw | 16 | 0.857399454 | 0.142600546 | 0.750000000 | 0.250000000 | 0.107399 |
| star | 147 | 0.760512216 | 0.239487784 | 0.625000000 | 0.375000000 | 0.135512 |
| $P_4$ | 21 | 0.853553391 | 0.146446609 | 0.750000000 | 0.250000000 | 0.103553 |

（§2，表 1；脚本 `zb246_true_gap_n4.py`，数据 `zb246_true_gap_n4.json`。）

- 所有 6 张图的真 gap 都严格大于 0（最小 $0.142601$，paw）。
- 所有 6 张图的真 gap 与单拷贝 gap 相差 $>0.06$（最大 $0.3125$，$K_4$）；例如 $K_4$ 真 gap $1/4$，单拷贝 gap $9/16$。
- 因此单拷贝投影谱隙不能替代真双拷贝通道的谱隙（对照 Zb240 §6 的 N=6 真 gap $\approx0.083$）。

---

### §1 两个通道与谱隙定义

- **真双拷贝通道**：$\mathcal T(X)=\mathcal D_B(\mathcal D_C(X))$，$X\in\operatorname{End}(H_+\otimes H_+)$；$\mathcal D_C$ 在 $H_C=C_+\otimes I+I\otimes C_+$ 的本征基下做块对角化，$\mathcal D_B$ 在 $H_B=B_+\otimes I+I\otimes B_+$ 的本征基下做块对角化。
- **单拷贝投影**：$\widetilde{\mathcal T}(Y)=\widetilde{\mathcal D}_B(\widetilde{\mathcal D}_C(Y))$，$Y\in\operatorname{End}(H_+)$，按 $C_+$、$B_+$ 的等本征值块做退相干。
- 谱隙定义为 $1-\lambda_2$，其中 $\lambda_2$ 是除固定空间（特征值 $1$）外的最大特征值。

**判定**：两者作用空间维数分别为 $a^4=4096$ 与 $a^2=64$（$N=4,a=8$），不是同一算子（§1，P1）。

---

### §2 数值方法

**真通道**：直接用 $H_C,H_B$ 的本征分解实现 $\mathcal D_C,\mathcal D_B$；在固定空间 $\operatorname{Fix}(\mathcal T)$ 的正交补上做幂迭代。每步迭代后重新投影掉 $\operatorname{Fix}(\mathcal T)$ 的正交基（由 Zb243 的块线性系统得到），避免固定分量的数值泄漏；尾 40 步范数比的平均为 $\lambda_2$。

**单拷贝投影**：在 $a\times a$ 矩阵空间（维数 64）上显式构造 $\widetilde{\mathcal T}$ 的 $64\times64$ 矩阵，取数值本征值中 $<1-10^{-6}$ 的最大者作为 $\lambda_2$。

**稳定性**：真通道在 $N=4$ 的幂迭代 800 步；$K_4,C_4$ 的真 $\lambda_2$ 为 $3/4,9/16$，与有限步尾值一致到 $10^{-9}$。全部 6 图运行约 12 秒。

---

### §3 判定与指针

| 判定 | 依据 | 脚本/数据 |
|:--|:--|:--|
| 6 图真 gap 均 $>0$ | §2 表 1 | `zb246_true_gap_n4.py` |
| 6 图真 gap 与单拷贝 gap 差 $>0.06$ | §2 表 1 | `zb246_true_gap_n4.py` |
| $K_4$ 真 gap $=1/4$、单拷贝 $=9/16$ | §2 表 1 | `zb246_true_gap_n4.py` |
| $C_4$ 真 gap $=7/16$、单拷贝 $=1/2$ | §2 表 1 | `zb246_true_gap_n4.py` |
| 真通道与单拷贝不是同一算子 | §1 | Zb240 §1 |

---

### §4 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| $N=4$ 六图的真 gap | 数值（幂迭代，固定空间投影） | §2 |
| $N=4$ 六图的单拷贝 gap | 数值（显式 $64\times64$ 矩阵） | §2 |
| 单拷贝 gap 不能替代真 gap | 导出（六图对照） | §1、§2 |
| 固定 $D$ 图族的 $\tau_N$ 一致上界 | **开放**（背靠 Zb241 定理 5.1） | §4 |
| $N$ 增大时真 gap 的标度 | **开放**（背靠 Zb241 定理 5.1） | §2 |
| 最大图 $N$ 的可行性 | 开放（$a^4$ 随 $N$ 指数增长） | §2 |

**开放（背靠 Zb241 定理 5.1）**：$N=4$ 的 gap 只给出小图真实谱隙的基准；固定 $D$ 图族的 $\tau_N$ 一致界、$N$ 增大时的收敛速度与最大可计算规模均未闭合。  

---

### §5 自检与量纲

所有 $N,a$ 与维数为无量纲整数；$\lambda_2$ 与 gap 无量纲。真通道幂迭代 800 步，尾 40 步平均；单拷贝矩阵本征值截断 $1-10^{-6}$。脚本判据 12/12 通过，总运行约 12 秒。
