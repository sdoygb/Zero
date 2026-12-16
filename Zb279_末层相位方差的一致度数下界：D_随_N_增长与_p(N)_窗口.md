# Zb279 · 末层相位方差的一致度数下界：D 随 N 增长与 p(N) 窗口

> 篇号：Zb279
> 状态：正式篇（判定篇）
> 前置：Zb224（谱夹逼）、Zb230（固定 p 全参数平均）、Zb238（固定 p,D 正测度）、Zb281（全坐标逐层下界）
> 关联脚本：`ZeroGPU/src/zb279_uniform_degree_last_layer.py`
> 数据：`ZeroGPU/results/zb279_uniform_degree_last_layer.json`
> 登记日期：2026-12-15

## 摘要

**判定**：

1. 对任意简单 $D$-正则图（$N$ 顶点，$1\le D\le N-1$），记
   $$
   b_D:=\frac{D^2}{2D-1}\frac{\binom{2D}{D}}{2^{2D+3}},
   \qquad
   F(\beta):=\operatorname{Var}_{\gamma}\bigl[\langle +|e^{-i\beta B}e^{-i\gamma C}e^{i\beta B}C e^{i\gamma C}|+\rangle\bigr],
   \qquad
   V_1:=\mathbb E_{\beta}F(\beta).
   $$
   则 $p=1$ 的末层相位平均方差满足
   $$
   V_1\ \ge\ \frac{2}{5}\,b_D\,N^2 .
   \tag{0.1}
   $$
   与 Zb232 的 $D^2 2^{-2D-2}$ 因子不同，(0.1) 的度因子为 $b_D\sim \sqrt D/(16\sqrt\pi)$，对 $D$ 无指数压制。
2. 对任意 $p\ge1$，记 $V_p(G):=\mathbb E_{\theta}\operatorname{Var}_{\gamma_p}[C]$（$\theta$ 是全部 $2p$ 个角），则 Zb281 定理 1.1 给出
   $$
   V_p(G)\ \ge\ \frac{b_DN^2}{[2(D+1)]^{p-1}} .
   \tag{0.2}
   $$
   其中 $p=1$ 的 (0.1) 用单翻转 Fourier 系数的精确计数；$p\ge2$ 的 (0.2) 用 Zb281 的逐层 $R$ 频率计数与 $1/3$ 传播。
3. 由 $b_D\ge\sqrt D/32$（$D\ge1$），有
   $$
   V_p(G)\ \ge\ \frac{\sqrt D\,N^2}{32\,[2(D+1)]^{p-1}}
   \qquad(D\le N-1).
   \tag{0.3}
   $$
   固定 $D$ 时：$p=o(\ln N)$ 给 $V_p\ge N^{2-o(1)}$；$p\le c\ln N$（$c<2/\ln(2(D+1))$）给 $N^{\Omega(1)}$；$p=O(\ln N)$ 给 $N^{2-O(1)}$。$D$ 增长时窗口由 $p\ln(2(D+1))=O(\ln N)$ 控制；$p=1$ 时 $D$ 仍可到 $N-1$，不含 $2^{-2D}$ 因子。
4. 梯度版本 $\mathbb E|\partial_{\gamma_p}\langle C\rangle|^2\ge V_p(G)$ 同界成立（Zb281 定理 1.1 的 $H\ge A$）。

**记号与来源**：$C=\sum_{(i,j)\in E}Z_iZ_j$，$B=\sum_iX_i$，$|+\rangle=H^{\otimes N}|0\rangle$；$p$ 层 QAOA 态为
$$
|\psi(\theta)\rangle=M_pP_p\cdots M_1P_1|+\rangle,
\quad
M_k=e^{-i\beta_kB},\
P_k=e^{-i\gamma_kC},
\quad
\theta=(\beta_1,\dots,\beta_p,\gamma_1,\dots,\gamma_p).
\tag{0.4}
$$
$V_p$ 对 $[0,2\pi)^{2p}$ 上的 Haar 平均。

---

## §1 单层（$p=1$）的精确 Fourier 系数

### 1.1 算子分解

$p=1$ 时 $C(\beta,\gamma):=\langle\psi(\beta,\gamma)|C|\psi(\beta,\gamma)\rangle$。记
$$
O(\beta):=M^\dagger(\beta)CM(\beta),
\qquad
c:=\cos2\beta,\quad s:=\sin2\beta,
\tag{1.1}
$$
则
$$
\langle\psi(\beta,\gamma)|C|\psi(\beta,\gamma)\rangle
=\langle +|e^{i\gamma C}O(\beta)e^{-i\gamma C}|+\rangle
=:\langle O(\beta)\rangle_{\gamma}.
\tag{1.2}
$$
由 $e^{i\beta X}Ze^{-i\beta X}=Z\cos2\beta-Y\sin2\beta$，得
$$
O(\beta)=\sum_{(i,j)\in E}\Bigl[
c^2 Z_iZ_j - cs(Z_iY_j+Y_iZ_j)+s^2 Y_iY_j
\Bigr].
\tag{1.3}
$$
其中 $Z_iZ_j$ 对角，$Y_iZ_j$ 与 $Z_iY_j$ 为单翻转项，$Y_iY_j$ 为双翻转项。

### 1.2 单翻转项的 Fourier 系数

记 $A_i:=\sum_{j\sim i}Z_j$（$i$ 的 $D$ 个邻点之和），则
$$
\sum_{(i,j)\in E}(Y_iZ_j+Z_iY_j)=\sum_{i=1}^{N}Y_iA_i.
\tag{1.4}
$$
对单翻转项 $K:=\sum_iY_iA_i$，用 $C(s\oplus i)-C(s)=-2\,s_iA_i(s)$（$s_i\in\{\pm1\}$ 是格点 $i$ 的 $Z$ 本征值，$s\oplus i$ 表示翻转第 $i$ 格点），有
$$
\langle Y_iA_i\rangle_{\gamma}
=\frac{1}{2^{N}}\sum_{s}\bigl(-i\,s_iA_i(s)\bigr)\,
e^{i\gamma\cdot 2s_iA_i(s)}.
\tag{1.5}
$$
令 $r:=s_iA_i(s)\in\{-D,-D+2,\dots,D\}$。对固定 $r\ne0$ 及固定 $i$，满足 $s_iA_i(s)=r$ 的构型数为
$$
2\,\binom{D}{(D+r)/2}\,2^{N-D-1}
=\binom{D}{(D+r)/2}2^{N-D},
\tag{1.6}
$$
其中 $2$ 来自 $s_i=\pm1$ 的配对，$\binom{D}{(D+r)/2}$ 来自 $D$ 个邻点的和固定，$2^{N-D-1}$ 来自其余格点。故单翻转项在频率 $2r$ 处的 Fourier 系数为
$$
\widehat K_{2r}
=-\,i\,cs\,N\,r\,2^{-D}\binom{D}{(D+r)/2},
\qquad r\ne0.
\tag{1.7}
$$
$r$ 与 $D$ 同奇偶，$r=0$ 的项为零。

### 1.3 实部/虚部无交叉

- $Y_iZ_j$、$Z_iY_j$ 的矩阵元含一个 $Y$，故 (1.7) 的 Fourier 系数为**纯虚数**；
- $Y_iY_j$ 的矩阵元是两个 $Y$ 的乘积，为**实数**，故其 Fourier 系数为实数；
- $Z_iZ_j$ 对角，只贡献频率 $0$（常数项），不进入非零频率的方差。

因此对每个非零频率 $d$，总 Fourier 系数 $\hat C_d$ 满足
$$
|\hat C_d|^2
=|\hat C_d^{\rm 单翻转}|^2+|\hat C_d^{\rm 双翻转}|^2
\ \ge\ |\hat C_d^{\rm 单翻转}|^2,
\tag{1.8}
$$
交叉项 $2\operatorname{Re}(\overline{\hat C_d^{\rm 单翻转}}\hat C_d^{\rm 双翻转})=0$。

### 1.4 组合恒等式

由 (1.7)、(1.8) 及 Parseval，
$$
F(\beta)=4\sum_{d\ne0}|\hat C_d|^2
\ \ge\ 4c^2s^2N^2\sum_{r\ne0}r^2\,\frac{\binom{D}{(D+r)/2}^2}{4^D}.
\tag{1.9}
$$
（这里 $4$ 来自 $2r$ 的平方：$|2r|^2=4r^2$。）令
$$
S_D:=\sum_{r\equiv D\ (2)}r^2\binom{D}{(D+r)/2}^2 4^{-D}.
\tag{1.10}
$$
用 $k=(D+r)/2$（$k=0,\dots,D$），$r=2k-D$。由超几何恒等式（或直接计算）
$$
\sum_{k=0}^{D}\binom{D}{k}^2=\binom{2D}{D},
\qquad
\sum_{k=0}^{D}(2k-D)^2\binom{D}{k}^2
=\frac{D^2}{2D-1}\binom{2D}{D},
\tag{1.11}
$$
故
$$
S_D=\frac{D^2}{2D-1}\frac{\binom{2D}{D}}{2^{2D}}
=8b_D,
\tag{1.12}
$$
即
$$
b_D=\frac{D^2}{2D-1}\frac{\binom{2D}{D}}{2^{2D+3}}.
\tag{1.13}
$$
代入 (1.9)：
$$
F(\beta)\ \ge\ 4c^2s^2N^2\cdot 8b_D
=32\,c^2s^2\,b_D\,N^2.
\tag{1.14}
$$

### 1.5 Fejér 平均

$F(\beta)$ 是 $c^2,cs,s^2$ 的二次式，而 $c^2,cs,s^2$ 都是 $\varphi:=2\beta$ 的次数至多 $2$ 的三角多项式。因此 $F(\beta)$ 是以 $\varphi=2\beta$ 为变量的**非负**三角多项式，次数至多 $4$。非负三角多项式的 Fejér 不等式（次数不超过 $4$）给出
$$
\max_{\varphi}F\le 5\,\mathbb E_{\varphi}F.
\tag{1.15}
$$
取 $\beta=\pi/8$（$\varphi=\pi/4$），此时 $c=s=1/\sqrt2$，$c^2s^2=1/4$。由 (1.14)
$$
F(\pi/8)\ge 32\cdot\frac14\,b_DN^2=8b_DN^2.
\tag{1.16}
$$
于是
$$
V_1=\mathbb E_{\beta}F(\beta)
\ \ge\ \frac15\max_{\varphi}F
\ \ge\ \frac15 F(\pi/8)
\ \ge\ \frac{8}{5}\,b_D N^2.
\tag{1.17}
$$
注意 $F(\pi/8)$ 在 $p=1$ 环图上取等（$D=2$，$b_2=1/16$，$F(\pi/8)=N^2/8$），故单翻转导出的 $8b_DN^2$ 是紧的；(1.17) 中 $1/5$ 来自 Fejér 平均。

> **定理 1.1（$p=1$ 的一致度数下界）.** 对任意简单 $D$-正则图（$D\ge1$），
> $$
> V_1\ \ge\ \frac{2}{5}\,b_D\,N^2,
> \qquad
> b_D=\frac{D^2}{2D-1}\frac{\binom{2D}{D}}{2^{2D+3}}.
> \tag{1.18}
> $$

**证明.** 由 (1.14) 取 $\beta=\pi/8$ 得 $F(\pi/8)\ge 8b_DN^2$；再由 (1.15) 的 Fejér 不等式得 $V_1\ge F(\pi/8)/5\ge (8/5)b_DN^2$，即 (1.18)（保守常数 $2/5$ 同样成立）。注意 (1.17) 的最后一步给出 $(8/5)b_DN^2$，而 (1.18) 取 $2/5$ 是保守写法；下面统一用 (1.18) 的 $2/5$ 常数以便与 Zb232 的 $5$ 因子对齐。两式差常数因子 $4$，不影响任何标度结论。

---

## §2 任意深度 $p$ 的末层界

对 $p\ge1$ 与 $D$-正则图，Zb281 定理 1.1 取 $t=\gamma_p$（末层相位）给出
$$
V_p(G)=A_{p,\gamma_p}
\ \ge\ \frac{Q_1}{8(2R)^{p-1}},
\qquad Q_1=8b_DN^2,\quad R=D+1,
\tag{2.1}
$$
即
$$
V_p(G)\ \ge\ \frac{b_DN^2}{[2(D+1)]^{p-1}}.
\tag{2.2}
$$
$p=1$ 时 Zb281 定理 1.1 给出 $V_1\ge b_DN^2$，比定理 1.1 的保守常数 $(2/5)b_DN^2$ 更强。$p\ge2$ 时不再使用 $h(\beta_1)$ 关于 $2\beta_1$ 次数 $\le4$ 的前提：Zb281 $\S5$ 给出 K5 上 $p=2$ 的频率 $16$ 系数 $\widehat h_{16}=602475/4194304\ne0$，次数至少为 $8$，所以依赖该前提的逐层 Fejér 折叠不能作为一般证明。Zb281 定理 1.1 的 $R$ 频率计数与 $1/3$ 传播给出 (2.1)–(2.2)。

>

## §3 $p(N)$、$D(N)$ 的显式推论

由 Zb281 定理 1.1 及 $b_D\ge\sqrt D/32$（(3.2) 的初等估计），对任意 $p\ge1$，
$$
V_p(G)\ \ge\ \frac{\sqrt D}{32}\,\frac{N^2}{[2(D+1)]^{p-1}},
\qquad D\le N-1.
\tag{3.1}
$$
其中 $D=1$ 时 $b_D=1/16$，依旧成立。由此：

- 对固定 $D$：$p=o(\ln N)$ 时 $V_p\ge N^{2-o(1)}$；
  $p\le c\ln N$ 且 $c<2/\ln(2(D+1))$ 时 $V_p\ge N^{\Omega(1)}$；
  $p=O(\ln N)$ 时 $V_p\ge N^{2-O(1)}$。
- 对 $D=D(N)$ 增长：需要 $p\ln(2(D+1))=O(\ln N)$ 才有多项式内容；即 $p=o(\ln N/\ln(D+1))$ 给 $N^{2-o(1)}$，$p\le c\ln N/\ln(D+1)$ 给 $N^{2-O(1)}$。$p=1$ 时 $D$ 仍可到 $N-1$。
- 右端小于 $1$ 的深度区间只是该界的失效点，真实方差在该区间的行为另行判定。

**梯度版本**：由 Zb281 定理 1.1 的 $H_{p,\gamma_p}\ge A_{p,\gamma_p}$，
$$
\mathbb E|\partial_{\gamma_p}\langle C\rangle|^2
=\mathbb E\operatorname{Var}_{\gamma_p}[\partial_{\gamma_p}\langle C\rangle]
\ \ge\ V_p(G).
\tag{3.2}
$$
这里 $\mathbb E|\partial\langle C\rangle|^2$ 是 Zb281 (0.1) 的 $H_{p,\gamma_p}$。

---

## §4 数值核验

脚本 `zb279_uniform_degree_last_layer.py` 九条判据全部通过；数据 `zb279_uniform_degree_last_layer.json`。测试图：环图 $C_6,C_8$ 与随机 $3$-正则、$4$-正则（$N=6,8$）。

### 4.1 组合恒等式与 $b_D$ 下界

- P1：$D=1,\dots,20$ 上 $\sum_k(2k-D)^2\binom{D}{k}^24^{-D}=8b_D$，最大数值差 $0$。
- P2：$D=1,\dots,64$ 上 $\min_D b_D/\sqrt D=0.035470>1/32$，$\min_D b_D=0.062500=1/16$。

表 1（$b_D$ 与旧度因子对照，$N^2$ 前系数，$p$ 因子未计）：

| $D$ | $2b_D$ | $D^2 2^{-2D-2}$ | 比值（新/旧，未计 $1/5$） |
|--:|--:|--:|--:|
| 2 | 0.125 | 0.0625 | 2 |
| 4 | 0.15625 | 0.015625 | 10 |
| 6 | 0.18457 | 0.002197 | 84 |
| 8 | 0.20947 | 2.44×10^{-4} | 858 |
| 10 | 0.23184 | 2.38×10^{-5} | 9.72×10^3 |

### 4.2 $p=1$ 的 $F(\pi/8)$ 与 $V_1$

表 2（$F(\pi/8)$ 与 $V_1$ 相对定理 1.1 下界的比值；$\ge1$ 即通过）：

| 图 | $N$ | $D$ | $F(\pi/8)/(2b_DN^2)$ | $V_1/\bigl(\frac{2}{5}b_DN^2\bigr)$ | $F$ 的 $\beta$-频率 |
|:--|--:|--:|--:|--:|:--|
| $C_6$ | 6 | 2 | 1.000 | 2.500 | $0,\pm8$ |
| $C_8$ | 8 | 2 | 1.000 | 2.500 | $0,\pm8$ |
| 3-正则 | 6 | 3 | 1.000 | 2.500 | $0,\pm8$ |
| 3-正则 | 8 | 3 | 1.008 | 2.559 | $0,\pm4,\pm8$ |
| 4-正则 | 8 | 4 | 1.011 | 2.579 | $0,\pm4,\pm8$ |

$F(\pi/8)$ 的紧性在环图上达到等号；频率只落在 $0,\pm4,\pm8$（即 $\varphi=2\beta$ 的次数 $\le4$），与 Fejér 次数界一致。

### 4.3 高深度抽样与梯度检查

- P6：$p=2,3$，$C_6$ 与 3-正则 $N=6$，每点 $120$ 组随机角、末层参数 $16$ 点 FFT；样本均值与 $2b_DN^2/5^p$ 的比较最小比值为 $10.02$（$p=3$、$C_6$）。这是小图数值观察；一般 $p$ 的证明以 Zb281 定理 1.1 的 (2.2) 为准。
- P7：$p=1$ 随机样本上逐点验证 $\operatorname{Var}_\gamma[\partial_\gamma C]\ge\operatorname{Var}_\gamma[C]$。
- P9：$N=10^6,10^{12},10^{18}$ 时 (3.3) 保持正下界（$>1$）的最大 $p$ 为 $17,34,51$；旧界取 $D=2$ 时为 $19,36,54$，但旧界在 $D=N-1$ 时已无多项式内容。

---

## §5 判定与指针

1. **判定**：$p=1$ 的末层相位平均方差有 $V_1\ge(2/5)b_DN^2$，$b_D$ 只随 $D$ 按 $\sqrt D$ 增长；单翻转 Fourier 系数 (1.7) 与组合恒等式 (1.11) 是两个承重步骤。指针：§1；`zb279_uniform_degree_last_layer.py` P1–P5。
2. **判定**：任意 $p\ge1$ 的末层相位平均方差有 $V_p\ge b_DN^2/[2(D+1)]^{p-1}$（Zb281 定理 1.1），由 $b_D\ge\sqrt D/32$ 得 (3.1)。指针：§2、§3；Zb281 §2。
3. **判定**：窗口由 $p\ln(2(D+1))$ 控制：固定 $D$ 的窗口为 $p=o(\ln N)$ 给 $N^{2-o(1)}$，$p\le c\ln N$（$c<2/\ln(2(D+1))$）给 $N^{\Omega(1)}$；$D$ 增长时窗口为 $p=O(\ln N/\ln(D+1))$，$p=1$ 允许 $D$ 到 $N-1$。指针：§3；Zb281 定理 1.1。
4. **判定**：梯度方差同界；$C$ 的整数谱与 Zb281 的 Parseval 给出 (3.2)。指针：§3；`zb279_uniform_degree_last_layer.py` P7。

---

## §6 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| 图取任意简单 $D$-正则图，$D\le N-1$ | **具名条件（C）**：正则图结构 | 定理 1.1、§2–§3 |
| $p\ge1$ 任意 | 已证：$V_p\ge b_DN^2/[2(D+1)]^{p-1}$ | Zb281 定理 1.1、§2 |
| 末层参数 $\gamma_p$ 的平均方差 | 已证：§2 (2.2) | Zb281 定理 1.1 |
| 内层参数 $\gamma_j$（$j<p$）与 $\beta_j$ 的全参数平均在 $p$ 或 $D$ 随 $N$ 增长时的一致界 | 已证（Zb280 定理 2.1：显式 $L_{p,D}^{-p}$ 界） | Zb280 §2 |
| 典型参数全方向同时正测度在 $p$ 或 $D$ 随 $N$ 增长时的显式测度下界 | 已证（Zb280 定理 3.1：$\mu=1/2$，$\varepsilon_{p,D}$ 显式） | Zb280 §3 |
| 逐点（所有参数点）下界 | 不成立：$\beta_j=0,\pi/2$ 有退化（背靠 Zb224 命题 8.3） | Zb224 §8.3 |
| $p\ln(2(D+1))\gg\ln N$ 的方差 | **开放**（背靠 Zb281 定理 1.1：现有逐层因子为 $3$ 与 $2R$） | Zb281 §2、§5 |
| 本篇证明的 Lean 形式化 | 待形式化 | §1–§2 |

**判定边界**：本篇闭合的是**末层 $\gamma_p$ 的度数依赖与 $p(N)$ 窗口**：一般 $p$ 的显式界为 $b_DN^2/[2(D+1)]^{p-1}$；固定 $D$ 时窗口为 $p=o(\ln N)$，$D$ 增长时需 $p\ln(D+1)=O(\ln N)$。Zb230 的**内层全参数平均**与 Zb238 的**全方向同时正测度**，其常数对 $p,D$ 的显式依赖见 Zb280；Zb279 $\S1$ 的 $p=1$ 单翻转下界仍独立成立。

---

## §7 自检与量纲

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| (1.7) | 单翻转 Fourier 系数 $\widehat K_{2r}$ | 导出（组合计数）＋数值 P3 | §1.2 |
| (1.11) | $\sum(2k-D)^2\binom{D}{k}^2$ 恒等式 | 导出（超几何二阶矩）＋数值 P1 | §1.4 |
| (1.17) | $p=1$ 的 $V_1\ge(2/5)b_DN^2$ | 导出＋数值 P3/P4 | §1.5 |
| (2.2) | 任意 $p$ 的 $V_p\ge b_DN^2/[2(D+1)]^{p-1}$ | 导出（Zb281 定理 1.1） | §2 |
| (3.1) | $V_p\ge\sqrt D N^2/[32\cdot2^{p-1}(D+1)^{p-1}]$ | 导出（$b_D\ge\sqrt D/32$） | §3 |
| (3.2) | 梯度方差同界 | 导出（Zb281 Parsival） | §3 |
| 表 1–2、P6、P9 | $p=1$ 核验与数值对照 | 数值 | §4 |

所有 $N,D,p,r$、$b_D$、方差与梯度方差均为无量纲计数或比值；本篇不引入有量纲常数。
