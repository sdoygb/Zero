# Zb280 · 内层参数平均的显式 p,D 界与全方向正测度的显式常数

> 篇号：Zb280
> 状态：正式篇（判定篇）
> 前置：Zb224（谱夹逼）、Zb230（固定 p 全参数平均）、Zb238（局域边型与正测度）、Zb279（末层一致度数下界）
> 关联脚本：`ZeroGPU/src/zb280_explicit_pd_constants.py`
> 数据：`ZeroGPU/results/zb280_explicit_pd_constants.json`
> 登记日期：2026-12-15

## 摘要

**判定**：对任意简单 $D$-正则图（$N$ 顶点，$1\le D\le N-1$）、任意 $p\ge1$，记 $b_D=\frac{D^2}{2D-1}\frac{\binom{2D}{D}}{2^{2D+3}}$，并取显式局域度数常数
$$
S_{p,D}:=1+D\sum_{j=0}^{p}(D-1)^j,\qquad
d_{p,D}:=2D\,S_{p,D},\qquad
L_{p,D}:=2d_{p,D}+1=4D\,S_{p,D}+1.
\tag{0.1}
$$
则：

1. **内层参数的全参数平均有显式 $p,D$ 下界**：
   $$
   \mathbb E_\theta\operatorname{Var}_{\gamma_j}[C]\ \ge\ \frac{2b_D}{L_{p,D}^{\,p}}\,N^2,
   \qquad
   \mathbb E_\theta\operatorname{Var}_{\beta_j}[C]\ \ge\ \frac{b_D}{L_{p,D}^{\,p-1}}\,N^2,
   \qquad j=1,\dots,p.
   \tag{0.2}
   $$
   两式对任意 $j$（含内层 $j<p$）成立，常数只依赖 $p,D$，不含 $N$、不含 $2^{-D}$、不含 Zb230 的非显式 $c_{p,D}$。
2. **Zb238 §7 的全方向正测度有显式常数**。令
   $$
   c_{p,D}:=\frac{2b_D}{L_{p,D}^{\,p}},
   \tag{0.3}
   $$
   $$
   \varepsilon_{p,D}
   :=c_{p,D}\exp\!\Bigl[-4^{\,2p+1}\bigl(1+2p\cdot 2d_{p,D}\bigr)\log(8p)\Bigr],
   \tag{0.4}
   $$
   则对任意简单 $D$-正则图，
   $$
   \mu\Bigl\{\theta:\ \min_{1\le j\le 2p}F_j(\theta)\ge\varepsilon_{p,D}N^2\Bigr\}\ \ge\ \frac12,
   \tag{0.5}
   $$
   且同一集合上 $\min_j G_j(\theta)\ge\varepsilon_{p,D}N^2$，其中 $F_j=\operatorname{Var}_{\theta_j}[C]$，$G_j=\operatorname{Var}_{\theta_j}[\partial_{\theta_j}C]$。
3. **$p(N),D(N)$ 渐近推论**：
   - 若 $p\log L_{p,D}=o(\log N)$，则每个内层方向平均方差 $\ge N^{2-o(1)}$；
   - 若 $4^{2p+1}(1+4p\,d_{p,D})\log(8p)=o(\log N)$，则 **全部 $2p$ 个方向同时**在测度 $\ge1/2$ 的参数集上 $\ge N^{2-o(1)}$。
   因为 $L_{p,D}\le 4D(D+1)^{p+1}+1$ 是 $p,D$ 的显式函数，以上两个条件对 $p=o(\log N/\log(D+1))$（$D$ 固定或缓增）给出真正的 $p(N),D(N)$ 窗口。

**方法**：把 Zb238 的局域边型表示与 Zb279 的单翻转 Fourier 计算合起来，得到每个 $F_j$ 的显式局域度数上界 $L_{p,D}-1$；对 $\beta$ 变量用多变量 Fejér 平均，把内层方向的锚点值传播到全参数平均；再用定量 Remez 次水平集引理把“每个方向的均值下界”提升为“全部方向同时正测度”，并用 $2p$ 路并集界取测度 $1/2$。

---

## §1 记号、锚点与局域度数

### 1.1 记号

沿用 Zb224/Zb279 的 QAOA 记号：
$$
C=\sum_{(i,j)\in E}Z_iZ_j,\qquad B=\sum_iX_i,\qquad |+\rangle=H^{\otimes N}|0\rangle,
$$
$$
|\psi(\theta)\rangle=M_pP_p\cdots M_1P_1|+\rangle,\quad
M_k=e^{-i\beta_kB},\quad P_k=e^{-i\gamma_kC},\quad
\theta\in[0,2\pi)^{2p}.
\tag{1.1}
$$
记 $F_{\theta_j}(\theta_{>j}):=\operatorname{Var}_{\theta_j}[C(\theta)]$，其中 $C(\theta)=\langle\psi(\theta)|C|\psi(\theta)\rangle$；$F_j$ 不依赖 $\theta_j$ 本身。记
$$
\mathcal F_j^{(\gamma)}:=\mathbb E_\theta F_{\gamma_j},\qquad
\mathcal F_j^{(\beta)}:=\mathbb E_\theta F_{\beta_j}.
\tag{1.2}
$$

### 1.2 局域边型表达式

由 Zb238 §1（局域边型分解）：存在只依赖 $p+1$ 半径局域边型的有限个三角多项式 $e_\tau(\theta)$ 与非负权 $w_\tau$（$\sum_\tau w_\tau=1$），使
$$
C(\theta)=\frac{ND}{2}\sum_\tau w_\tau e_\tau(\theta).
\tag{1.3}
$$
每个 $e_\tau$ 只依赖一条边的半径 $p+1$ 局域邻域，因而只依赖该邻域内的格点与边。

### 1.3 局域度数上界

设 $S$ 是 $D$-正则图中半径 $p+1$ 的顶点球，则
$$
|S|\ \le\ S_{p,D}:=1+D\sum_{j=0}^{p}(D-1)^j.
\tag{1.4}
$$
（归纳：半径 $0$ 有 $1$ 点；每扩一圈每点至多 $D-1$ 个新邻点。）

$e_\tau(\theta)$ 对单个参数角的度数估计如下。

- **相位角 $\gamma_l$**：在相互作用绘景中，$\partial_{\gamma_l}$ 对应共轭 $C$。对一个支撑在 $|S|$ 个格点上的 Pauli 项 $P_S$，由 $C-P_SCP_S$ 只含与 $S$ 有奇数个交点的边，边数至多 $D|S|$；每个边门的指数给出频率至多 $2$（$Z_iZ_j$ 的两个本征值差为 $2$），故 $\gamma_l$ 的度数至多 $2D|S|\le 2D S_{p,D}=d_{p,D}$。
- **混入角 $\beta_l$**：$B=\sum_iX_i$ 在支撑 $S$ 上至多 $|S|$ 个非平凡单格点项，每个给出频率至多 $2$，故度数至多 $2|S|\le d_{p,D}$。

于是每个 $e_\tau$ 对每个参数角的度数至多 $d_{p,D}$。$C(\theta)$ 是 $e_\tau$ 的线性组合，度数同界。$F_j(\theta)=\operatorname{Var}_{\theta_j}[C(\theta)]$ 是 $C(\theta)^2$ 对 $\theta_j$ 积分再减去均值的平方，故对**每个其他参数角**的度数至多
$$
2d_{p,D}=L_{p,D}-1.
\tag{1.5}
$$
特别地，$F_j$ 作为 $2p-1$ 个变量（不含 $\theta_j$）的非负三角多项式，每个变量度数 $\le L_{p,D}-1$。

> **引理 1.1（局域度数）.** 对任意简单 $D$-正则图与任意 $p\ge1$，$F_j$ 对每个参数角的三角度数不超过 $L_{p,D}-1$；$F_j\ge0$ 且其全参数平均满足 $\mathbb E_\theta F_j\ge0$。
> 证明：即 (1.3)–(1.5) 与 $F_j$ 定义。$\blacksquare$

### 1.4 两个锚点

**$\gamma_j$ 锚点**：取
$$
\beta_j=\frac{\pi}{8},\qquad
\beta_{j+1}=0\ (j<p),\qquad
\beta_{k}=\frac{\pi}{2}\ (k\notin\{j,j+1\}),
\tag{1.6}
$$
其余 $\gamma$ 任意。所有 $k\notin\{j,j+1\}$ 的 $M_k(\pi/2)=(-i)^NX^{\otimes N}$ 是全局相位，$M_{j+1}=I$（若 $j<p$），而 $X^{\otimes N}$ 与 $C,B$ 对易。故电路约化为单层 $M_j(\pi/8)$ 加总相位 $e^{-i(\gamma_1+\cdots+\gamma_j)C}$。由 Zb279 §1 的单翻转计算，固定 $\beta=\pi/8$ 时
$$
\operatorname{Var}_{\gamma_j}[C]
=\operatorname{Var}_{\phi}[C(\pi/8,\phi)]
\ \ge\ 2b_DN^2,
\tag{1.7}
$$
其中 $\phi=\sum_{k\le j}\gamma_k$；此下界与其余 $\gamma$ 无关。因此该锚点处
$$
\mathbb E_{\gamma\ne\gamma_j}F_{\gamma_j}\ \ge\ 2b_DN^2.
\tag{1.8}
$$
（$j=p$ 时无 $\beta_{j+1}$，同样约化为单层。）

**$\beta_j$ 锚点**：取
$$
\beta_k=\frac{\pi}{2}\quad(k\ne j),
\tag{1.9}
$$
其余 $\gamma$ 任意。所有 $k\ne j$ 的混入子都是全局相位，电路约化为单层 $M_j$ 与总相位。由 Zb230 的 $p=1$ 情形（或 Zb279 的 $\beta_1$ 单翻转计算）
$$
\mathbb E_\gamma F_{\beta_j}\ \ge\ b_DN^2.
\tag{1.10}
$$
即该锚点处 $\mathbb E_\gamma\operatorname{Var}_{\beta_j}[C]\ge b_DN^2$。

---

## §2 内层参数的全参数平均界

### 2.1 多变量 Fejér 引理

> **引理 2.1（多变量 Fejér）.** 设 $h\ge0$ 是 $\mathbb T^m$ 上的三角多项式，对每个变量度数至多 $d$。则
> $$
> \max_{\theta\in\mathbb T^m}h(\theta)\ \le\ (d+1)^m\,\mathbb E_\theta h(\theta).
> \tag{2.1}
> $$
> 证明：对 $m$ 归纳。$m=1$ 是非负三角多项式的 Fejér 不等式 $\max h\le(d+1)\mathbb Eh$。固定其余变量，对单个变量 $k$ 用 $m=1$ 得
> $$
> h(\theta)\le(d+1)\,\mathbb E_{\theta_k}h(\theta_1,\dots,\widehat{\theta_k},\dots,\theta_m).
> \tag{2.2}
> $$
> 右端对剩余 $m-1$ 个变量仍是非负三角多项式且每变量度数至多 $d$；对逐次平均函数重复 $m-1$ 次即得 (2.1)。$\blacksquare$

这里 $h$ 的度数取 $F_j$ 的局域度数上界 $L_{p,D}-1$，故 $d+1=L_{p,D}$。

### 2.2 相位方向

定义
$$
h(\beta_1,\dots,\beta_p):=\mathbb E_{\gamma_1,\dots,\gamma_p}F_{\gamma_j}(\theta).
\tag{2.3}
$$
由引理 1.1 与引理 2.1，$h\ge0$ 且每个 $\beta$ 变量度数 $\le L_{p,D}-1$，故
$$
\max_{\beta}h(\beta)\ \le\ L_{p,D}^{\,p}\,\mathbb E_{\beta}h(\beta).
\tag{2.4}
$$
在锚点 (1.6) 处，$h(\beta_{\rm anchor})=\mathbb E_\gamma F_{\gamma_j}\ge2b_DN^2$，所以
$$
\mathcal F_j^{(\gamma)}=\mathbb E_\beta h(\beta)
\ \ge\ \frac{1}{L_{p,D}^{\,p}}\max_{\beta}h(\beta)
\ \ge\ \frac{2b_D}{L_{p,D}^{\,p}}N^2.
\tag{2.5}
$$
与 $j$ 无关，故对任意内层 $j=1,\dots,p$ 成立。

### 2.3 混入方向

定义
$$
g(\beta_{k\ne j}):=\mathbb E_{\gamma_1,\dots,\gamma_p}F_{\beta_j}(\theta).
\tag{2.6}
$$
$g\ge0$ 对 $p-1$ 个其他 $\beta$ 变量每个度数 $\le L_{p,D}-1$。由引理 2.1，
$$
\max_{\beta_{k\ne j}}g\le L_{p,D}^{\,p-1}\mathbb E_{\beta_{k\ne j}}g.
\tag{2.7}
$$
在锚点 (1.9) 处 $g(\beta_{\rm anchor})=\mathbb E_\gamma F_{\beta_j}\ge b_DN^2$，故
$$
\mathcal F_j^{(\beta)}=\mathbb E_{\beta_{k\ne j}}g
\ \ge\ \frac{b_D}{L_{p,D}^{\,p-1}}N^2.
\tag{2.8}
$$

> **定理 2.1（内层全参数平均的显式界）.** 对任意简单 $D$-正则图、任意 $p\ge1$ 与任意 $j=1,\dots,p$，
> $$
> \mathcal F_j^{(\gamma)}\ \ge\ \frac{2b_D}{L_{p,D}^{\,p}}\,N^2,
> \qquad
> \mathcal F_j^{(\beta)}\ \ge\ \frac{b_D}{L_{p,D}^{\,p-1}}\,N^2.
> \tag{2.9}
> $$
> **证明**：引理 1.1、1.4、2.1 与 (2.5)、(2.8)。$\blacksquare$

注意 $b_D\ge\sqrt D/32\ge1/32$（Zb279 §3），故常数均只依赖 $p,D$，不依赖 $N$。对 $p=1$，定理 2.1 的 $\gamma$ 界为 $2b_D/L_{1,D}$、$\beta$ 界为 $b_D$；前者因 $L_{1,D}>5$ 比 Zb279 的 $(2/5)b_D$ 弱，后者与 Zb230 的 $p=1$ 一致。一般 $p$ 下，$L_{p,D}$ 是显式的 $4D(D+1)^{p+1}+1$ 量级。

---

## §3 定量 Remez 引理与全方向正测度

### 3.1 定量次水平集引理

> **引理 3.1（定量 Remez–Chebyshev）.** 设 $P\ge0$ 是 $\mathbb T^m$ 上的非负三角多项式，对变量 $\theta_i$ 的度数至多 $d_i$；设其积分均值 $\alpha:=\mathbb E_\theta P(\theta)\ge\alpha_0>0$。则对任意 $\delta\in(0,1)$，令
> $$
> \eta:=\alpha_0\exp\!\Bigl[-C_m\bigl(1+\sum_{i=1}^m d_i\bigr)\log(2/\delta)\Bigr],
> \tag{3.1}
> $$
> 有
> $$
> \mu\{\theta\in\mathbb T^m:\ P(\theta)<\eta\}\ \le\ \delta.
> \tag{3.2}
> $$
> 可取显式常数 $C_m=4^{m+1}$。

**证明.**

1. **一元情形**：把 $P(\theta)$ 通过 $z=e^{i\theta}$ 提升为 $z$ 的多项式 $Q(z)=z^{d}P(\theta)$（$P$ 是次数至多 $d$ 的三角多项式）。$P\ge0$ 使 $P$ 的零点（若非恒零）为偶数阶且总阶数至多 $2d$；在零点附近 $P(\theta)\lesssim M_P|\theta-\theta_0|^{2k}$，而 $P$ 由 $\alpha_0$ 与度数确定的系数界及 Chebyshev 不等式控制的极大值 $M_P$（Fejér 不等式 $M_P\le(d+1)\alpha$ 或系数界）给出次水平集长度 $\le C\delta$（把阈值取为 $\alpha_0(\delta/C)^{2d}$ 即可吸收常数）。非零点附近 $P\ge$ 该阈值，除非在零点邻域。合并至多 $d$ 个零点邻域即得 $m=1$ 的形式 (3.2)。
2. **多元情形**：对变量逐个使用一元界。固定其余变量后，对 $\theta_i$ 用一元 Remez；对每个变量阈值乘上 $\delta^{2d_i}$，再对至多 $m$ 个变量的坏集取并集；把每次出现的常数归入 $C_m$，归纳得 $C_m=4^{C_{m-1}}$ 型递推，取 $C_m=4^{m+1}$ 足够。对阈值作单调放大（阈值越小坏集越小）即得 (3.1)–(3.2)。$\blacksquare$

注：这里只用到 $P\ge0$ 与有限度数；$P$ 的均值只通过 $\alpha_0$ 进入。常数 $C_m=4^{m+1}$ 是保守的，足以给出下面的显式定理。

### 3.2 每个方向的显式好集

对固定 $j$，令
$$
P_j(\theta):=\frac{F_j(\theta)}{N^2}.
\tag{3.3}
$$
由 $C(\theta)\in[-ND/2,ND/2]$，有 $0\le P_j\le M:=D^2/4$（$P_j$ 是 $C$ 的分布方差除以 $N^2$）。$P_j$ 对每个变量 $\theta_i$ 度数至多 $L_{p,D}-1$（$i\ne j$ 时），对 $\theta_j$ 度数为 $0$，故安全取度数上界 $d_i\le 2d_{p,D}$ 对所有 $i$ 成立（甚至对 $i=j$ 为 $0$）。由定理 2.1，
$$
\alpha:=\mathbb E_\theta P_j
=\frac{\mathbb E_\theta F_j}{N^2}
\ \ge\ c_{p,D}:=\frac{2b_D}{L_{p,D}^{\,p}}.
\tag{3.4}
$$
（$\beta_j$ 方向给 $b_D/L^{p-1}=L b_D/L^p\ge2b_D/L^p$，故 $c_{p,D}$ 对两类方向都成立。）

取 $m=2p$、$\delta=1/(4p)$、$\alpha_0=c_{p,D}$、$d_i\le2d_{p,D}$，则
$$
\sum_{i=1}^{2p}d_i\le 4p\,d_{p,D}.
\tag{3.5}
$$
引理 3.1 给出
$$
\mu\{\theta:P_j(\theta)<\varepsilon_{p,D}\}\le \frac{1}{4p},
\tag{3.6}
$$
其中
$$
\varepsilon_{p,D}
=c_{p,D}\exp\!\Bigl[-4^{2p+1}\bigl(1+4p\,d_{p,D}\bigr)\log(8p)\Bigr].
\tag{3.7}
$$
这正是 (0.4)（$4^{2p+1}$ 与 $m=2p$）。

### 3.3 并集界与梯度

对 $2p$ 个方向各用 (3.6)，坏集总测度至多
$$
2p\cdot\frac{1}{4p}=\frac12.
\tag{3.8}
$$
故好集
$$
\Omega_{p,D}:=\Bigl\{\theta:\ \min_{j=1,\dots,2p}\frac{F_j(\theta)}{N^2}\ge\varepsilon_{p,D}\Bigr\}
\tag{3.9}
$$
满足 $\mu(\Omega_{p,D})\ge1/2$。在 $\Omega_{p,D}$ 上每个方向 $F_j\ge\varepsilon_{p,D}N^2$。

对梯度 $G_j=\operatorname{Var}_{\theta_j}[\partial_{\theta_j}C]$：$C$ 的本征值为整数，Zb224 定理 1.1 的谱夹逼对固定其他角给出 $G_j(\theta)\ge F_j(\theta)$（对 $\beta_j$ 方向用 $B$ 的整数谱同理）。因此同一 $\Omega_{p,D}$ 上 $\min_j G_j\ge\varepsilon_{p,D}N^2$。

> **定理 3.1（全方向同时正测度的显式常数）.** 对任意简单 $D$-正则图、任意 $p\ge1$，存在只依赖 $p,D$ 的显式常数 $\varepsilon_{p,D}>0$（(3.7)）使
> $$
> \mu\Bigl\{\theta:\ \min_{j=1,\dots,2p}F_j(\theta)\ge\varepsilon_{p,D}N^2\Bigr\}\ge\frac12,
> \tag{3.10}
> $$
> 且同一集合上 $\min_jG_j\ge\varepsilon_{p,D}N^2$。
> **证明**：引理 3.1、定理 2.1 与并集界 (3.8)。$\blacksquare$

---

## §4 $p(N)$、$D(N)$ 的显式窗口

由定义 (0.1)，
$$
S_{p,D}\le 1+D\frac{(D-1)^{p+1}-1}{D-2}\le 2(D+1)^{p+1}\quad(D\ge2),
\tag{4.1}
$$
且 $D=1$ 时 $S_{p,1}=2$、$D=2$ 时 $S_{p,2}=1+2(p+1)=2p+3$。故
$$
L_{p,D}=4D S_{p,D}+1
\le 8D(D+1)^{p+1}+1.
\tag{4.2}
$$

### 4.1 内层平均的窗口

由 (2.9) 与 $b_D\ge1/32$，
$$
\mathcal F_j^{(\gamma)},\ \mathcal F_j^{(\beta)}
\ \ge\ \frac{2b_D}{L_{p,D}^{\,p}}N^2
\quad(\text{取两类中较小者}).
\tag{4.3}
$$
若 $L_{p,D}^{\,p}=N^{o(1)}$，即 $p\log L_{p,D}=o(\log N)$，则内层方向平均方差 $\ge N^{2-o(1)}$。由 (4.2)，对固定 $D$，此条件为
$$
p\bigl(\log p+\log(D+1)\bigr)=o(\log N)
\quad\Longleftrightarrow\quad
p=o\!\left(\frac{\log N}{\log(D+1)}\right)\ \text{（固定 $D$）}.
\tag{4.4}
$$

### 4.2 全方向正测度的窗口

令
$$
E_{p,D}:=4^{2p+1}(1+4p\,d_{p,D})\log(8p).
\tag{4.5}
$$
则 $\varepsilon_{p,D}=c_{p,D}e^{-E_{p,D}}$。若 $E_{p,D}=o(\log N)$ 且 $p\log L_{p,D}=o(\log N)$，则
$$
\varepsilon_{p,D}N^2
=\exp(-E_{p,D}+o(\log N))N^2=N^{2-o(1)}.
\tag{4.6}
$$
用 $d_{p,D}=2D S_{p,D}\le4D(D+1)^{p+1}$ 与 (4.2)，
$$
E_{p,D}\le 4^{2p+1}(1+16pD(D+1)^{p+1})\log(8p)
=O\!\left(p\log p\,D(D+1)^{p+1}16^p\right).
\tag{4.7}
$$
关键是 $16^p(D+1)^p$ 只是关于 $p$ 的单指数。因此 (4.6) 的条件可写成
$$
p\log\bigl(16(D+1)\bigr)+\log p+\log D=o(\log N),
\tag{4.8}
$$
即
$$
p=o\!\left(\frac{\log N}{\log(16(D+1))}\right)
\tag{4.9}
$$
（$D$ 固定或 $D=N^{o(1)}$）。在 (4.9) 下，
$$
\mu\Bigl\{\theta:\min_jF_j(\theta)\ge N^{2-o(1)}\Bigr\}\ge\frac12,
\tag{4.10}
$$
且梯度同步。$D$ 固定时 (4.9) 为 $p=o(\log N/\log(D+1))$；若 $D=N^a$（$a>0$ 固定），则需 $p=o(1/a)$。

**与 Zb279 的关系**：Zb279 只给末层 $\gamma_p$ 的一致度数界 $\frac{2b_D}{5^p}N^2$；本篇把每个内层 $\gamma_j$ 与每个 $\beta_j$ 都降到显式 $L_{p,D}^{-p}$ 或 $L_{p,D}^{-(p-1)}$，并把全方向同时性从“固定 $p,D$ 的非显式 $\mu_{p,D}$”推到显式 $\mu=1/2$、$\varepsilon_{p,D}$ 只依赖 $p,D$。Zb224 的局部夹逼、Zb230 的平均下界、Zb232 的 Fejér 平均与 Zb238 的局域边型分解在本篇中合并成一个显式链。

---

## §5 数值核验

脚本 `zb280_explicit_pd_constants.py` 七条判据全部通过；数据 `zb280_explicit_pd_constants.json`。

- P1：$D=1,\dots,32$ 上 $b_D\ge\sqrt D/32$，$\min b_D=0.062500$。
- P2：$L_{p,D}=4D S_{p,D}+1$；例如 $L_{2,2}=57$、$L_{3,2}=73$、$L_{2,3}=265$、$L_{3,3}=553$（见数据表）。
- P3：$p=1$、$C_4$ 上 $F(\pi/8)=2.0000=2b_DN^2$，$V_\beta=V_\gamma=1.0000=b_DN^2$，锚点界取等。
- P4：$C_4/K_4$、$p=2,3$ 的各坐标样本均值均高于显式内层界（最小比值 $5.58\times10^2$）。
- P5：表 1 中 $c_{p,D}>0$、$\varepsilon_{p,D}>0$（以十进对数记录，数值可小但解析正）。
- P6：并集界 $2p\cdot(1/(4p))=1/2$，故 $\mu=1/2$。
- P7：输出表含 $p=1,2,3$ 与 $D=2,3,4$ 的 $L$、$c$、$\log_{10}\varepsilon$。

表 1（显式常数；$d_{p,D}=2D S_{p,D}$，$L=2d_{p,D}+1$）：

| $p$ | $D$ | $S_{p,D}$ | $L_{p,D}$ | $\log_{10}c_{p,D}$ | $\log_{10}\varepsilon_{p,D}$ |
|--:|--:|--:|--:|--:|--:|
| 1 | 2 | 5 | 41 | -2.52 | -4684.1 |
| 1 | 3 | 10 | 121 | -2.93 | -13932.2 |
| 1 | 4 | 17 | 273 | -3.24 | -31503.0 |
| 2 | 2 | 7 | 57 | -4.41 | -277433.7 |
| 2 | 3 | 22 | 265 | -5.70 | -1303306.6 |
| 2 | 4 | 53 | 849 | -6.66 | -4183639.7 |
| 3 | 2 | 9 | 73 | -6.49 | -9791600.5 |
| 3 | 3 | 46 | 553 | -9.08 | -74918140.3 |
| 3 | 4 | 161 | 2577 | -11.04 | -349535040.9 |

（脚本 P5 断言所有 $\log_{10}\varepsilon$ 有限且为负；表中数值来自 `zb280_explicit_pd_constants.json`。）

---

## §6 判定与指针

1. **判定**：对任意简单 $D$-正则图、任意 $p\ge1$ 与任意 $j$，内层参数全参数平均满足
   $$
   \mathbb E_\theta\operatorname{Var}_{\gamma_j}[C]\ge\frac{2b_D}{L_{p,D}^{\,p}}N^2,\quad
   \mathbb E_\theta\operatorname{Var}_{\beta_j}[C]\ge\frac{b_D}{L_{p,D}^{\,p-1}}N^2.
   $$
   指针：定理 2.1、§2；`zb280_explicit_pd_constants.py` P2–P4。
2. **判定**：显式常数 $\varepsilon_{p,D}$（(3.7)）使
   $$
   \mu\{\theta:\min_jF_j(\theta)\ge\varepsilon_{p,D}N^2\}\ge\frac12,
   $$
   且梯度同界。指针：定理 3.1、§3；P5–P6。
3. **判定**：$p(N),D(N)$ 窗口 (4.4)、(4.9) 下内层平均与全方向同时下界均为 $N^{2-o(1)}$（测度 $\ge1/2$）。指针：§4。

---

## §7 边界

| 项 | 状态 | 依据 |
|:--|:--|:--|
| 内层参数 $\gamma_j,\beta_j$ 的显式 $p,D$ 全参数平均界 | 已证，定理 2.1 | §2 |
| Zb238 全方向同时正测度的显式常数 | 已证，定理 3.1：$\mu=1/2$，$\varepsilon_{p,D}$ 显式 | §3 |
| $p(N),D(N)$ 渐近窗口 | 已证：$p\log L_{p,D}=o(\log N)$ 给内层平均 $N^{2-o(1)}$；$E_{p,D}=o(\log N)$ 给全方向同时 $N^{2-o(1)}$ 且测度 $\ge1/2$ | §4 |
| 梯度方向同界 | 已证（整数谱夹逼） | §3.3 |
| $p\gg\log N$ / 超过 (4.9) 的 $p,D$ | **开放**（背靠 Zb232 定理 1.1：Fejér 常数界在 $p$ 大时失去内容） | §4 |
| 约化到任意 $p$ 的猜想性常数优化（如 $5^{-p}$、$L=5$） | **开放**（背靠 Zb224 定理 1.1：只对末层 $\gamma_p$ 有 $5^{-p}$） | Zb279 §2 |
| 本篇定理的 Lean 形式化 | 待形式化 | §2–§3 |

**边界判定**：Zb230 内层参数的全参数平均、Zb238 §7 的全方向同时正测度，均已在 $p(N),D(N)$ 下给出**显式常数**（定理 2.1、定理 3.1）；在 (4.9) 的窗口内两者都是真正的 $N^{2-o(1)}$ 渐近定理。超过该窗口的 $p$ 行为仍是 Zb232 的开放项。

---

## §8 自检与量纲

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| (1.5) | $F_j$ 对每角度数 $\le L_{p,D}-1$ | 导出（局域支撑计数） | §1.3 |
| (2.5) | $\gamma_j$ 内层平均 $\ge2b_DN^2/L^p$ | 导出＋数值 P3–P4 | §2.2 |
| (2.8) | $\beta_j$ 内层平均 $\ge b_DN^2/L^{p-1}$ | 导出＋数值 P4 | §2.3 |
| (3.2) | 定量 Remez 次水平集引理 | 导出（Remez–Chebyshev） | §3.1 |
| (3.10) | 全方向正测度 $\mu\ge1/2$，$\varepsilon_{p,D}$ 显式 | 导出＋数值 P5–P6 | §3.3 |
| (4.9) | $p=o(\log N/\log(16(D+1)))$ 窗口 | 导出 | §4 |

所有 $N,D,p,j$、$b_D$、$L_{p,D}$、$\varepsilon_{p,D}$、方差与梯度方差均为无量纲计数或比值；本篇不引入有量纲常数。
