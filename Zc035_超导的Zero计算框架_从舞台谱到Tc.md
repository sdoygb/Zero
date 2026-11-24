# Zc035 · 超导的 Zero 计算框架：从舞台谱到 $T_c$

> 篇号：Zc035 ｜ 状态：Zc 系列第三十五篇（不占 Zb 号，不进库）｜ 日期：2026-11-22
> 依据：Zb005（格点色散、唯一锚）、Zb020（Pauli 与交换）、Zb037（库珀对能隙方程、$h/2e$）、Zb063（有限图 BCS 与阈值）、Zb072（$\S11$ 临界温度：定义、形状、数值）、Zb073（d-wave 配对强度）、Zb059（热力学三层）
> 输入分类：配对强度 $\lambda$（声子机制）＝C；声子截止 $\omega_D$＝C；浴参数 $\Gamma,n$＝C；舞台谱与 DOS＝导出
> 定位：把超导的三条原理（配对、能隙、零电阻）与本库的**舞台谱**接成一条可计算链：谱 → 态密度 → 能隙 → $T_c$；并写清哪一步是导出、哪一步是输入。

---

## §0 结论（六条）

1. **谱是起点**：舞台格点的色散 $\varepsilon_k=t\lambda_k-2dt$、$\lambda_k=4\sum_i\sin^2(k_i/2)$（Zb005 定理 1.2）；超导的一切谱量都从它来，不是自由电子气。
2. **态密度是同一谱的密度**：$N(\varepsilon)$ 由 $\lambda_k$ 的谱密度平移缩放得到；三维立方格在带心（$\lambda=2d$）有 van Hove 对数奇点（Zb072 命题 11.2）。
3. **能隙是闭式**：$1/\lambda=\int_0^{\omega_D}d\xi/\sqrt{\xi^2+\Delta^2}$ ⟹ $\Delta=\omega_D/\sinh(1/\lambda)$；弱耦合 $\Delta\approx2\omega_D e^{-1/\lambda}$——**所有阶的幂级数为零**，配对是非微扰现象（Zb037 定理 2.2／推论 2.3）。
4. **$T_c$ 是可算量**：$1=V\int d\varepsilon\,N(\varepsilon)\tanh\bigl(\lvert\varepsilon-\varepsilon_F\rvert/2T_c\bigr)/\lvert\varepsilon-\varepsilon_F\rvert$（Zb072 式 (11.1)）；$\omega_D\ll$ 带宽时 $T_c=\omega_D F(\lambda,\text{填充})$（命题 11.3），弱耦合极限回到 $T_c=\frac{2e^\gamma}{\pi}\omega_D e^{-1/\lambda}$（命题 11.3′，前因子 $1.1339$ 是积分常数 $e^C/2$，$C=\ln(4e^\gamma/\pi)$）。
5. **边界**：有限谱上配对有阈值 $V>V_c=2/\sum_k1/\lvert\varepsilon_k\rvert$（Zb063 定理 2.2）——"任意弱吸引"只在连续极限成立；$\lambda$ 与 $\omega_D$ 是 C（声子机制），$T_c$ 的**形状**（填充依赖、van Hove 峰）由谱导出。
6. **材料方向的四条**（§5.3–§5.6）：强耦合要 Allen–Dynes 与 $\mu^*$（$\mu^*$ 由几何复合，不是第四个独立数）；多带把 $\lambda$ 换成矩阵，判决量是**净带间耦合** $\lambda_{12}-\mu^*_{12}$；$\lambda$ 的结构起源是 $C(D/t)^2$（带宽/格距/质量约去）；二维的候选（预成对 BEC/BKT）是另一条路线，其温度由对质量与密度定。

---

## §1 舞台谱

舞台是格点图（Zb005 §1 的色散）：

$$
\varepsilon_k=t\,\lambda_k-2dt,\qquad
\lambda_k=4\sum_{i=1}^{d}\sin^2\frac{k_i}{2},
\tag{1.1}
$$

$t$ 是跳跃，$d$ 是维数。一维半满时 $\varepsilon_k=-2t\cos k$；三维立方格的带心在 $\lambda=2d$（$k_i=\pi/2$）。

**读法**：超导的"电子气"在这里不是连续的自由电子，而是**舞台上的一条谱**。后面的态密度、能隙、$T_c$ 都从 $\varepsilon_k$ 来。

---

## §2 态密度：同一谱的密度

$$
N(\varepsilon)=\frac1t\,\rho_\lambda\Bigl(\frac{\varepsilon+2dt}{t}\Bigr),
\tag{2.1}
$$

$\rho_\lambda$ 是 $\lambda_k$ 的谱密度（Zb072 命题 11.2）。三维立方格的 $\rho_\lambda$ 是三个一维谱密度的卷积；带心 $\lambda=2d$ 处一维谱的端点奇点给出**对数发散**。

**核验**（$100^3$ 网格、高斯平滑）：$N(0)=0.164055$、带边 $N(-5.996)=0.002243$，比值 $73$——带心的态密度被 van Hove 奇点抬高。

**读法**：$N(\varepsilon_F)$ 决定配对强度 $\lambda=2VN(\varepsilon_F)$ 与 $T_c$ 的填充依赖。带心填充时 $N$ 最大，$T_c$ 最高——这是下一节数值表里"峰在半满"的来源。

---

## §3 能隙：从 BCS 方程到闭式

### §3.1 有限谱的能隙方程

平均场下，$\Delta$ 由

$$
1=V\sum_{k=1}^{K}\frac{1}{2\sqrt{\varepsilon_k^2+\Delta^2}}
\tag{3.1}
$$

定（Zb063 式 (2.2)）。**阈值（Zb063 定理 2.2）**：令 $V_c=2/\sum_k1/\lvert\varepsilon_k\rvert$，则 (3.1) 有正解 $\Delta>0$ 当且仅当 $V>V_c$。

*证明思路*：$F(\Delta)=V\sum_k1/(2\sqrt{\varepsilon_k^2+\Delta^2})$ 在 $\Delta\ge0$ 上连续、严格递减，$F(0)=V/V_c$、$F(\infty)=0$；$V\le V_c$ 时 $F(\Delta)\le F(0)\le1$ 无正解；$V>V_c$ 时介值定理给正解且唯一。

**例**（$K=3$、$\varepsilon=(1,2,3)$）：$V_c=12/11=1.0909$；$V=1.1$ 给 $\Delta=0.1629$、$V=1.2$ 给 $\Delta=0.5927$。

### §3.2 连续极限的闭式

常数态密度、尖锐 cutoff、$K\to\infty$（三条件是 C／I）下，(3.1) 化为

$$
\frac1\lambda=\int_0^{\omega_D}\frac{d\xi}{\sqrt{\xi^2+\Delta^2}} .
\tag{3.2}
$$

令 $\xi=\Delta\sinh u$：积分 $=\operatorname{arsinh}(\omega_D/\Delta)$，故

$$
\Delta=\frac{\omega_D}{\sinh(1/\lambda)}
\approx2\omega_D\,e^{-1/\lambda}\quad(\lambda\ll1).
\tag{3.3}
$$

**读法**：$e^{-1/\lambda}$ 的泰勒级数在 $\lambda=0$ 处全为零——**没有哪一阶微扰给出能隙**；配对是非微扰现象（Zb037 推论 2.3）。

---

## §4 $T_c$：定义、形状、前因子

### §4.1 定义

$T_c$ 是 $\Delta(T)\to0$ 的温度（Zb063 命题 4.1）。连续极限下

$$
1=V\int d\varepsilon\,N(\varepsilon)\,
\frac{\tanh\bigl(\lvert\varepsilon-\varepsilon_F\rvert/2T_c\bigr)}{\lvert\varepsilon-\varepsilon_F\rvert}
\tag{4.1}
$$

（Zb072 定义 11.1）。

### §4.2 形状

当 $\omega_D\ll$ 带宽时，作代换 $x=(\varepsilon-\varepsilon_F)/\omega_D$、$\tau=T_c/\omega_D$，(4.1) 化为

$$
1=2VN(\varepsilon_F)\int_0^1 dx\,\tilde N(x)\frac{\tanh(x/2\tau)}{x},
\tag{4.2}
$$

$\tilde N$ 只依赖 $\lambda_k$ 的谱形状，故 $\tau$ 只依赖 $\lambda=2VN(\varepsilon_F)$ 与填充，$T_c=\omega_D F(\lambda,\text{填充})$（Zb072 命题 11.3）。

### §4.3 前因子

常数态密度、$\omega_D\ll$ 带宽时，(4.1) 的弱耦合解是

$$
T_c=\frac{2e^\gamma}{\pi}\,\omega_D\,e^{-1/\lambda},\qquad
\frac{2e^\gamma}{\pi}=1.1338659\ldots
\tag{4.3}
$$

（Zb072 命题 11.3′）。$1.134$ 不是外部数：它来自积分常数 $C=\ln(4e^\gamma/\pi)=0.81878$，$e^C/2=1.13387$。

**核验**（常数态密度、$W=1$）：$V=0.5$（$\lambda=0.5$）时数值 $T_c=0.153513$、BCS 式 $0.153470$，比值 $1.0003$；$V=1.0$ 给 $1.068$、$V=2.0$ 给 $1.414$——后者是弱耦合公式的域外偏离。

---

## §5 晶格上的 $T_c$：van Hove 峰

### §5.1 填充依赖

用舞台谱的 DOS 解 (4.1)（$\omega_D=0.5$），$T_c/t$ 随填充变化（Zb072 的数值表）：

| 填充 | $0.2$ | $0.4$ | $0.6$ | $0.8$ | $1.0$ | $1.2$ | $1.4$ | $1.6$ | $1.8$ |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| $V=0.6$ | $7\times10^{-6}$ | $7.8\times10^{-4}$ | $1.69\times10^{-3}$ | $1.45\times10^{-3}$ | $2.07\times10^{-3}$ | $1.54\times10^{-3}$ | $1.56\times10^{-3}$ | $7.6\times10^{-4}$ | $6\times10^{-6}$ |
| $V=0.8$ | $5.4\times10^{-5}$ | $3.81\times10^{-3}$ | $7.30\times10^{-3}$ | $6.87\times10^{-3}$ | $7.57\times10^{-3}$ | $7.05\times10^{-3}$ | $7.15\times10^{-3}$ | $3.69\times10^{-3}$ | $4.4\times10^{-5}$ |
| $V=1.0$ | $3.4\times10^{-4}$ | $9.96\times10^{-3}$ | $1.744\times10^{-2}$ | $1.703\times10^{-2}$ | $1.726\times10^{-2}$ | $1.713\times10^{-2}$ | $1.741\times10^{-2}$ | $9.71\times10^{-3}$ | $3.0\times10^{-4}$ |

**三处读数**（Zb072 §11.4）：峰在半满（van Hove 抬高 $N(\varepsilon_F)$）；两端趋零（$N\to0$）；强耦合变平（$T_c$ 对填充不敏感）。

### §5.2 与门槛的同一性

$T_c$ 不是另起的一个数：它就是零电阻门槛 $2\Delta(T_*)=\omega_{\min}$ 关闭的温度（Zb072 命题 11.4）——能隙降到与浴的最小可交换能量同量级时，保护失效。

---

### §5.3 强耦合与库仑赝势 $\mu^*$

弱耦合公式 (4.3) 在 $\lambda>1.5$ 失效（Zb072 §11.12 的系统偏差）。材料方向的强耦合形式是 Allen–Dynes（Zb072 命题 11.5，式 (11.4)）：

$$
T_c=\frac{\omega_{\log}}{1.2}
\exp\Bigl[-\frac{1.04(1+\lambda)}{\lambda-\mu^*(1+0.62\lambda)}\Bigr].
\tag{5.1}
$$

$\mu^*$ 不是第四个独立材料数——它由几何复合（Zb072 命题 11.8–11.13）：Thomas–Fermi 恒等式给 $N(0)V_C(q\to0)=1$；$\mu=N(0)\langle V_C\rangle_{\rm FS}$ 只依赖无量纲组合

$$
\hat e^2=\frac{2(a/a_B)}{(ak_F)^2},\qquad
L=(ak_F)\sqrt{\frac{M}{2m_e}},
\tag{5.2}
$$

$$\mu^*=\frac{\mu}{1+\mu\ln L}.
\tag{5.3}
$$

**数值**：$M=m_p$、$a=3$ Å 给 $\mu^*=0.112$；$M=50$–$100\,m_p$ 给 $0.092$–$0.089$。

**读法**：$\mu^*$ 的"几何来源"把输入从五个降到四个（$\lambda,\omega_{\log},a,M$）；但 (5.1) 在 $\lambda>1.5$ 仍是外推（强耦合端要 Eliashberg 修正——C）。

**(5.1) 的来源（Eliashberg）**：电声哈密顿量 $H_{\rm ep}=\sum g_{\mathbf q}(a_{\mathbf q}+a_{-\mathbf q}^\dagger)c^\dagger c$；Migdal 定理（$\omega_D/\varepsilon_F\ll1$）把顶点压到 $O(\omega_D/\varepsilon_F)$，自能单圈闭合；线性化方程

$$
Z_n=1+\frac{\pi T}{\omega_n}\sum_m\lambda(m-n)\,{\rm sgn}\omega_m,\qquad
\Delta_nZ_n=\pi T\sum_m\bigl[\lambda(m-n)-\mu^*\bigr]\frac{\Delta_m}{|\omega_m|},
\tag{5.11}
$$

$\lambda(m-n)=\int 2\omega\alpha^2F(\omega)/[\omega^2+(\omega_m-\omega_n)^2]d\omega$。**(5.1) 是 (5.11) 的拟合**（三系数 $1.04/0.62/1.2$ 是拟合，不是推导）。

**核验（Pb）**：$\lambda=1.55$、$\omega_{\log}=56$ K、$\mu^*=0.1$——(5.1) 给 $6.58$ K（实测 $7.2$ K）；纯 BCS $1.134\omega_{\log}e^{-1/\lambda}$ 给 $33.3$ K——$\mu^*$ 与 $Z$ 的重正化都不可省。

**边界**：$\alpha^2F$ 是输入（C）；Migdal 失效于 $\omega_D\sim\varepsilon_F$（轻元素/窄带）；Allen–Dynes 与 Eliashberg 的 $\mu^*$ 口径不同，不能直接互换——强耦合端的对表要先定截断。

**Migdal 的失效区（$\Gamma=\omega_D/\varepsilon_F$）**：$\Gamma\ll1$ 才单圈；候选材料——金刚石 $0.017$、H$_3$S $0.021$、MgB$_2$ $0.053$（单圈够）；平带材料 $0.20$、分子晶体 $0.27$（顶点修正显著）。**轻网络本身不失效**（高 $\omega$ 伴随宽带）；失效区是**窄带/平带**。轻网络的真代价是 $\lambda=C(D/t)^2$ 与 $N(0)=c_N/t$ 的双重压制：高 $\omega$（大 $t$）同时压低 $\lambda$ 与 $N(0)$——高 $\omega$ 与高 $\lambda$ 在同一个谱里竞争。

### §5.4 多带与界面：判决量是净带间耦合

两个带（两种金属）的线性化能隙方程写成矩阵（模型，I）：

$$
\Delta_a=\sum_b(\lambda_{ab}-\mu^*_{ab})\,L_{ab}(T)\,\Delta_b .
\tag{5.4}
$$

$N$ 个简并带、带内 $\lambda_0$、带间 $\lambda_{12}$ 时，最大本征值

$$
\lambda_{\max}=\lambda_0+(N-1)\lambda_{12}
\tag{5.5}
$$

——带间耦合**建设性相加**；库仑端对应地给 $\lambda_{\rm eff}=\lambda_0-\mu^*_0+(N-1)(\lambda_{12}-\mu^*_{12})$。**判决量是 $\lambda_{12}-\mu^*_{12}$**，不是 $\lambda_{12}$ 本身。带边错开 $\delta$ 时核变成 $L_{12}(T,\delta)$，$\delta\to0$ 回到 (5.5)，$\delta$ 大回到单带。

**边界**：多带的矩阵形式是模型（I）；$\lambda_{12},\mu^*_{12}$ 是具名条件（C）——这是分层设计路线唯一的判决量。

**净耦合的判据（对称两带）**：$\lambda_{\rm eff}=(\lambda_0-\mu^*_0)+(\lambda_1-\mu^*_1)$；反对称模为 $(\lambda_0-\mu^*_0)-(\lambda_1-\mu^*_1)$。界面共享声子给

$$
\lambda_{12}=N(0)\frac{g_1g_2}{M\omega_I^2},\qquad
\mu^*_{12}=\frac{\mu_{12}}{1+\mu_{12}\ln L},
\tag{5.12}
$$

$T_c$ 的增强条件是 $\lambda_{12}>\mu^*_{12}$（净带间为正）；两者同量级时增强消失、只剩带内。**杠杆**：$\lambda_{\rm eff}$ 从 $0.40$ 到 $0.55$，$T_c$（AD，$\omega_{\log}=1000$ K）从 $4.2$ 到 $17.3$ K。

### §5.5 $\lambda$ 的结构起源：$C(D/t)^2$

$\lambda$ 不是自由参数。取 $N(0)=c_N/t$（每带）、$D=\alpha t$（形变势）、$k_F=\kappa/a$、$M\omega^2=K=t/a^2$，代入电声 $\lambda=N(0)\langle I^2\rangle/(M\langle\omega^2\rangle)$：

$$
\lambda=c_N\kappa^2\alpha^2=C\Bigl(\frac{D}{t}\Bigr)^2,
\tag{5.6}
$$

$t,a,M$ **全部约去**——$\lambda$ 只依赖无量纲比 $D/t$ 与填充。**自然大小**：$D\sim t$ 给 $\lambda\sim C$，$C\sim1$–$10$；故"$\lambda\sim O(1)$"是结构使然，常温窗口要的 $\lambda\sim2$–$5$ 是分布尾端（材料数据的 $\lambda$ 中位 $0.465$、$>2$ 占 $12.4\%$——数据在 Zb072 的材料表外，是 C）。

**读法**：找常温材料等价于找 **$D/t\gtrsim1$ 的舞台**——形变势与带宽同量级、且谱在带边（van Hove 抬高 $N(0)$）。这是比"找强耦合"更具体的判据。

### §5.6 二维：预成对 BEC 与 BKT

另一条路线不走 BCS 的弱耦合：强 Fröhlich 耦合（$\alpha\sim3$–$5$）下两个电子预成对（双极化子），对气的 BEC 温度

$$
k_BT_{\rm BEC}=3.31\,\frac{\hbar^2n^{2/3}}{m^{**}},
\tag{5.7}
$$

$n\sim10^{21}\,{\rm cm}^{-3}$、$m^{**}\sim2m_e$ 给 $\sim650$ K（量级）。二维层状体系里对应的是 BKT：$T_{\rm BKT}=\frac{\pi}{2}\rho_s$（相位刚度 $\rho_s$）。

**边界**：双极化子的稳定性要 Fröhlich 吸引压过库仑排斥（介电屏蔽足够强）；(5.7) 是对质量与密度的函数，$m^{**}$ 是 C；BKT 是二维的对应物（I）。这条路线与 BCS 路线**不互相加强**：一条要弱耦合的谱边，一条要强耦合的局域对。

**完整色散（§5.7 的晶格和）**：两支都进 $\omega_{\log}$——声学支（$\omega\to0$ 当 $\mathbf q\to0$）拉低 $\omega_{\log}$，这是"轻元素高 $\omega$"的另一半代价。1D 双原子链核验（$m_1=1,m_2=2,k=1$）：声学 $0$–$1.0$、光学 $1.414$–$1.732$、带隙 $1.732$、$\omega_{\log}=0.844$。

**BKT 的相位刚度**：$k_BT_{\rm BKT}=\frac{\pi}{2}\rho_s$——二维候选的 $T_c$ 是超流密度 $\rho_s$ 的**线性**函数（不是 $\Delta$ 的指数函数）；$\rho_s$ 由层间耦合与膜厚定（C）；BKT 假设膜厚 $\ll$ 穿透深度，三维/层状要 crossover。

**双极化子的质量灵敏度**：$m^{**}=2/3/4.5/6\,m_e$ 在 $n=10^{21}\ \mathrm{cm^{-3}}$ 下给 $1463/976/650/488$ K——质量从 $2$ 到 $6\,m_e$ 掉 $3$ 倍，轻双极化子（$2$–$3\,m_e$）才在千 K 量级。**稳定性**：Fröhlich 吸引压过库仑（$\varepsilon_\infty/\varepsilon_0$ 大、$\alpha\gtrsim3$–$5$）；两支不稳定必须写明——无序局域化与高浓度相分离。

### §5.7 从结构到 $\lambda$：声子谱与电声矩阵元（材料学的桥）

前六节把 $T_c$ 写成 $(\lambda,\omega_{\log})$ 的函数；这两个量**从材料结构来**。桥分三件：

**(a) 声子谱**：图的动力学矩阵

$$
D_{ij}(\mathbf q)=\frac{1}{\sqrt{m_i m_j}}\sum_{\rm cell}\Phi_{ij}e^{i\mathbf q\cdot\mathbf R},
\tag{5.8}
$$

力常数 $\Phi_{ij}$ 是键能对键长的二阶导。对角化给声学支与光学支；$\omega_{\log}=\exp\langle\ln\omega\rangle$ 由谱形定。**化学接口**：键强（Zc034 的边权）→ $\Phi$；sp$^3$ 碳／C–N 的高 $\omega$ 来自高回复力。

**(b) 电子结构（多带/轨道）**：每个顶点带一组轨道 $\alpha$，

$$
H_{\alpha\beta}(\mathbf k)=\varepsilon_\alpha\delta_{\alpha\beta}
+\sum_{\boldsymbol\delta}t_{\alpha\beta}e^{i\mathbf k\cdot\boldsymbol\delta},
\tag{5.10}
$$

对角化给各带；填充给 $k_F$ 与费米面；$N(0)$ 按轨道权重分解（partial DOS）。单带 $E=\varepsilon-t\mu(\mathbf k)$（Zc034 的 (2.2)）是 $1\times1$ 特例。**轨道取舍**：轻网络的 sp 带边（高 $\omega$、低 DOS）、过渡金属的 d 带心（高 DOS、低 $\omega$）、界面把两者分区靠 $\lambda_{12}$（§5.4）。

**(c) 电声矩阵元（形变势的结构）**：

$$
g_{ij}(\mathbf q)=\langle i|\,\partial V/\partial Q_{\mathbf q}\,|j\rangle,\qquad
D=\frac{\partial E}{\partial(\delta R/R_0)}\sim\beta R_0t,\qquad
\lambda=N(0)\frac{\langle g^2\rangle}{M\langle\omega^2\rangle}
=C\Bigl(\frac{D}{t}\Bigr)^2
\tag{5.9}
$$

$\beta=-\partial\ln t/\partial R$ 是跳跃的衰减率；$g=D/\sqrt{2M\omega}$。**同一根键的两个面**：力常数 $\Phi=E_b''(R_0)$（声子）与衰减率 $\beta$（形变势）粗关系 $\Phi\sim\beta^2D_b$——强键同时给高 $\omega$ 与大 $D$。量级：$D\approx5.8$ eV（C–C）、$\approx5$ eV（d 带）。

**材料类的取舍**（用 (5.8)–(5.9) 读）：

| 类 | $\omega$ | $N(0)$ | $\lambda$ 的瓶颈 |
|:--|:--|:--|:--|
| 轻网络（金刚石、碳氮化物） | 高 | 低 | 高 $\omega$ 但 $N(0)$ 小 |
| 重金属（W、Mo） | 低 | 高 | 高 $N(0)$ 但软（$\lambda$ 上界低） |
| 界面（轻网络＋重金属） | 局域模 $K_I>2K$ | 共享 | 高 $\omega$ 与高 $N(0)$ 分区，靠 $\lambda_{12}$ 相加 |

**边界**：$\Phi_{ij}$、$g_{ij}$、$D$ 的具体值是 C（键能数据/第一性）；本库推的是**结构–耦合的标度与形式**（(5.8)–(5.9)），不是具体材料的数值。$\lambda_{12}-\mu^*_{12}$ 仍是判决量（§5.4）。

**界面电荷转移**：两位点混合（$\varepsilon_A$、$\varepsilon_B$、$t$）给 $\delta n\approx2(t/\Delta)^2$（$\Delta=|\varepsilon_A-\varepsilon_B|$），电子向更深的带转移；$D$ 的符号由填充定（成键支与体材料同号、反键/带顶反号）。**化学判据**：$\varepsilon$ 差（电负性/功函数的代理）定方向，$t$（$s$–$d$ 杂化）定放大；$\lambda=C(D/t)^2$ 随有效 $D$ 改。模型核验：$\Delta=3$、$t=1$ 给 $\delta n=0.168$；$t=2$ 给 $0.400$。

## §6 有限图阈值与 d-wave

**有限图**：连续极限的三条件（常数 DOS、尖锐 cutoff、$K\to\infty$）都是 C／I；有限谱没有连续费米面，"任意弱吸引"不成立，只有 $V>V_c$（§3.1）。

**d-wave**：把 Zb063 的阈值公式接到方格环面的 d-wave 通道：

$$
\lambda_d(\mu)=\frac1{N_k}\sum_k\frac{g_k^2}{2\lvert\varepsilon_k-\mu\rvert},\qquad
g_k=\cos k_x-\cos k_y,\qquad V_c=\frac1{\lambda_d}.
\tag{6.1}
$$

$4\times4$ 与 $6\times6$ 环面的 $\lambda_d$ 与 OSC 数据集的 $4\times4$ 精确对角化 d-wave 关联的秩相关为 $-0.80$（Zb073 (0.2)）——**形状对上**，强度仍是输入。

---

## §6.5 热力学位置（Zb059）

$T_c$ 是**条件层**的量：给定 $H$ 与状态族，有限维定理给出 $\Delta(T)$ 与 $T_c$（Zb059 条件层）。**构造层**（真正的相变、热力学极限）在库内不成立——账本熵只按 $O(\ln L)$ 增长、有限维配分函数是有限个指数之和（Zb059 §4）。故 $T_c$ 的方程是**条件构造（I）**，不是相变定理；它与"热力学极限下的相变"是两层对象。

## §7 记账

| 项 | 类别 | 说明 |
|:--|:--|:--|
| 舞台谱 $\varepsilon_k$ | 导出 | Zb005 定理 1.2 |
| DOS 与 van Hove | 导出 | Zb072 命题 11.2 |
| 能隙闭式 $\omega_D/\sinh(1/\lambda)$ | 导出（给定 $\lambda,\omega_D$） | Zb037 定理 2.2 |
| $T_c$ 方程与形状 | 导出（给定 $V$） | Zb072 §11 |
| 前因子 $1.1339$ | 导出（积分常数） | Zb072 命题 11.3′ |
| 有限图阈值 $V_c$ | 导出 | Zb063 定理 2.2 |
| d-wave $V_c=1/\lambda_d$ | 导出（形状）；强度 C | Zb073 |
| Allen–Dynes 强耦合 (5.1) | 导出（给定 $\lambda,\omega_{\log},\mu^*$） | Zb072 命题 11.5 |
| $\mu^*$ 的几何复合 (5.2)–(5.3) | 导出 | Zb072 命题 11.8–11.13 |
| 多带 $\lambda$ 矩阵与净耦合 (5.4)–(5.5) | 模型（I）；$\lambda_{12},\mu^*_{12}$＝C | §5.4 |
| $\lambda=C(D/t)^2$ (5.6) | 导出（标度） | §5.5 |
| 二维 BEC/BKT (5.7) | 量级（$m^{**}$＝C） | §5.6 |
| 声子谱 $D_{ij}(\mathbf q)$ (5.8) | 形式（$\Phi$＝C） | §5.7 |
| 电声矩阵元与 $\lambda$ (5.9) | 标度（$g$＝C） | §5.7 |
| 配对强度 $\lambda$、$\omega_D$ | **C（声子机制）** | 表外 |

---

## §8 复跑

```bash
cd /Users/oygb/Downloads/Zero261114
# 舞台谱与 DOS（一维/三维立方格）
python3 - <<'PY'
import numpy as np
# 3D 立方格 k 网格的 DOS（高斯平滑）
n=60; ks=np.linspace(-np.pi,np.pi,n); K=np.stack(np.meshgrid(ks,ks,ks,indexing='ij'),-1).reshape(-1,3)
lam=4*(np.sin(K[...,0]/2)**2+np.sin(K[...,1]/2)**2+np.sin(K[...,2]/2)**2)
print("lambda range",lam.min(),lam.max())
PY
```

**核对数**：$N(0)=0.164055$、带边 $N(-5.996)=0.002243$（Zb072）；$T_c$ 弱耦合比值 $1.0003$；$V_c=12/11$（$K=3$）；$1.1339=2e^\gamma/\pi$。
