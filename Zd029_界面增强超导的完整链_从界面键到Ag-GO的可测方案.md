# Zd029 · 界面增强超导的完整链：从界面键到 Ag/GO 的可测方案

> 篇号：Zd029
> 状态：正式篇（设计篇）
> 前置：Zd031（$\lambda$ 的收敛定义：相对位移与每原胞归一）、Zd030（化学键的 Zero 骨架：键级→键深→力常数→界面模）、Zd013（界面局域模）、Zd018（slab）、Zd020（形变势）、Zd021（通道分解）、Zd023（全谱 $T_c$）、Zd024（$D_I$ 从结构来）、Zd025（候选排序）、Zd026（$N_B$）、Zd027（界面配对的宇称）、Zd028（超晶格几何）、Zb005（舞台谱）、Zb037（库珀对能隙）、Zb072 §11（$T_c$ 与 Allen–Dynes）、Zb073（配对通道）
> 关联脚本：`src/interface_di.py`、`src/interface_scan.py`、`src/dband_dos.py`、`src/electroplate_tc.py`、`src/tc_error_budget.py`、`src/verify_chain_ag.py`、`src/interface_lambda.py`
> 数据：`data/interface_di.json`、`data/interface_scan.json`、`data/dband_dos.json`、`data/electroplate_tc.json`、`data/tc_error_budget.json`、`data/interface_lambda.json`
> 登记日期：2026-11-23

## 摘要

界面增强超导的链条到本篇收成一条可算、可测的线：

$$
\text{界面键}\ (R_0,\kappa,t_0)\ \Rightarrow\ D_I=n_It_I\ \Rightarrow\ N_B\ \Rightarrow\
\lambda=KN_BD_I^2\ \Rightarrow\ \omega_I\ \Rightarrow\ T_c^{\rm AD},\ T_c^{\rm full}.
\tag{0.1}
$$

**五条结论**：

1. **$D_I$ 从结构来**（Zd024 的链）：C–Ag 的 $n_I=5.03$、$t_I=1.72\ \mathrm{eV}$ ⟹ $D_I=8.67\ \mathrm{eV}$；五个 C–M 键给 $8.9$–$12.1\ \mathrm{eV}$。
2. **$N_B$ 由填充定**（Zd026）：$d$ 带未满的（Ni/Co/Pt/W/Mo）$N_B=1.3$–$5.1\ \mathrm{eV^{-1}}$；$d^{10}$ 满带的（Cu/Ag/Au/Pd）只有 $s$ 带的下限 $N_B=1.5/(2E_F)$。
3. **$\lambda$ 的每原胞定义**（Zd031）：耦合算符取两侧原子的相对位移、归一取每原胞，slab 给 $\lambda/{\rm 胞}=0.6420$（C–W）、$K=8.18\times10^{-3}\ \mathrm{eV^{-1}}$；Ag/GO 的单模 $\lambda_1=0.0600$，故 $\lambda=0.0600M_{\rm eff}$（§5）。
4. **界面模是"键的伸缩"，不是石墨烯 $G$ 模**：由 Zd030 的链（键级→键深→力常数）C–Ag 给 $\omega_I=2151$–$2351\ \mathrm K$；石墨烯 $G$ 模（$2273\ \mathrm K$）是面内 C–C 振动，不调制 Ag–C 键长。
5. **能给的数**：$D_I=8.67\ \mathrm{eV}$、$E_F=5.49\ \mathrm{eV}$、$N_B=0.1366$、$\omega_I=2151$–$2351\ \mathrm{K}$（$p=0.69$–$0.82$、$\kappa=1.30$、$a=2.27\ \mathrm{\AA^{-1}}$）、$\mu^*=0.096$（命题 11.13）、$\lambda_1=0.0600$；$T_c=0$（$M_{\rm eff}\le3$）、$8.9\ \mathrm K$（$6$）、$65\ \mathrm K$（$10$）、$101\ \mathrm K$（$12$）、$204\ \mathrm K$（$18$）（§5）。

**一条判定**：链上每一环都已分档并核验；$K$ 的收敛定义由 Zd031 式 (0.1) 给出（相对位移＋每原胞归一）。Ag/GO 的 $T_c$ 由 $M_{\rm eff}$ 定：单层 GO 的 $1$–$2$ 给 $T_c=0$，$M_{\rm eff}\ge11$ 才到液氮（§5、Zd031 §5）。

---

## §1 链的骨架

$$
\boxed{\begin{aligned}
&R_0=r_{\rm C}+r_{\rm M},\quad \kappa=\tfrac12(\kappa_{\rm C}+\kappa_{\rm M}),\quad n_I=\kappa R_0-1,\\
&t_I=\sqrt{t_{\rm C}(R_0)\,t_{\rm M}(R_0)},\quad D_I=n_It_I,\\
&N_B:\ \text{金属的 }d\text{ 带在 }E_F\text{ 的每自旋态密度（}d^{10}\text{ 取 }s\text{ 带底线）},\\
&\lambda=K\,N_B\,D_I^2,\quad K=8.18\times10^{-3}\ (\text{每原胞标定, Zd031}),\\
&\omega_I=\sqrt{\Phi/\mu},\quad \Phi=2D a^2,\quad D=\kappa\cdot2p\lvert\beta\rvert\ (\text{Zd030}),\\
&T_c:\ \text{Zb072 命题 11.5 式 (11.4) 的 Allen–Dynes 形式，}\mu^*\text{ 由命题 11.13 导出}.
\end{aligned}}
\tag{1.1}
$$

**输入分档**：$R_0$、$\kappa$、$t_0$（C）；$\mu^*$（F，Ag 的 $a$、$M$）；$K$ 由 Zd031 的 slab 标定（导出）；$E_F$ 由晶格常数与价电子数导出（源 F）；$N_B$、$p$、$a$、$\omega_I$、$T_c$ 是导出。

**为什么是这条链**：Zb037 给能隙、Zb072 §11 给 $T_c$ 的形状，但**声子机制的两个量**（$\lambda$、$\omega_{\log}$）在材料里没有来路——Zd020–Zd026 补的就是这两个量的结构来源：$\lambda$ 从 $D_I$ 与 $N_B$ 来，$\omega_{\log}$ 从界面键的曲率来。

---

## §2 界面键的形变势

> **命题 2.1（$D_I=n_It_I$）.** 界面的跳跃 $t$ 随键长按 $t=A R^{-1}e^{-\kappa R}$ 变，则形变势
> $$D_I=-\frac{\partial t}{\partial\ln R}=(\kappa R-1)\,t=n_I\,t .
$$

*证明.* 对 $\ln R$ 求导：$\partial\ln t/\partial\ln R=-1-\kappa R$，故 $t=A R^{-1}e^{-\kappa R}$ 的指数为 $n_I=\kappa R-1$（取 $1/r$ 势的尾部与 $R^{-1}$ 归一，Zb042）。$\blacksquare$

**核验（同核键）**：同一形式复现经验指数——C–C 给 $n=3.73$（经验 $4$）、W–W 给 $5.37$（经验 $5$）。

**五个 C–M 键**（Zd025 的表）：

| 键 | $R_0$ (Å) | $n_I$ | $t_I$ (eV) | $D_I$ (eV) |
|:--|--:|--:|--:|--:|
| C–W | $2.07$ | $4.58$ | $1.93$ | $8.86$ |
| C–Ta | $2.11$ | $4.63$ | $2.12$ | $9.83$ |
| C–Hf | $2.21$ | $4.86$ | $2.50$ | $12.14$ |
| C–Nb | $2.11$ | $4.48$ | $2.17$ | $9.73$ |
| C–Mo | $2.06$ | $4.40$ | $2.10$ | $9.24$ |
| **C–Ag** | $2.22$ | $5.03$ | $1.72$ | $8.67$ |

**读法**：$D_I$ 随 $R_0$ 涨（$n_I$ 与 $t_I$ 都随键长涨）。C–Ag 的 $8.67\ \mathrm{eV}$ 与 C–W 的 $8.86\ \mathrm{eV}$ 几乎相同——$D_I$ 不是选金属的主要杠杆。

---

## §3 $N_B$ 与 $\lambda$

> **命题 3.1（$d^{10}$ 金属的 $N_B$ 底线）.** $d$ 带满的金属，$E_F$ 在 $s$ 带；每原子一个 $s$ 电子的自由电子每自旋态密度
> $$N_B=\frac{3n}{4E_F}=\frac{3}{4E_F}\qquad(n=1).$$

*证明.* 自由电子总态密度 $D(E)=\frac{3n}{2E_F}\sqrt{E/E_F}$；在 $E_F$ 处 $D=3n/(2E_F)$，每自旋为其半。$\blacksquare$

**核验**：$E_F$ 由 Ag 的晶格常数（$4.09\ \mathrm{\AA}$）与价电子数（$Z_v=1$）导出——$n=4/a^3=5.846\times10^{28}\ \mathrm{m^{-3}}$、$E_F=5.49\ \mathrm{eV}$ ⟹ $N_B=0.1366\ \mathrm{eV^{-1}}$。紧束 fcc $s$ 带半满给 $N(E_F)=0.1383/t$，形态一致。

**$\lambda$ 的标定**（Zd031 命题 3.1）：$\lambda/{\rm 胞}=KN_BD_I^2$，$K=8.18\times10^{-3}\ \mathrm{eV^{-1}}$——由 slab 的 C–W 点（$D_I=8.86$、$N_B=1$、$\lambda/{\rm 胞}=0.6420$）定；C–Ag 给 $7.85\times10^{-3}$（差 $4\%$）。

**核验（Ag/GO）**：$K$ 直乘给 $0.084$ 是同类频率（$\omega\approx960\ \mathrm K$）的对照；Ag/GO 的 $\omega_I=2250\ \mathrm K$、$\mu=3.86$ amu 与 slab 不同，按单模公式（§4.1、Zd031 命题 4.1）给 $\lambda_1=0.0600$，$M_{\rm eff}$ 个模给 $\lambda=0.0600M_{\rm eff}$（§4）。

---

## §4 界面模与 $T_c$

> **命题 4.1（界面模频率）.** 界面键的伸缩频率由力常数与约化质量定（Zd030 §4）：
> $$\Phi=E_b''(R_0)=2Da^2,\qquad \omega_I=\frac{1}{2\pi c}\sqrt{\Phi/\mu},$$
> $D$ 是键深、$a$ 是键程、$\mu$ 是两原子的约化质量（Zc038 命题 6.4 给碳的质量份额 $m_C/\nu$）。

**核验（C–Ag）**：$D=3.1$–$3.7\ \mathrm{eV}$、$a=2.27\ \mathrm{\AA^{-1}}$、$\mu=3.86$ amu 给 $\Phi=508$–$607\ \mathrm{N/m}$、$\omega_I=2151$–$2351\ \mathrm K$（§4.3）。

**读法**：界面模是**键的伸缩**（$\sim2000\ \mathrm K$），不是石墨烯的 $G$ 模（$2273\ \mathrm K$）——后者是面内 C–C 振动，不改变 Ag–C 键长。

**$T_c$**（Zb072 命题 11.5 式 (11.4) 的 Allen–Dynes 与 Zd022 的全谱求解器）：

| $M_{\rm eff}$ | $\lambda$ | $T_c^{\rm AD}$ (K) | $T_c^{\rm full}$ (K) |
|--:|--:|--:|--:|
| $1$ | $0.060$ | 无解 | $0$ |
| $2$ | $0.120$ | $0.0$ | $0$ |
| $3$ | $0.180$ | $0.0$ | $0$ |
| $6$ | $0.361$ | $5.5$ | $8.9$ |
| $10$ | $0.601$ | $53.8$ | $65.0$ |
| $12$ | $0.721$ | $86.5$ | $101.3$ |
| $18$ | $1.081$ | $178.5$ | $204.2$ |

**读法（三条）**：

1. **$\mu^*=0.096$ 是导出的**：Zb072 命题 11.13 的闭式，Ag 的 $a=4.09\ \mathrm{\AA}$、$M=107.87$ amu 给 $\mu=0.284$、$\ln(\varepsilon_F/\omega_D)=6.88$。
2. **全谱与 AD 差 $10\%$–$60\%$**：$\lambda=0.36$ 时 $8.9/5.5=1.6$，$\lambda=0.96$ 时 $1.15$；Zd022 的谱形效应 $\pm3\%$ 是相对 Debye 基线的，不是相对 AD 的（Zd031 §4.3）。
3. **$T_c$ 由 $M_{\rm eff}$ 定**：单层 GO 的 $M_{\rm eff}=1$–$2$ 给 $T_c=0$；$M_{\rm eff}\ge11$ 才到液氮（Zd031 §5）。



---

## §4.2 界面模的约化质量

若取**整原子**约化质量，$\mu_I=m_{\rm CAg}=10.80$ amu。Zc038 命题 6.4 的价闭合（$\sum_jA_{ij}+n_i=4$）给"一个碳参与 $\nu$ 个键"，把碳的质量份额读成 $m_C/\nu$ 是**结构选择（I）**——命题 6.4 本身只给价数，不给质量份额。

**三条取法**：

| 质量模型 | 碳份额 (amu) | $\mu_I$ (amu) |
|:--|--:|--:|
| 整原子 | $12.00$ | $10.80$ |
| 界面键份额 $3/4$ | $9.00$ | $8.31$ |
| 价加权 $m_C/\nu$（$\nu=3$） | $4.00$ | $3.86$ |

**为什么不能拿 Raman 反解来定它**：C–C 的 $a$ 是用 $\mu=m_C/2$ 与 $\omega=1332\ \mathrm{cm^{-1}}$ 反解出来的（Zd030 推论 4.2）；再用同一个 $a$ 反解 $\mu$，必然回到 $6.0$。**这是恒等式，不是核验。**

**取值与不确定度**：取价加权 $\mu=3.86$ amu（与 $m_C/\nu$ 的价闭合一致）。它的不确定度**不由 Raman 给**，而由"$4d^{10}$ 是否记芯"这类价结构判断给：

$$
\mu\in[3.86,\ 10.80]\ \mathrm{amu}\quad(\text{三取法全覆盖})
\ \Longrightarrow\ \omega_I:\ 2250\to1345\ \mathrm K\ (-40\%).
$$

**分档**：$m_C$、$m_M$ 是源（F）；"份额取 $m_C/\nu$"是结构选择（I）。

## §4.3 键深→力常数→界面模（Zc036 定理 1.1）

§4.2 用"键的曲率 $K_I$"作输入，且三条质量取法给宽带。Zc036 ≥ 定理 1.1 给了一条**把键深归约到跳跃**的闭式：

$$D_{ij}=2p_{ij}\lvert\beta_{ij}\rvert_0,\qquad \Phi=2Da^2\ (\text{Morse}),\qquad \omega=\sqrt{\Phi/\mu}.$$

（Zc036 定理 1.1 与定理 1.2：拉伸一条键只通过它自己的 $\Delta\beta$ 改变能量，且一阶导精确为 $2p_{ij}$。）

**关键区分**：$D_I=n_It_I=8.65\ \mathrm{eV}$（Zd024）是**形变势**，不是键深；Morse 里 $\Phi=2Da^2$、而 $D_I\approx n\cdot D$。

**$p$ 的计算**（Zc036 定义 1.1；碳骨架取化学合法的图，Ag 接在二配位碳上）：

| 图 | C 数 | 边数 | $p_{\rm C{-}Ag}$ |
|:--|--:|--:|--:|
| 萘型 C$_{10}$（两环共享一条边） | $10$ | $12$ | $0.688$ |
| 扶手椅蜂窝 $2\times2$ | $8$ | $9$ | $0.712$ |
| 扶手椅蜂窝 $3\times3$ | $18$ | $22$ | $0.802$ |
| 扶手椅蜂窝 $4\times4$ | $32$ | $41$ | $0.822$ |

**读法**：$p$ 随片长单调升（$0.712\to0.822$），**未收敛**——小片与大片给不同的值，缺一个极限。故 $p$ 的带取全样本 $[0.69,0.82]$（$\pm10\%$），对应 $\omega_I\in[2151,2351]\ \mathrm K$。

**边界**：图的形状（萘型／蜂窝、Ag 的落位）是结构选择（I）；悬键未钝化，边缘态会影响 $p$。$a=n/R_0$ 是结构选择（I，C–C 核验差 $3.9\%$）；$t_I$ 是 Zd024 的导出。

**四项输入的修窄**（Zd030 §5 给全部依据；`src/narrow_four.py`）：

| 输入 | 修窄后 | 依据 | 档位 |
|:--|:--|:--|:--|
| $E_F$ | $5.49\ \mathrm{eV}$ | Ag 的晶格常数 $4.09\ \mathrm{\AA}$ 与 $Z_v=1$ ⟹ 自由电子 $E_F$ | 导出（源 F） |
| $p_{\rm C{-}Ag}$ | $0.69$–$0.82$ | Zc036 定义 1.1 的谱计算；随片长升，未收敛 | 导出（图 I） |
| $\kappa$ | $1.30$ | $l=(Z_v-d_v)/2=0$（Ag 的 $4d^{10}$ 记芯） | I |
| $a$ | $2.27\ \mathrm{\AA^{-1}}$ | $a=n/R_0$；C–C 核验 $2.42$ vs $2.33$ | I（支持） |

合起来：

$$
D=\kappa\cdot2p\lvert\beta\rvert=3.1\text{–}3.7\ \mathrm{eV},\quad \Phi=508\text{–}607\ \mathrm{N/m},\quad \omega_I=2151\text{–}2351\ \mathrm K .
$$

$$N_B=\frac{3}{4E_F}=0.1366\ \mathrm{eV^{-1}},\qquad \lambda=KN_BD_I^2 .$$

**读法（两条）**：①$\omega_I\in[2151,2351]\ \mathrm K$、$N_B=0.1366$、$D_I=8.67\ \mathrm{eV}$ 三个数已定；②$\lambda$ 挂在 $K$ 上，而 $K$ 的口径未定（§5），故 $\lambda$ 与 $T_c$ 的绝对数不给。

**边界**：图的形状（带＋桥接）是结构选择（I）；C–C 与 C–Ag 用同一 Hückel 标度（$\beta=1$）；Ag 的 $s$ 电子不计入骨架。


---

## §4.5 对照案例：FeSe/SrTiO$_3$

**事实（F，文献值）**：体相 FeSe 的 $T_c=8\ \mathrm K$；单层长在 SrTiO$_3$ 上 $T_c=65\ \mathrm K$（有 $109\ \mathrm K$ 的报道）；界面耦合的声子是 STO 的 LO 模，约 $90\ \mathrm{meV}=1045\ \mathrm K$。

**反解 $\lambda$**（Zb072 命题 11.5 式 (11.4) 的 Allen–Dynes 形式，给定 $T_c$ 与 $\omega$ 求 $\lambda$）：

| 案例 | $T_c$ (K) | $\omega$ (K) | $\lambda_{\rm req}$（$\mu^*=0.096$） | $\lambda_{\rm req}$（$\mu^*=0.20$） |
|:--|--:|--:|--:|--:|
| 体相 FeSe | $8$ | $250$ | $0.67$ | $0.93$ |
| 单层 FeSe/STO | $65$ | $1045$ | $0.92$ | $1.26$ |
| 单层（$109\ \mathrm K$ 报道） | $109$ | $1045$ | $1.36$ | $1.87$ |

**与 Ag/GO 的对照**：Ag/GO 的 $\omega_I\approx2250\ \mathrm K$ 是 FeSe/STO（$1045\ \mathrm K$）的 $2.2$ 倍。**同样的 $\lambda$ 下 $T_c\propto\omega_{\log}$**，故若 Ag/GO 的 $\lambda$ 也到 FeSe/STO 量级（$\lambda=1.0$），$\omega\approx2250\ \mathrm K$ 给 $T_c^{\rm AD}=160\ \mathrm K$、$T_c^{\rm full}=171\ \mathrm K$；但 $\lambda=1.0$ 要 $M_{\rm eff}=16.7$（Zd031 §4）。

**通道检查**（收敛口径，Zd038 §2）：把 Fe–O 界面当**短程键通道**给 $D_I=4.03\ \mathrm{eV}$、$N_B({\rm Fe})=1.29$ ⟹ $\lambda=0.17$——比反解值（$0.92$）低 $5$ 倍。故 FeSe/STO 的增强**不是**键伸长机制，而是极性氧化物 LO 声子的长程（Fröhlich 型）耦合；本链的 $D_I$ 通道不是它的描述。

**读法**：FeSe/STO 给这条路线一个**经验锚**——$\omega\approx1000\ \mathrm K$ 的界面声子，$\lambda\approx1$ 给 $65\ \mathrm K$、$\lambda\approx1.5$–$1.9$ 给 $109\ \mathrm K$。Ag/GO 的 $\omega$ 是这条锚的近两倍（$2250$ 对 $1045\ \mathrm K$），故同样的 $\lambda$ 给近两倍的 $T_c$。**这个倍数只依赖 $\omega$，不依赖 $K$。**

---

## §5 $\lambda$ 的收敛定义

旧标定的 $K=0.166$ 是从 slab 的 $\lambda=13.03$（$N_x=4$ 超胞总和）反推的。Zd031 给两条修正：耦合算符取**相对位移** $g_b=(D_I/R_0)(u_M-u_C)\cdot\hat n$，归一取**每原胞** $g_\nu=(1/\sqrt{N_c})\sum_b g_{b,\nu}$。

**收敛**（C–W，$D_I=8.86\ \mathrm{eV}$、$N_B=1$）：

| $N_x$ | $1$ | $2$ | $3$ | $4$ | $5$ | $6$ |
|:--|--:|--:|--:|--:|--:|--:|
| $\lambda/{\rm 胞}$ | $0.64201$ | $0.64201$ | $0.64201$ | $0.64201$ | $0.64201$ | $0.64201$ |

$N_z=8$–$24$ 同样给 $0.64201$。旧的 $\ln N_x$ 发散与反向发散都消失（Zd031 §2.3）。

**$K$**：$\lambda/{\rm 胞}=KN_BD_I^2$ 给 $K=8.18\times10^{-3}\ \mathrm{eV^{-1}}$（C–W）、$7.85\times10^{-3}$（C–Ag）。旧 $K=0.166$ 的比值是 $20.3=N_c\times1.27$（$N_c=16$ 是未除的原胞数，$1.27$ 是算符差）。

**Ag/GO 的 $\lambda$**：单模 $\lambda_1=0.0600$；$M_{\rm eff}$ 个模给 $0.0600M_{\rm eff}$。$M_{\rm eff}=1$–$2$（单层/双层 GO）给 $\lambda=0.06$–$0.12$、$T_c=0$；$M_{\rm eff}=6$ 给 $\lambda=0.36$、$T_c=8.9\ \mathrm K$；$M_{\rm eff}=11$ 给 $T_c=77\ \mathrm K$（§4 表、Zd031 §5）。

**误差带**：$D_I\in[2.4,20.4]\ \mathrm{eV}$、$\mu\in[3.86,10.80]$ amu、$\omega_I\in[1345,2250]\ \mathrm K$、$N_B\in[0.083,0.15]$ 的 $60$ 个组合给 $\lambda\in[0.0010,1.0211]$、中位 $0.0559$；中位组合给 $T_c=0$，最大角点（$D_I=20.4$、$\omega=1345\ \mathrm K$）给 $T_c^{\rm full}=113\ \mathrm K$。

## §6 可测方案：Ag/GO ＋ 干冰

$T_c$ 的两个来源都要在实验里分辨，故判据按"冷源覆盖"写，不按某一个 $T_c$ 值写。

### §6.1 几何

$$\xi=\frac{\hbar v_F}{\pi\Delta},\quad \Delta=1.76k_BT_c .$$

$T_c\in[8.9,65]\ \mathrm K$（$M_{\rm eff}=6$–$10$）⟹ $\xi=28$–$206\ \mathrm{nm}$（$2\xi=56$–$412\ \mathrm{nm}$）。银膜取 $20$–$100\ \mathrm{nm}$（$\lesssim2\xi$），方阻目标 $0.4$–$2.0\ \Omega/\square$（含薄膜有效电阻率 $2.5\rho_{\rm bulk}$，C）。

### §6.2 制样

1. **电解银**：AgNO₃ $10\ \mathrm{g/L}$ ＋酒石酸钾钠 $30\ \mathrm{g/L}$，pH 8.5–9.5，$0.5$–$1.0\ \mathrm V$、$0.5$–$2\ \mathrm{mA/cm^2}$；厚度由电量定 $t[\mathrm{nm}]\approx1.07\,Q[\mathrm{mC/cm^2}]$；
2. **碳侧**：氧化石墨烯滴涂，维生素 C $80\ ^\circ\mathrm C$ 还原；
3. **四端**：银浆触点，恒流＋换向。

### §6.3 判据

> **判据 6.1（界面增强的可测判据）.** 四条同时成立：
> 1. **$R(77\ \mathrm K)/R(300\ \mathrm K)<10^{-2}$**（液氮，四端、换向平均）——覆盖 $T_c\ge77\ \mathrm K$ 的一支（$M_{\rm eff}\ge11$）；
> 2. 升温曲线在 $77$–$300\ \mathrm K$ 出现上升台阶，**台阶位置随银膜减薄而向高温移**（$T_c$ 随 $2\xi/d$ 变）；
> 3. 干冰段（$195\ \mathrm K$）的 $R$ 比值给出 $T_c<77\ \mathrm K$ 那一支的上界（$M_{\rm eff}\le10$）；
> 4. 两个对照（纯银膜、GO/玻璃）都不出现台阶。

**读法（三条）**：

1. **两个冷源各判一支**：液氮判"$T_c>77\ \mathrm K$"（$M_{\rm eff}\ge11$），干冰判"$T_c<77\ \mathrm K$"的上界（$M_{\rm eff}\le10$）；两支都在 §5 的表里出现过，所以都不能省。
2. **台阶位置是判据的一部分**：$M_{\rm eff}$ 未定，$T_c$ 的数从 $0$ 到 $101\ \mathrm K$ 都可能；但"$T_c$ 随膜厚移"这一条**不依赖 $M_{\rm eff}$**——它是界面增强的定性指纹。
3. **判据 1 是"过不过"，2–4 是"是不是界面"**；缺 2–4 的 1 不作数（可能是接触/热电势的假象，见 §7）。

## §7 边界

1. **$M_{\rm eff}$ 是结构选择（I）**：$\lambda=0.0600M_{\rm eff}$ 的 $M_{\rm eff}$ 由界面结构（层数、层间耦合）定；单层/双层 GO 给 $1$–$2$，$T_c=0$。$M_{\rm eff}\ge11$ 要强耦合多层或超晶格（Zd031 §5.2）。
2. **$t_0$ 的标定 $\pm20\%$ 是判断**：C–C 的 $2.5\ \mathrm{eV}$ 与 Ag–Ag 的 $1.0\ \mathrm{eV}$ 是标定值；$t_I$ 的几何平均是选择。
3. **$E_F$ 用自由电子**：真实 Ag 的 $s$ 带不是抛物线；紧束路线要 $t$ 的值（未定）。两者给 $N_B$ 的形态一致，绝对值有差。
4. **铁磁金属（Ni/Co/Fe）不在此列**：$s$ 波配对被自旋涨落压制（Zd020 §3 的磁通道）。
5. **宇称**：本链的配对是带内偶宇称（Zd027 命题 1.1）；跨界面奇分量的权重（$w_{A_1}=1/4$）不进本链的 $\lambda$。
6. **"模型内"**：$\omega_I$、$\mu^*$、$D_I$ 是模型数；判据 6.1 是给实验的判决条件，其中「台阶随膜厚移」不依赖 $M_{\rm eff}$。

---

## 复跑

```bash
cd /Users/oygb/Downloads/Zero261117
python3 src/interface_di.py       # D_I 的链
python3 src/dband_dos.py          # 金属的 N_B
python3 src/electroplate_tc.py    # 候选表
python3 src/tc_error_budget.py    # 预算与灵敏度
python3 src/verify_chain_ag.py    # Ag/GO 全链条独立复算
python3 src/narrow_four.py        # 四项输入修窄（E_F／p／a／κ）
python3 src/bond_chain_zd030.py   # 键级→键深→力常数（Zd030）
python3 src/interface_lambda.py   # λ 的收敛定义与 Tc 精算（Zd031）
```

**核对数**：$D_I({\rm C–Ag})=8.67\ \mathrm{eV}$；$E_F=5.49\ \mathrm{eV}$、$N_B=0.1366\ \mathrm{eV^{-1}}$；$\mu^*=0.096$；$p=0.688$–$0.822$、$\kappa=1.30$、$a=2.27\ \mathrm{\AA^{-1}}$ ⟹ $\omega_I=2151$–$2351\ \mathrm K$；$\lambda/{\rm 胞}=0.64201$、$K=8.18\times10^{-3}\ \mathrm{eV^{-1}}$；Ag/GO 的 $\lambda_1=0.0600$、$T_c=0$（$M_{\rm eff}\le3$）、$8.9\ \mathrm K$（$6$）、$65\ \mathrm K$（$10$）、$101\ \mathrm K$（$12$）、$204\ \mathrm K$（$18$）。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| §1 链 | 五步的形式 | 定义＋标定 | §1 |
| 命题 2.1 | $D_I=n_It_I$ | 定理（模型内） | Zd024 |
| 命题 3.1 | $d^{10}$ 的 $N_B$ 底线 | 定理（自由电子） | §3 |
| 命题 4.1 | $\omega_I=\sqrt{\Phi/\mu}$ | 定理（模型内） | §4 |
| §4 表 | Ag/GO 的 $T_c(M_{\rm eff})$ | 数值（全谱） | 脚本 |
| §4.5 表 | FeSe/STO 的 $\lambda$ 反解与通道检查 | 数值（F 输入） | 脚本 |
| §4.2 表 | 界面模质量三条取法 | 数值＋I | 脚本 |
| §4.3 表 | $p$ 的团簇收敛 | 数值（图 I） | 脚本 |
| §5 表 | $\lambda$ 的收敛（$N_x$／$N_z$ 与每原胞归一） | 数值 | 脚本 |
| §5 误差带 | $D_I/\mu/\omega/N_B$ 的 $60$ 组合 | 数值 | 脚本 |
| 判据 6.1 | 界面增强的判定 | 判据（I） | §6 |
| §7 边界 | 六条 | 边界 | — |
