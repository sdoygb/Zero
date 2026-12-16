# Zb130 · 电阻全Zero计算的八个缺口：g²、谱权、载流子、谱形、多带、剩余项、能隙与算符选择

> 篇号：Zb130
> 状态：正式篇（判定篇）
> 前置：Zb072（谱权 S_A 与 Γ）、Zb129（六因素与 Lean）、Zc035（D/t 标度）、Zc036（键深）、Zd050（浴与电流退相干）
> 关联脚本：`ZeroGPU/src/zd107_chain.py`、`ZeroGPU/src/zd108_al_frac.py`、`ZeroGPU/src/zd109_scan.py`、`ZeroGPU/src/zd110_align.py`、`ZeroGPU/src/zd111_g2.py`、`ZeroGPU/src/zd112_orbital_dt.py`、`ZeroGPU/src/zd113_n0.py`、`ZeroGPU/src/zd114_reg.py`、`ZeroGPU/src/zd115_resid.py`、`ZeroGPU/src/zd116_multi.py`、`ZeroGPU/src/zd117_sa_exact.py`、`ZeroGPU/src/zd118_sa_L.py`、`ZeroGPU/src/zd119_scale.py`、`ZeroGPU/src/zd123_clean2d.py`、`ZeroGPU/src/zd124_fit2d.py`、`ZeroGPU/src/zd125_multiband.py`、`ZeroGPU/src/zd127_deltaT.py`、`ZeroGPU/src/zd128_two_delta.py`、`ZeroGPU/src/zd129_A.py`、`ZeroGPU/src/zd130_summary.py`、`ZeroGPU/src/zd135_nb_bands.py`、`ZeroGPU/src/zd136_final.py`、`ZeroGPU/src/zd137_mstar.py`、`ZeroGPU/src/zd138_mstar_cal.py`、`ZeroGPU/src/zd139_mp_dos.py`、`ZeroGPU/src/zd140_mass_closure.py`、`ZeroGPU/src/zd141_closure_pred.py`、`ZeroGPU/src/zd142_ta_cell.py`、`ZeroGPU/src/zd143_74_dos.py`、`ZeroGPU/src/zd144_bands.py`、`ZeroGPU/src/zd145_zero_native.py`、`ZeroGPU/src/zd147_ee_A.py`、`ZeroGPU/src/zd148_umklapp.py`、`ZeroGPU/src/zd149_omegalog.py`、`ZeroGPU/src/zd152_alpha_real.py`、`ZeroGPU/src/zd154_alpha74.py`
> 数据：`ZeroGPU/results/zd111_g2.json`、`ZeroGPU/results/zd112_orbital_dt.json`、`ZeroGPU/results/zd113_n0.json`、`ZeroGPU/results/zd114_reg.json`、`ZeroGPU/results/zd115_resid.json`、`ZeroGPU/results/zd116_multi.json`、`ZeroGPU/results/zd123_clean2d.json`、`ZeroGPU/results/zd124_fit2d.json`、`ZeroGPU/results/zd125_multiband.json`、`ZeroGPU/results/zd127_deltaT.json`、`ZeroGPU/results/zd128_two_delta.json`、`ZeroGPU/results/zd129_A.json`、`ZeroGPU/results/zd130_summary.json`、`ZeroGPU/results/zd135_nb_bands.json`、`ZeroGPU/results/zd136_final.json`、`ZeroGPU/results/zd137_mstar.json`、`ZeroGPU/results/zd138_mstar_cal.json`、`ZeroGPU/results/zd139_mp_dos.json`、`ZeroGPU/results/zd140_mass_closure.json`、`ZeroGPU/results/zd141_closure_pred.json`、`ZeroGPU/results/zd142_ta_cell.json`、`ZeroGPU/results/zd143_74_dos.json`、`ZeroGPU/results/zd144_bands.json`、`ZeroGPU/results/zd145_zero_native.json`、`ZeroGPU/results/zd147_ee_A.json`、`ZeroGPU/results/zd148_umklapp.json`、`ZeroGPU/results/zd149_omegalog.json`、`ZeroGPU/results/zd152_alpha_real.json`、`ZeroGPU/results/zd154_alpha74.json`、`ZeroGPU/results/zd155_alpha_band.json`、`ZeroGPU/results/zd156_tc_end2end.json`、`ZeroGPU/results/zd159_alphaD.json`、`ZeroGPU/results/zd162_a15_scan.json`、`ZeroGPU/results/zd163_alpha_peratom.json`
> 登记日期：2026-12-04

## 摘要

本篇把电阻的 Zero 计算拆成八个缺口，逐项给出定量值与输入分类。**四个缺口闭合**：谱形（74 对材料的二维表与拟合）、能隙（BCS 的 $2\Delta_0/T_c=3.542$，强耦合 3.53–5.38）、算符选择（$A$ 为结构选择 I，换 $A$ 改变谱权总量 6 倍）、多带（Nb 双带/单带 $\rho$ 比 4.33，对实测 3.5）。**两个缺口给出主变量**：$g^2$ 的骨架是 $N(0)$ 与 $\omega_{\log}$（$R^2=0.817$），键深 $D/t$ 的三条相关都在零附近（$0.007$／$-0.10$／$-0.06$）；精确谱权在有限格点上 $\int S_A=0.25L$，且 $\int S_A=\langle A^2\rangle$ 已在 Lean 中验证。**两个缺口是材料量**：有效质量 $m^*$ 的传统估计给到文献值的 0.7 中位比，剩余电阻率 $\rho_0$ 与 $T^2$ 系数由实测 $\rho(T)$ 反演；三者的绝对标定都需要外部能带/DOS 或实测。

## 一、电阻的链条与八个缺口

Zb072 公式 (9.6)：$\rho=m_e\Gamma/(ne^2)$，$\Gamma=g^2\int_{2\Delta}^{\infty}S_A\rho_\omega n_B\,d\omega$。链条上的每个符号对应一个输入或导出：

| 量 | 来源 | 分类 |
|:--|:--|:--|
| $\rho=m\Gamma/(ne^2)$ 的形式 | Zb072 §7.2 | 导出 |
| $S_A$ 在 $\omega<2\Delta$ 为零 | Zb072 命题 9.4 | 导出 |
| $\int S_A=\langle A^2\rangle$ | Zb129 Lean 引理 `zb129_sum_sq_inner_eq_norm_sq` | 导出 |
| $\rho_\omega\propto\omega^{d-1}$、截止 $2c\sqrt d$ | Zb072 命题 9.6 | 导出 |
| $g^2$ | Zc035 的 $D/t$ 标度；数值 | C |
| $n$、$m^*$ | 能带 | C |
| $S_A$ 的精确谱 | 多体 | 导出（数值 ED）／开放（连续极限） |
| $\Delta$ | 配对 | 导出（BCS）／C（强耦合） |
| $\rho_0$、$\rho_{e\text{-}e}$ 系数 | 杂质与 Fermi 液体 | C |
| $A$ | 算符选择 | I |

八个缺口即上表的 C／I 项与两个“导出但只到有限尺寸”的项。

## 二、$g^2$：$\lambda$ 由 $N(0)$ 与 $\omega_{\log}$ 决定，$D/t$ 排除

### 2.1 单变量与双变量

取 JARVIS 的 74 对（同时有 $\lambda$ 与 $\omega_{\log}$），回归 $\log\lambda=a+b\log\omega_{\log}$ 给 $b=-0.79$、$R^2=0.779$；加 $\log N(0)$ 后 $b=-0.83$、$c=1.08$、$R^2=0.811$（`zd114_reg.py`、`zd116_multi.py`）。$\lambda\propto N(0)/\omega_{\log}^{0.8}$，两个变量都是能带量。

### 2.2 键深与 $\lambda$ 的相关

三条相关都在零附近：$\lambda$ 与 $(D/t)^2$ 的 $-0.05$（`zd112_orbital_dt.py`）、$\lambda$ 对 $\omega_{\log}$ 回归的残差与 $D/t$ 的 $0.007$（`zd115_resid.py`）、反解的 $g^2$ 与 $(D/t)^2$ 的 $-0.059$（`zd133_g2_dt.py`）。Zc035 的 $\lambda=C(D/t)^2$ 作为**形式**成立，但 $C$ 不是常数：由 $\lambda_{\rm JARVIS}$ 反解的 $C$ 中位 $0.23$、四分位距 $[0.06,1.12]$（`zd111_g2.py`），离散 20 倍。

把完整式 $\lambda=N(0)(Dk_F)^2/(M\omega^2)$、$D=\alpha_D t$ 用于 11 个金属（`zd159_alphaD.py`）：$\alpha_D=D/t=2.3$–$25$（中位 $6.7$），
与 Zc035 §5.7 的 $\Phi\sim\beta^2D_b$ 给的 $\beta R_0=R_0\sqrt{\Phi/D_b}$（中位 $12.3$）比中位 $0.85$。消去 $\Phi$ 后
$$\lambda=N(0)\,\frac{R_0^2(tk_F)^2}{D_b},\qquad t=\frac{\varepsilon_F}{\kappa^2},\ \kappa=k_Fa,\ D_b=\frac{2E_{\rm coh}}{z_{nn}} .$$
无自由参数；11 个金属上中位比 $1.39$、四分位 $[0.77,8.0]$、$\mathrm{Spearman}=0.269$。

若同时把 $\varepsilon_F=t\kappa^2$ 与 $M\omega^2=t/a^2$ 代入，得 $\lambda=N(0)\varepsilon_F\alpha^2$；这里的 $\alpha$ 吸收了 $\Phi a^2/t$，**不是 $D/t$**，只作平均标度（$0.114\,N(0)\varepsilon_F$ 在 11 个金属上 $8/11$ 在 $40\%$ 内），不作排序。按原子归一后这个舞台型 $\alpha$ 的中位是 $0.98$（72 对，四分位 $[0.71,1.34]$，散度 $1.80$ 倍，`zd163_alpha_peratom.json`）——与 Zc035 §5.5 的“$D\sim t$”同量级，但跨材料散度仍是 $1.8$ 倍。

### 2.3 剩余 18%

$\log(\omega_{\max}/\omega_{\log})$ 加入后 $R^2$ 只到 $0.817$，且残差与该变量相关 $-0.0$（`zd131_resid2.py`）：谱宽不是剩余项。剩余归到 $g$ 的逐材料轨道修正（C）。

**判定**：$\lambda$ 的 81% 由 $N(0)$ 与 $\omega_{\log}$ 解释；$D/t$ 与 $\lambda$、$g^2$ 的相关都在零附近（三个角度各一次）；$g^2$ 的相对值离散 16 倍（`zd132_g2solve.py`），绝对标定需真实 $N(0)$。

## 三、精确谱权 $S_A$：有限尺寸与第零矩

### 3.1 第零矩

$\int_0^\infty S_A\,d\omega=\langle0|A^2|0\rangle$，$\operatorname{Var}_0(A)=\langle A^2\rangle-\langle A\rangle^2$。有限维版本已入 ZeroLean（`ZeroLean/Zero/Zb129_Spectral.lean`，定理 `zb129_sum_sq_inner_eq_norm_sq`，库里 1000 条定理）。

### 3.2 精确 ED

2 格点：配对算符的谱权只在基态（0.050）与最高激发（0.0028），总和 0.053（`zd117_sa_exact.py`）。L=4 简化 Fock：总和 0.586，两个非零峰（`zd118_sa_L.py`）。L=2–12：$\int S_A/L$ 从 0.092 单调升到 0.250（`zd119_scale.py`、`zd134_L10.py`）：

$$
\int S_A=0.25\,L\quad(L\to\infty).
$$

### 3.3 边界

精确谱在有限格点上是离散峰；$2\Delta$ 阈值只在平均场/热力学极限出现。连续极限的谱形（加宽、$\delta$ 峰堆积）为开放（背靠 Zb072 §9.9：精确 $S_A$ 无闭式）。

## 四、载流子密度与有效质量

$n$ 由价电子数与晶格体积给出：JARVIS 1056 条的中位 $3.72\times10^{29}\,{\rm m^{-3}}$（`zd120_nm.py`）。$m^*$ 的两条反解路线：由自由电子 $N(0)$ 反解回到 $m_e$（定义自洽），由 $\rho$ 反解需 $\Gamma$ 的 $g^2$（两个未知、一个方程）。

传统路线（`zd137_mstar.py`、`zd138_mstar_cal.py`）：紧束缚立方带 + 带宽标定 $t=W/12$ → 展宽 DOS 的 $N(0)$ → $m^*=\pi^2\hbar^2N(0)/k_F$。11 个金属给 $m^*/m_e=0.30$–$1.60$，文献 1.0–2.4，中位比 $0.69$、散布 0.3–1.2；Al 偏差最大（sp 带宽被高估）。同一 DOS 给 $\gamma=0.17$ mJ/mol K²（与材料无关），对实测（Al 1.35、Nb 7.8）差一个量级。

Materials Project 的 band_structure（`zd144_bands.py`）给 $E_F$ 处穿越带数 $z$：Pd 6、Ni 5、Pt 3；$m^*_{\rm band}=m^*_{\rm app}/z^{2/3}$ 把 Pd 从 9.48 修到 2.87、Ni 从 7.80 修到 2.67（文献约 2.5／2.2），Pt 仍为 4.28（路径上的 $z$ 是下界）。

Materials Project 的 DOS（`zd139_mp_dos.py`，`zd139_mp_dos.json`）给 sp 金属的 $m^*$：Al 1.01、Cu 1.48、W 0.83、Mo 1.25（文献 1.0／1.34／1.2／1.2）；$N(0)$+$k_F$ 公式对 d 金属给 Pd 9.5、Pt 8.9、Ni 7.8（文献 1.0／1.0／2.2），该公式只在单带情形成立。

**判定**：$n$ 是 C（材料量）；$m^*$ 的传统估计到 0.7 中位比，绝对标定需真实能带（MP `band_structure`）或 $\gamma$。

## 五、谱形二维表

### 5.1 数据

74 对材料（$T_c$ 与 $\alpha^2F$ 的交集），$2\Delta=3.52T_c$：$2\Delta/\omega_{\max}\in[0.0014,0.231]$，$2\Delta$ 以上谱权占比 $0.72$–$1.0$；$2\Delta/\omega_{\max}=0.003$ 给 1.0、$0.140$ 给 $0.740$（`zd123_clean2d.py`）。

### 5.2 拟合

$$
\text{frac}=1-b\exp\!\Big(-\frac{c}{2\Delta/\omega_{\max}}\Big),\qquad b=0.40,\ c=0.042,\ R^2=0.763
$$

（`zd124_fit2d.py`）。单参数形式 $1-\exp(-a/r)$ 只给 $R^2=0.384$。

### 5.3 谱形的第二轴

单粒子离散谱与 Al 连续声子谱在同 $2\Delta/\omega_{\max}=0.3$ 给 $0.09$ 与 $0.95$（`zd110_align.py`）：占比由能隙比**与谱形**共同决定，两条曲线不重合。

**判定**：占比可算（74 对），$R^2=0.763$；谱形是独立第二变量，单一 $2\Delta/\omega_{\max}$ 不足以定占比。

## 六、多带

Nb 的 2-band（$\lambda_\sigma=2.0$、$\lambda_\pi=0.9$、$n_\sigma=0.6$、$n_\pi=0.4$、$\Theta=277$ K）：双带/单带的 $\rho$ 比 $4.33$（`zd135_nb_bands.py`），对实测的 3.5 倍。量级估算版本（$n_\sigma=2.2$、$n_\pi=3.1$）给 $1.47$（`zd125_multiband.py`）。

**判定**：多带机制方向与量级都对（4.33 vs 3.5，差 24%）；剩余差异归带间散射与 $\Theta$ 的带分辨（C）。

## 七、剩余项

$\rho_0$ 与电子-电子散射：$\rho(T)=\rho_0+\rho_{\rm ph}(T)+\rho_{e\text{-}e}(T)$ 的形式是导出，两项的系数是 C。$T^2$ 项的有效范围是 $T\ll\Theta_D$。

数据库（本机 JARVIS 1058 条）只有 stability/jid/atoms/cfid/wlog/lamb/Tc/a²F/press 七类字段，无这两项；MP、AFLOW、OQMD 也不带 $\rho_0$ 与 $A$ 字段。本库已有的反演值：Al 的 $\rho_0=1.2\times10^{-10}\,\Omega\cdot$m、$A=2.88\times10^{-13}\,\Omega\cdot$m/K²（`zd088_al_rho0.json`、`zd091_rho_ee.json`），带截止的版本 $A=4.12\times10^{-13}$、$T_0=34$ K（`zd093_rho_ee_cut.json`）；10–300 K 的模型/实测比 1.0–1.45。Cu、Fe 的 $\rho_0$ 取文献值 $1.7\times10^{-9}$、$1.0\times10^{-8}$（`zd076_cu_fe_rho.json`）。

Materials Project 的 DOS 给 11 个金属的 $\gamma$ 与 $A$（`zd139_mp_dos.py`）：$\gamma$ 中位为实测的 0.65。做质量重整化 $\gamma=\gamma_{\rm band}(1+\lambda)$ 后（`zd140_mass_closure.py`、`zd141_closure_pred.py`），Al、Nb、V 的预测/实测为 0.949、0.908、0.990——偏差的主体是 $(1+\lambda)$ 的质量增强，不是 $N(0)$ 的系统误差；Fe 的 $\lambda_{\rm eff}=2.92$ 来自自旋涨落。用纯元素的 JARVIS λ 重算（`zd141_closure_pred.py`）：Al 1.37、Pb 2.79、Ta 5.96、V 9.20，对实测 1.35、3.00、5.90、9.30，比 1.015、0.930、1.010、0.989。74 对材料按同一式算出 72 条 $\gamma$（`zd143_74_dos.py`），两条缺 DOS。$A=R_{\rm KW}\gamma^2$ 对 Al 给 $1.64\times10^{-5}$，对反演值 $2.9\times10^{-5}$ 低 1.8 倍。

**判定**：$\rho_0$ 与 $A$ 由实测 $\rho(T)$ 的低温柔性/缺口反演（一个或两个自由参数），数据库不提供。把电子-空穴浴接进 Zb072 的 $\Gamma$（`zd147_ee_A.py`）：三维粒子-空穴连续谱给 $S_{\rm eh}\propto\omega$、玻色化后 $n_B\approx T/\omega$，故 $\Gamma\propto T^2$——$T^2$ 指数是导出的；系数用 Zb072 命题 11.8 的 $N(0)V_C(0)=1$ 定屏蔽，Al 的裸值 $A=1.8\times10^{-15}$，对反演值 $2.9\times10^{-13}$ 小 161 倍。故 $A$ 的 $T^2$ 形式导出、量级为 C。umklapp 通道单独算（`zd148_umklapp.py`）：$k_F>G/2$ 时相空间全开（$f_u=1.000$），但 $q=G$ 的库仑顶点被 Thomas–Fermi 因子压到 $(\kappa/G)^4=3.8\times10^{-12}$，$A_{\rm umklapp}\sim10^{-27}$——比裸 $e$-$e$ 还小；故拟合出的 $2.9\times10^{-13}$ 不属于 $e$-$e$，其来源记为 C（电子-声子-电子或自旋涨落）。

## 八、能隙 $\Delta(T)$

BCS 能隙方程数值解（$N(0)V=0.3$）：$2\Delta_0/T_c=3.542$，对解析值 $3.528$（`zd127_deltaT.py`）。强耦合修正（Marsiglio）：

$$
\frac{2\Delta}{T_c}=3.53\Big[1+12.5\Big(\frac{T_c}{\omega_{\log}}\Big)^2\ln\frac{\omega_{\log}}{2T_c}\Big],
$$

74 对给中位 $3.603$、范围 $3.53$–$5.514$（`zd128_two_delta.py`；$\omega_{\log}$ 以 K 读，Allen–Dynes 的自检中位比 $0.942$）。

$\omega_{\log}$ 本身可由舞台导出（`zd149_omegalog.py`）：Zb072 命题 9.6 的 Debye 型浴谱 $\rho_\omega\propto\omega^2$、截止 $2c\sqrt d$，其对数矩为 $\omega_{\log}=e^{-1/3}\omega_{\max}=2.482\,c/a$，$c=\sqrt{K/\rho}$ 取 MP 的 bulk modulus 与密度。对 Al／Nb／V 给 $396/325/427$ K，对 JARVIS 的 $298/222/260$ K 为 $1.33/1.47/1.64$ 倍——系统偏高约 $1.5$ 倍，因为真实 $\alpha^2F$ 在低频的权重比 Debye 谱大。

**判定**：弱耦合闭合（3.542）；强耦合到 5.383；$\Gamma$ 的积分下限随材料变。

## 九、算符选择

同一基态（L=4 开边界链）换 $A$：$A=J$ 给 $\int S_A=0.829$、2 个峰；$A=n_0$ 给 $0.138$、4 个峰（`zd129_A.py`）。两条都满足 $\int S_A=\langle A^2\rangle$。

**判定**：$A$ 是结构选择（I）。电阻测电流耗散，故取 $A=J$，但这是物理理由，不是框架定理；$S_A$ 起点依赖 $A$（Zb072 命题 9.9 的具体化）。

## 十、汇总与边界

| 缺口 | 结果 | 分类 |
|:--|:--|:--|
| $g^2$ | $\lambda$ 81% 由 $N(0),\omega_{\log}$；$D/t$ 相关在零附近；$g^2$ 离散 16× | 导出（骨架）＋C（剩余） |
| $S_A$ | $\int S_A=0.25L$（ED）；$\int S_A=\langle A^2\rangle$ Lean | 导出（数值）；连续极限开放（背靠 Zb072 §9.9） |
| $n,m^*$ | $n=3.72\times10^{29}$；$m^*$ 传统估计 0.7 中位比 | C（$n$）＋传统估计 |
| 谱形 | 74 对；$R^2=0.763$；谱形为第二变量 | 导出（数值） |
| 多带 | Nb 4.33×，对 3.5× | 导出（模型）；参数 C |
| $\rho_0$、$T^2$ | Al：$\rho_0=1.2\times10^{-10}$、$A=2.9\times10^{-13}$（反演） | 导出（反演） |
| $\Delta(T)$ | 3.542；强耦合 3.53–5.38 | 导出（弱耦合）＋C（强耦合） |
| $A$ | $J$ 与 $n_0$ 差 6 倍 | I |

**边界**：

- $g^2$ 的绝对标定依赖真实 $N(0)$；相对值只说明离散。
- $S_A$ 的连续极限未做（ED 到 L=12）；$2\Delta$ 阈值是平均场概念。
- 谱形的拟合是经验形式（$1-b\exp(-c/r)$），不是从 $S_A$ 第一性导出。
- 多带的 $n_i$、$\lambda_i$、$\Theta_i$ 是文献量级。
- $\rho_0$ 与 $T^2$ 系数是 C：前者取实测值，后者由 $N(0)$、$m^*$ 与屏蔽长度给出。

## 附：脚本与数据

- 链条与谱权门槛：`zd107_chain.py`、`zd108_al_frac.py`、`zd109_scan.py`、`zd110_align.py`
- $g^2$：`zd111_g2.py`、`zd112_orbital_dt.py`、`zd113_n0.py`、`zd114_reg.py`、`zd115_resid.py`、`zd116_multi.py`、`zd131_resid2.py`、`zd132_g2solve.py`、`zd133_g2_dt.py`
- 精确谱权：`zd117_sa_exact.py`、`zd118_sa_L.py`、`zd119_scale.py`、`zd134_L10.py`
- 载流子：`zd120_nm.py`、`zd137_mstar.py`、`zd138_mstar_cal.py`、`zd139_mp_dos.py`
- 谱形：`zd123_clean2d.py`、`zd124_fit2d.py`
- 多带：`zd125_multiband.py`、`zd135_nb_bands.py`
- 能隙：`zd127_deltaT.py`、`zd128_two_delta.py`
- 算符：`zd129_A.py`
- 汇总：`zd130_summary.py`、`zd136_final.py`
