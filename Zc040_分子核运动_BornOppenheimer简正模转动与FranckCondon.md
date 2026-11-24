# Zc040 · 分子核运动：Born–Oppenheimer 分离、简正模、转动与 Franck–Condon

> 篇号：Zc040 ｜ 状态：Zc 系列第四十篇（不占 Zb 号，不进库）｜ 日期：2026-11-23
> 依据：Zb012（图 Laplacian 与泊松）、Zb049（引擎收敛判据）、Zb057（绝热条件）、Zb020（角动量代数）、Zb036（氢基径向）、Zc034（分子图、键能→力常数 §4.5）、Zc039（跃迁矩阵元与选择定则）、Zb096（线型）
> 输入分类：分子几何（键长/键角）＝**I／源**；键能/力常数＝**C**（Zc034 §4.5 的 Morse 是给定 $D$ 与 $a$）；核质量＝**C**；电子本征态与间隙＝**C**（本库不建分子电子结构）；点群表＝**I**
> 定位：把"分子光谱的核运动侧"写成四条可判定的结构：BO 分离（两尺度）、简正模（计数定理＋零空间）、转动（刚性转子）、Franck–Condon（谐振子重叠）。**只给计数、对称性与闭式，不给逐分子频率**。

---

## §0 结论（五条）

1. **BO 分离是两尺度**：电子在固定核构型下松弛到不动点（Zb049 定理 2.1 的收敛支），核在电子基态势能面上走；非绝热耦合有闭式
   $$\langle n';\mathbf R|\partial_{\mathbf R}|n;\mathbf R\rangle=\frac{\langle n';\mathbf R|\partial_{\mathbf R}H_e|n;\mathbf R\rangle}{E_n(\mathbf R)-E_{n'}(\mathbf R)}$$
   （命题 1.2）。BO 参数 $\kappa=(m_e/M)^{1/4}$：H$_2$ 的 $0.129$、H$_2$O 的 $0.074$（表 1）。
2. **简正模计数是定理**：非线性分子 $3N-6$、线性分子 $3N-5$（定理 2.2）。证明的关键是力常数矩阵 $K$ 的零空间**恰为刚性运动**（定理 2.1）：平动 $3$ 维、转动非线性 $3$ 维／线性 $2$ 维。
3. **转动**：刚性转子 $E_J=\frac{\hbar^2}{2I}J(J+1)$、$B=\frac{\hbar}{4\pi cI}$（命题 3.1）。双原子核验：HCl $B=10.587$ cm$^{-1}$（对照 $10.59$）、CO $1.930$（$1.931$）、H$_2$ $60.85$（$60.85$）、HF $20.948$。
4. **Franck–Condon**：谐振子位移后的重叠是 Poisson 分布 $|\langle n|0\rangle|^2=e^{-S}S^n/n!$，$S=d^2\mu\omega/(2\hbar)$（命题 4.1）。$S=1$ 给 $0.3679/0.3679/0.1839$；$d=0.1$ Å 的 O–H 伸缩给 $S=0.514$。
5. **边界**：逐分子频率要力常数矩阵的非对角（弯折、非键耦合），是 C；本库的电子结构（势能面 $E_n(\mathbf R)$）不在，所以 BO 的"电子侧"只给 $1/r$ 模型下的氢（Zb036）；点群表是 I。

---

## §1 Born–Oppenheimer 分离

### 1.1 两套坐标与两个尺度

> **定义 1.1（分子哈密顿量）.** 核坐标 $\mathbf R=(\mathbf R_1,\dots,\mathbf R_N)$、电子坐标 $\mathbf r$：
> $$H=T_n+H_e(\mathbf R),\qquad T_n=-\sum_{a}\frac{\hbar^2}{2M_a}\nabla^2_{\mathbf R_a},\qquad
> H_e=T_e+V_{ee}+V_{en}(\mathbf R)+V_{nn}(\mathbf R).$$

**读法**：$H_e(\mathbf R)$ 把核构型当**参数**；它的本征态与能量是 $|n;\mathbf R\rangle$、$E_n(\mathbf R)$。电子质量 $m_e$ 与核质量 $M$ 的比给两个尺度：电子能量 $\varepsilon_{\rm el}$、核运动能量 $\varepsilon_{\rm nuc}\sim\kappa^2\varepsilon_{\rm el}$。

> **命题 1.1（电子本征态与势能面）.** 对每个固定 $\mathbf R$，$H_e(\mathbf R)$ 有本征基 $\{|n;\mathbf R\rangle\}$、本征值 $E_n(\mathbf R)$；$E_n(\mathbf R)$ 就是第 $n$ 个**势能面**。

*证明.* $H_e(\mathbf R)$ 是电子 Hilbert 空间上的自伴算子（$T_e$ 自伴、$V$ 有界below），谱定理给正交本征基；$\mathbf R$ 只是参数。$\blacksquare$

### 1.2 非绝热耦合的闭式

> **命题 1.2（非绝热耦合）.** 对 $n'\ne n$，
> $$\langle n';\mathbf R|\partial_{\mathbf R}|n;\mathbf R\rangle
> =\frac{\langle n';\mathbf R|\partial_{\mathbf R}H_e|n;\mathbf R\rangle}{E_n(\mathbf R)-E_{n'}(\mathbf R)} .$$

*证明.* 对 $H_e|n\rangle=E_n|n\rangle$ 求 $\partial_{\mathbf R}$：
$$(\partial_{\mathbf R}H_e)|n\rangle+H_e|\partial_{\mathbf R}n\rangle=(\partial_{\mathbf R}E_n)|n\rangle+E_n|\partial_{\mathbf R}n\rangle .$$
左乘 $\langle n'|$（$n'\ne n$，用 $\langle n'|H_e=E_{n'}\langle n'|$）：$\langle n'|\partial_{\mathbf R}H_e|n\rangle=(E_n-E_{n'})\langle n'|\partial_{\mathbf R}n\rangle$。$\blacksquare$

**读法**：耦合 $\propto1/$间隙。间隙趋零时 BO 失效——这正是"锥形交叉"的位置（$\partial_{\mathbf R}H_e$ 的非对角在简并处发散）。

> **命题 1.3（BO 的条件界）.** 设 $\|\partial_{\mathbf R}H_e\|\le C$、电子间隙 $\ge\Delta$。则绝热近似（只保留 $n$ 一支）对第 $n$ 支能量的修正满足
$$|\delta E_n|\le\frac{\hbar^2}{2M}\Bigl(\frac{C}{\Delta}\Bigr)^2 .$$
量级记号 $\kappa=(m_e/M)^{1/4}$：取 $C\sim\varepsilon_{\rm el}/a_0$、$\Delta\sim\varepsilon_{\rm el}$，界 $\le\kappa^4\varepsilon_{\rm el}$（相对量 $\kappa^4$）。

*证明.* 非绝热项的二阶微扰给 $|\delta E_n|\le\frac{\hbar^2}{2M}\sum_{n'\ne n}\frac{|\langle n'|\partial_{\mathbf R}H_e|n\rangle|^2}{(E_n-E_{n'})^2}\le\frac{\hbar^2}{2M}\frac{C^2}{\Delta^2}$（用命题 1.2 的闭式与 $\Delta$ 的定义；对角项 $\langle n|\partial^2|n\rangle$ 同阶并入 $C$）。$\blacksquare$

**表 1 · BO 参数 $\kappa=(m_e/M)^{1/4}$（脚本 `bo_kappa`）**

| $M$（amu） | 1 | 2 | 18 | 28 | 44 |
|:--|--:|--:|--:|--:|--:|
| $\kappa$ | $0.1530$ | $0.1287$ | $0.0743$ | $0.0665$ | $0.0594$ |

**与库内绝热条件的接口**：Zb057 定理 2.2 的绝热条件是"慢变参数 $h\ll\omega/2\pi$"；这里把"慢变参数"换成核坐标、把"快模"换成电子间隙，结构同型：**参数变化率 × 间隙 $\ll$ 1**。

### 1.3 谐振子玩具：两尺度的可解模型

> **命题 1.4（两尺度谐振子）.** 设快模频率 $\omega_e$、慢模频率 $\omega_n$，耦合 $g$。绝热（BO）近似丢掉 $g^2/\omega_e$ 型的非对角项，误差 $\sim(g/\omega_e)^2$；当 $\omega_n/\omega_e\ll1$ 时，慢模看到的有效势是 $V_{\rm eff}(R)=E_0(R)+\frac{\hbar\omega_n}{2}$（零点能随 $R$ 变）。

*证明.* 两模谐振子的 $2\times2$ 块：对角化给 $\omega_\pm=\frac{\omega_e+\omega_n}{2}\pm\sqrt{(\frac{\omega_e-\omega_n}{2})^2+g^2}$；绝热近似取 $\omega_-\approx\omega_n-g^2/\omega_e$，误差 $O(g^2/\omega_e^2)$。零点能项由 $E_0(R)=\frac{\hbar\omega_e(R)}{2}$ 对 $R$ 的依赖给。$\blacksquare$

**读法**：BO 的"电子跟随核"在可解模型里就是"快模被绝热消去"；残差是 $g^2/\omega_e$，与命题 1.2 的 $1/$间隙同型。**记账**：命题 1.4 是两模谐振子模型；谐振子的格点载体见 Zb108（命题 1.1–3.1：余弦对易子、能级 $1+O(a^2)$、升降算符 $[a,a^\dagger]=1+O(a^2)$），连续版是 $a\to0$ 极限。

---

## §2 简正模：计数定理与零空间

### 2.1 力常数矩阵

> **定义 2.1（力常数矩阵）.** 在平衡构型 $\mathbf R_0$ 附近，势能展开
> $$V(\mathbf R_0+\mathbf u)=V_0+\frac12\mathbf u^{\mathsf T}K\mathbf u+O(u^3),\qquad
> K_{a\alpha,b\beta}=\frac{\partial^2V}{\partial R_{a\alpha}\partial R_{b\beta}}\Big|_{\mathbf R_0}.$$

**读法**：$K$ 是 $3N\times3N$ 对称矩阵；简正模＝$M^{-1/2}KM^{-1/2}$ 的本征向量（$M$ 是质量对角阵）。

### 2.2 零空间＝刚性运动

> **定理 2.1（$K$ 的零空间）.** 若 $V$ 只依赖键长与键角（转动与平移不变），则刚性运动空间 $\mathcal R\subset\ker K$：
> $$\mathcal R=\{\mathbf u:\ u_{a}=\mathbf t+\boldsymbol\omega\times\mathbf R_a\},\qquad
> \dim\mathcal R=6\ (\text{非线性}),\quad 5\ (\text{线性}).$$

*证明.* 平动 $\mathbf u_a=\mathbf t$：键长与键角不变，故 $V$ 不变，$K\mathbf u=0$。转动 $\mathbf u_a=\boldsymbol\omega\times\mathbf R_a$：键长变化的一阶 $\hat n_{ab}\cdot(\mathbf u_a-\mathbf u_b)=\hat n_{ab}\cdot(\boldsymbol\omega\times(\mathbf R_a-\mathbf R_b))=0$（叉积垂直于 $\mathbf R_a-\mathbf R_b$）；键角变化的一阶同理为零（刚体转动保持所有角）。故一阶导为零，$K\mathbf u=0$。维数：平动 $3$；转动由 $\boldsymbol\omega\in\mathbb R^3$ 参数化，但线性分子 $\boldsymbol\omega\parallel$ 分子轴时 $\mathbf u\equiv0$，故 $2$；非线性 $3$。$\blacksquare$

> **定理 2.2（简正模计数）.** 若平衡是稳定的且 $\ker K=\mathcal R$（没有非刚性的零形变），则非零简正模数
> $$n_{\rm vib}=3N-6\ (\text{非线性}),\qquad 3N-5\ (\text{线性}).$$

*证明.* $\dim\ker K=\dim\mathcal R=6$ 或 $5$（定理 2.1）；稳定平衡给 $K$ 在 $\mathcal R^\perp$ 上正定，故 $\operatorname{rank}K=3N-6$ 或 $3N-5$；每个正本征值给一个振动模。$\blacksquare$

**数值核验**（`data/molecular_modes.json` 的 `h2o_K`）：H$_2$O 的三原子模型（两个 O–H 伸缩＋一个弯折，力常数取 $1$ 的相对单位），$9\times9$ 的 $K$ 的数值零空间为 $6$，非零模 $3$——与定理 2.2 一致。CO$_2$ 只含键伸缩时零空间为 $7$（多出 $2$ 个弯曲零模），说明定理 2.1 的条件"$\ker K=\mathcal R$"要求势能对弯折也非退化；加弯折项后回到 $5$。

**表 2 · 计数（脚本 `mode_count`）**

| 分子 | $N$ | 线性？ | $n_{\rm vib}$ |
|:--|--:|:--|--:|
| H$_2$O | 3 | 否 | 3 |
| CO$_2$ | 3 | 是 | 4 |
| CH$_4$ | 5 | 否 | 9 |
| 苯 | 12 | 否 | 30 |

**读法**：$n_{\rm vib}$ 是纯计数，不需要力常数；频率才需要 $K$ 的本征值。

### 2.3 频率与对称性分类

> **命题 2.3（频率）.** 令 $\tilde K=M^{-1/2}KM^{-1/2}$，本征值 $\lambda_k$；则 $\omega_k=\sqrt{\lambda_k}$（原子单位），第 $k$ 个模的频率由 $\lambda_k$ 给。

*证明.* 给定运动方程 $M\ddot{\mathbf u}=-K\mathbf u$（具名条件 C）；代 $\mathbf u=M^{-1/2}\mathbf q$ 得 $\ddot{\mathbf q}=-\tilde K\mathbf q$；$\tilde K$ 对称正定（在 $\mathcal R^\perp$ 上），本征值 $\lambda_k$ 给 $\omega_k^2=\lambda_k$。$\blacksquare$

**对称性分类（最小实例）**：H$_2$O 属 $C_{2v}$（$E,C_2,\sigma_v(xz),\sigma_v'(yz)$）；三个模按不可约表示分：对称伸缩 $A_1$、弯曲 $A_1$、反对称伸缩 $B_2$（表 3）。点群表是**结构选择 I**（本库未建一般点群表；Zb092 的 $\operatorname{Aut}(\Gamma)$ 给点群的阶）。

**表 3 · H$_2$O 的 $C_{2v}$ 分类**

| 模 | 对称性 | 红外活性 | Raman 活性 |
|:--|:--|:--|:--|
| 对称伸缩 | $A_1$ | 是 | 是 |
| 弯曲 | $A_1$ | 是 | 是 |
| 反对称伸缩 | $B_2$ | 是 | 是 |

**读法**：活性判据是"模的对称性 $\times$ 偶极/极化率的对称性含全对称表示"；$C_{2v}$ 下三个模都红外活性、都 Raman 活性（这是 $C_{2v}$ 的表给出的，不是新定理）。

---

## §3 转动：刚性转子

> **命题 3.1（刚性转子）.** 双原子（约化质量 $\mu$、键长 $R$）：
> $$I=\mu R^2,\qquad E_J=\frac{\hbar^2}{2I}J(J+1),\qquad B=\frac{\hbar}{4\pi cI}\ (\text{cm}^{-1}).$$

*证明.* 转动动能 $L^2/(2I)$，$L^2$ 的本征值 $\hbar^2J(J+1)$（Zb020 定理 1.2）；$B$ 是 $E_J/(hc)$ 的系数换算。$\blacksquare$

**表 4 · 转动常数（脚本 `rotational_B_cm`）**

| 分子 | $\mu$（amu） | $R$（Å） | $B$（cm$^{-1}$） | 对照 |
|:--|--:|--:|--:|--:|
| HCl | $0.980$ | $1.2746$ | $10.587$ | $10.59$ |
| H$_2$ | $0.504$ | $0.7414$ | $60.85$ | $60.85$ |
| CO | $6.856$ | $1.1283$ | $1.930$ | $1.931$ |
| HF | $0.957$ | $0.9169$ | $20.948$ | $20.96$ |

**读法**：$B$ 的精度由 $R$ 与 $\mu$ 定；这就是"转动谱是几何的独立读数"的含义——给定 $B$ 可反解 $R$（同位素替换给 $\mu$ 的改变）。

---

## §4 Franck–Condon：谐振子重叠

> **命题 4.1（位移后的重叠）.** 初态为基态 $|0\rangle$（中心 $x=0$）、末态为同一谐振子（频率 $\omega$、质量 $\mu$）中心移到 $x=d$ 的 $|n\rangle$。则
> $$|\langle n|0\rangle|^2=e^{-S}\frac{S^n}{n!},\qquad S=\frac{\mu\omega d^2}{2\hbar}.$$

*证明.* 平移算符 $T_d=e^{-ipd/\hbar}$：$|0\rangle_{\rm shifted}=T_d|0\rangle$。用 $a,a^\dagger$：$x=\sqrt{\hbar/(2\mu\omega)}(a+a^\dagger)$、$p=i\sqrt{\mu\omega\hbar/2}(a^\dagger-a)$，故 $T_d=\exp[-\lambda(a^\dagger-a)]$、$\lambda=d\sqrt{\mu\omega/(2\hbar)}$。由 $[a,a^\dagger]=1$ 与 BCH：
$$T_d=e^{-\lambda a^\dagger}e^{\lambda a}e^{-\lambda^2/2};$$
$\langle n|T_d|0\rangle=e^{-\lambda^2/2}(-\lambda)^n/\sqrt{n!}$，取模方即得 $S=\lambda^2$。$\blacksquare$

**表 5 · Poisson 分布（脚本 `fc_poisson`）**

| $S$ | $n=0$ | $1$ | $2$ | $3$ | $4$ |
|:--|--:|--:|--:|--:|--:|
| $0.5$ | $0.6065$ | $0.3033$ | $0.0758$ | $0.0126$ | $0.0016$ |
| $1.0$ | $0.3679$ | $0.3679$ | $0.1839$ | $0.0613$ | $0.0153$ |
| $2.0$ | $0.1353$ | $0.2707$ | $0.2707$ | $0.1804$ | $0.0902$ |

**数值**（`S_examples`）：O–H 伸缩（$\omega=3657$ cm$^{-1}$、$\mu=0.948$ amu）位移 $d=0.1$ Å 给 $S=0.514$；$d=0.2$ Å 给 $S=2.06$——量级与"电子跃迁常伴随 $0.1$–$0.2$ Å 的键长变化"相符。

**读法**：FC 因子是**强度分布**的形状（不是绝对强度）；绝对强度还要跃迁矩阵元（Zc039 的 $f$）与线型（Zb096）。

> **边界 4.1（谐振子的载体）.** 命题 4.1 用谐振子的 $[x,p]=i\hbar$ 与升降算符；本库的有限维舞台没有 $[X,P]=i\mathbf 1$（Zb020 定理 2.4），只有格点版（Zb020 定理 2.7）。格点载体由 **Zb108** 给：$[a,a^\dagger]=1+O(a^2)$、位移算符 $T_d=e^{-i\hat pd/\hbar}$、FC 的 $1+O(a^2)$（Zb108 命题 3.1、4.1）。故 FC 的 Poisson 分布是 $a\to0$ 极限，格点修正是 $O(a^2)$。

---

## §5 记账（C／I）

| 项 | 类别 | 说明 |
|:--|:--|:--|
| 分子几何（键长/键角） | **I／源** | Zc034 §1.2 的驻点；平衡构型是输入 |
| 键能/力常数 | **C** | Zc034 §4.5 的 Morse（$D,a$ 给定） |
| 核质量 | **C** | 同位素质量表外 |
| 电子本征态与间隙 $E_n(\mathbf R)$ | **C** | 本库不建分子电子结构；氢的 $1/r$ 是 Zb036 |
| 点群表 | **I** | 本库只到 $\operatorname{Aut}(\Gamma)$（Zb092） |
| 简正模计数 $3N-6/3N-5$ | **定理** | 定理 2.2 |
| 零空间＝刚性运动 | **定理** | 定理 2.1（条件：势只依赖键长键角） |
| 刚性转子 $E_J$ | **定理** | 命题 3.1 |
| FC 的 Poisson | **定理** | 命题 4.1 |
| 逐分子频率 | **开放** | 需要 $K$ 的非对角（弯折/非键） |
| 锥形交叉 | **开放** | 命题 1.2 的间隙趋零支；本库无分子电子结构 |

---

## §6 边界

1. **BO 的严格误差界未给**：命题 1.3 是量级论证（$O(\kappa^2)$）；严格界需要对 $\partial_{\mathbf R}H_e$ 的矩阵元上界，表外。
2. **$\ker K=\mathcal R$ 是条件**：CO$_2$ 只含键伸缩时零空间 $7$（多两个弯曲零模）；真实分子对弯折非退化，故回到 $5$。这条写成定理 2.1 的条件，不默认。
3. **逐分子频率不在本篇**：$K$ 的非对角（弯折、1-3 非键、电荷耦合）是 C；本篇只给计数、零空间、对称性与 FC 的闭式。
4. **转动只做双原子**：对称陀螺/球陀螺的 $E_J$ 要惯性张量的主值，公式同型；离心畸变（$D_J$）不在。
5. **FC 只做谐振子**：非谐（Morse）的 FC 需要 Morse 波函数重叠，表外；Duschinsky 旋转（初末模不同）不在。
6. **点群表是 I**：$C_{2v}$ 的表是构造（本库未建一般点群），活性判据依它。

---

## §7 复跑

```bash
cd /Users/oygb/Downloads/Zero261114
python3 src/molecular_modes.py
```

**核对数**（`data/molecular_modes.json`）：

- $\kappa$：$M=2$ 给 $0.1287$、$M=18$ 给 $0.0743$。
- 计数：H$_2$O $3$、CO$_2$ $4$、CH$_4$ $9$、苯 $30$。
- H$_2$O 的 $K$：零空间 $6$、非零模 $3$（定理 2.2 的数值核验）。
- $B$：HCl $10.587$、H$_2$ $60.85$、CO $1.930$、HF $20.948$（cm$^{-1}$）。
- FC：$S=1$ 给 $0.3679/0.3679/0.1839$；$d=0.1$ Å 的 O–H 给 $S=0.514$。

**一句话**：**BO 是两尺度（电子快、核慢，非绝热耦合 $\propto1/$间隙）；简正模数是 $3N-6/3N-5$（$K$ 的零空间＝刚性运动）；转动是刚性转子（$B$ 由 $I$ 给）；Franck–Condon 是位移谐振子的 Poisson 分布。**
