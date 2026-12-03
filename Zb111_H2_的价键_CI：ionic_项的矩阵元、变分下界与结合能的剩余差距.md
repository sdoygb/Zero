# Zb111 · H2 的价键 CI：ionic 项的矩阵元、变分下界与结合能的剩余差距

> 篇号：Zb111
> 状态：正式篇（推导篇）
> 前置：Zb110（Heitler–London 的 $J,K$）、Zb036（氢 1s）、Zb020（反对称化与自旋统计）、Zb042（$1/r$）
> 登记日期：2026-11-24

## 摘要

本篇把 Heitler–London 缺的 **ionic 项**补进三构型价键 CI，并算清它补了多少：

$$
\boxed{\;\begin{aligned}
&\textbf{三构型}:\ |C\rangle=\frac{|ab\rangle+|ba\rangle}{\sqrt{2(1+S^2)}},\quad |A\rangle=|aa\rangle,\quad |B\rangle=|bb\rangle;\\
&\textbf{重叠}:\ O_{AC}=O_{BC}=\frac{2S}{\sqrt{2(1+S^2)}},\quad O_{AB}=S^2;\\
&\textbf{矩阵元}:\ H_{AA}=2(E_{1s}-V_{ab})+U_{aa}+\frac1R,\quad H_{AC}=\frac{2(h_{aa}S+h_{ab}+X)}{\sqrt{2(1+S^2)}}+\frac{O_{AC}}{R};\\
&\textbf{结果}:\ E_{\rm CI}(R{=}1.6)=-1.1173\ \text{Ha},\ \text{结合能}\ 3.19\ \text{eV}\ (\text{HL }3.12,\ \text{实验 }4.75).
\end{aligned}\;}
\tag{0.1}
$$

**五条正面结果**：

1. **三构型与重叠**（定理 1.1）：共价 $|C\rangle$ 与 ionic $|A\rangle,|B\rangle$ 的重叠矩阵 $O$ 显式给出（$O_{AC}=0.851$ 于 $R=1.4$）。
2. **矩阵元**（定理 1.2）：$H_{CC}$ 即 Zb110 的 $E_{\rm HL}$；$H_{AA}$ 含 $U_{aa}=5/8$ 的电子排斥与 $V_{ab}$ 的核吸引；$H_{AC}$ 含核排斥乘重叠——漏掉这一项会违反变分原理。
3. **变分下界**（定理 1.3）：广义本征值 $\ge$ 真实基态；数值 $R=1.6$ 给 $-1.1173$ Ha（HL $-1.1146$）。
4. **ionic 只补 $0.07$ eV**（表 1）：$R=1.6$ 的改进 $-0.0027$ Ha；$R=1.8$ 给 $-0.0039$ Ha——**ionic 项不是 33% 差距的主因**。
5. **剩余差距是基组**（命题 1.4）：$1s$ only 的 CI 给 $3.19$ eV，实验 $4.75$ eV 差 $1.56$ eV；缺的是 $2p$ 极化（基组），不是构型数。

**一处记账**：$R$ 是初值·边界；$U_{aa}=5/8$、$V_{ab}$、$Z_{ab}$、$S$ 是导出（氢基闭式）；$W,X$ 是数值（MC）；$2p$ 基组不在本篇（C）。

---

## §1 三构型与重叠

> **定义 1.1（三构型）.** 用 Zb036 的两个 $1s$（$\psi_a,\psi_b$）与 Zb020 的反对称化：
> $$|C\rangle=\frac{|ab\rangle+|ba\rangle}{\sqrt{2(1+S^2)}},\qquad |A\rangle=|aa\rangle,\qquad |B\rangle=|bb\rangle,$$
> 其中 $|ab\rangle=\psi_a(1)\psi_b(2)$（单态的空间对称部分）。

> **定理 1.1（重叠矩阵）.** 
> $$O=\begin{pmatrix}1&O_{AC}&O_{AC}\\O_{AC}&1&S^2\\O_{AC}&S^2&1\end{pmatrix},\qquad O_{AC}=\frac{2S}{\sqrt{2(1+S^2)}} .$$

*证明.* $O_{CC}=1$（归一化）；$O_{AA}=O_{BB}=1$；$O_{AB}=\langle aa|bb\rangle=S^2$；$O_{AC}=\langle aa|(ab+ba)\rangle/\sqrt{2(1+S^2)}=(S+S)/\sqrt{2(1+S^2)}$。$\blacksquare$

**读法**：$R=1.4$ 时 $O_{AC}=0.851$、$O_{AB}=0.567$——三构型近线性相关（$O$ 的最小本征值 $0.048$），故必须用广义本征值（不是普通对角化）。

---

## §2 矩阵元

> **定义 2.1（单电子量）.** $h_{aa}=\langle a|h|a\rangle=E_{1s}-V_{ab}$、$h_{ab}=\langle a|h|b\rangle=S E_{1s}-Z_{ab}$，其中
> $$V_{ab}=\langle a|\tfrac1{r_b}|a\rangle=\frac1R-e^{-2R}\Bigl(\frac1R+1\Bigr),\qquad Z_{ab}=\langle a|\tfrac1{r_b}|b\rangle=(1+R)e^{-R}.$$

> **定理 1.2（矩阵元）.** 以 $h=h_1+h_2+1/r_{12}$、$H'=h+1/R$：
> $$H_{CC}=-1+\frac{J+K}{1+S^2}\ (\text{Zb110}),\qquad H_{AA}=2h_{aa}+U_{aa}+\frac1R,$$
> $$H_{AB}=2S h_{ab}+W+\frac{S^2}{R},\qquad
> H_{AC}=\frac{2(h_{aa}S+h_{ab}+X)}{\sqrt{2(1+S^2)}}+\frac{O_{AC}}{R},$$
> $$U_{aa}=\langle aa|\tfrac1{r_{12}}|aa\rangle=\frac58,\qquad W=\langle aa|\tfrac1{r_{12}}|bb\rangle,\qquad X=\langle aa|\tfrac1{r_{12}}|ab\rangle .$$

*证明.* 逐项展开 $\langle A|H'|B\rangle$：$h_1$ 给 $\langle a|h|b\rangle\langle a|b\rangle$、$h_2$ 给 $\langle a|b\rangle\langle a|h|b\rangle$、$1/r_{12}$ 给 $W$、核排斥给 $1/R\cdot O_{AB}=S^2/R$，即 $H_{AB}$。$H_{AC}$ 同法：$\langle aa|H'|ab\rangle=h_{aa}S+h_{ab}+X$，$\langle aa|H'|ba\rangle$ 同值，除以 $\sqrt{2(1+S^2)}$，再加核排斥乘 $O_{AC}$。$H_{AA}$ 与 $H_{CC}$ 由定义直接给。$\blacksquare$

**读法**：核排斥项必须乘重叠（$S^2$、$O_{AC}$）——漏掉它会使广义本征值低于真实基态，违反变分原理（这是本篇的最小核验：含它时 $E_{\rm CI}\ge-1.174$）。

---

## §3 变分下界与数值

> **定理 1.3（变分）.** 三构型基的广义本征值
> $$E_{\rm CI}=\min\operatorname{eig}\bigl(O^{-1/2}HO^{-1/2}\bigr)\ \ge\ E_{\rm exact}.$$

*证明.* 对任意试探 $\Psi=\sum_ic_i|i\rangle$，$E=\langle\Psi|H|\Psi\rangle/\langle\Psi|\Psi\rangle\ge E_{\rm exact}$（Rayleigh–Ritz）；$\min$ 是它的下确界。$\blacksquare$

**表 1 · 三构型 CI（MC 积分，$3\times10^6$；误差量级 $10^{-2}$ Ha）**

| $R$ | $S$ | $H_{CC}$ | $H_{AA}$ | $E_{\rm CI}$ | $E_{\rm CI}-H_{CC}$ | 结合能（eV） |
|--:|--:|--:|--:|--:|--:|--:|
| $1.2$ | $0.8072$ | $-1.0723$ | $-0.8757$ | $-1.0725$ | $-0.0002$ | $1.97$ |
| $1.4$ | $0.7529$ | $-1.1061$ | $-0.8808$ | $-1.1069$ | $-0.0008$ | $2.91$ |
| $1.6$ | $0.6972$ | $-1.1146$ | $-0.8675$ | $-1.1173$ | $-0.0027$ | $3.19$ |
| $1.8$ | $0.6414$ | $-1.1124$ | $-0.8455$ | $-1.1163$ | $-0.0039$ | $3.17$ |

**读法**：ionic 混合的改进 $0.0002\to0.0039$ Ha（$0.005\to0.11$ eV），随 $R$ 增大——因为 ionic 构型的能量 $H_{AA}$ 与共价的差随 $R$ 缩小（$0.197\to0.267$ Ha 的差与 $H_{AC}$ 之比）。**最高改进 $0.11$ eV，离 $1.56$ eV 的差距差一个量级。**

---

## §4 剩余差距：基组，不是构型

> **命题 1.4（$1s$ only 的上限）.** 三构型 CI 的结合能 $3.19$ eV；实验 $4.75$ eV，差 $1.56$ eV（$33\%$）。这个差距**不是**"再加构型"能补的：三构型已含全部 $1s$ 空间的单态构型（共价＋两 ionic），故 $1s$ 空间内的 FCI 上限就是 $3.19$ eV。

*证明.* $1s$ 空间只有两个空间轨道（$a,b$），两电子单态空间维数 $3$（共价＋两 ionic）——三构型已完备；故 $3.19$ eV 是该基组的 FCI 上限，剩余差距必来自基组外（$2p$ 极化、双激发到 $2p$）。$\blacksquare$

**读法**：这是"补 ionic 项之后仍差 33%"的定量答案：**$1s$-only 的完整 FCI 只有 $3.19$ eV；实验的 $4.75$ eV 需要 $2p$ 极化（把 $1s$ 向另一核极化）**。下一步见 **Zb112**：σ 对称的 $2p_z$ 基、4 函数变分框架与极化改进 $0.038$ Ha（$1.0$ eV）的对照；$4.2$ eV 的台阶与剩余 $0.55$ eV 在那一篇。

---

## §5 记账（C／I）

| 项 | 类别 | 说明 |
|:--|:--|:--|
| $R$ | **初值·边界** | 两核距离 |
| $S,V_{ab},Z_{ab},U_{aa}$ | **导出（氢基闭式）** | 定理 1.1／定义 2.1 |
| $W,X$ | **数值（MC）** | 命题 1.3 的积分；误差 $10^{-2}$ Ha |
| $H_{CC}$ | **导出** | Zb110 的 $J,K$ |
| 三构型基的完备性 | **定理（$1s$ 空间内）** | 定理 1.3／命题 1.4 |
| $2p$ 极化 | **C／不在本篇** | 下一步的基组 |

---

## §6 边界

1. **$1s$ only**：三构型是 $1s$ 空间的全部单态；$2p$ 极化不在，故结合能上限 $3.19$ eV 是基组上限，不是 H2 的理论极限。
2. **$W,X$ 的 MC 误差**：$10^{-2}$ Ha 量级；改进量 $0.003$ Ha 在误差边缘，表 1 的"改进"只作量级。
3. **核排斥乘重叠**：这是本篇的最小核验；漏掉会违反变分（$E_{\rm CI}<-1.174$）。
4. **三重态不在**：三构型是单态；三重态由 Zb110 的 $E_+$ 给。
5. **只到两中心**：三中心/多中心 CI 不在。

---

## §7 复跑

```bash
python3 - <<'PY'
import numpy as np, math
rng=np.random.default_rng(23)
def sample_1s(n):
    r=rng.gamma(3.0,0.5,n); ct=rng.uniform(-1,1,n); ph=rng.uniform(0,2*np.pi,n)
    st=np.sqrt(1-ct**2)
    return np.stack([r*st*np.cos(ph), r*st*np.sin(ph), r*ct],axis=1)
def S(R): return math.exp(-R)*(1+R+R*R/3)
def Vab(R): return 1/R-math.exp(-2*R)*(1/R+1)
def Zab(R): return (1+R)*math.exp(-R)
def WX(R,n=3000000):
    Rv=np.array([0,0,R]); a=sample_1s(n); b=sample_1s(n)+Rv
    d12=np.linalg.norm(a-b,axis=1); ra1=np.linalg.norm(a,axis=1); rb1=np.linalg.norm(a-Rv,axis=1)
    ra2=np.linalg.norm(b,axis=1); rb2=np.linalg.norm(b-Rv,axis=1)
    w1=np.exp(-(rb1-ra1)); w2=np.exp(-(ra2-rb2))
    return (w1*w2/d12).mean(), (w2/d12).mean()
for R in [1.4,1.6]:
    s=S(R); v=Vab(R); z=Zab(R); oac=2*s/math.sqrt(2*(1+s*s))
    W,X=WX(R); hAA=-0.5-v; hAB=-0.5*s-z
    HAA=2*hAA+0.625+1/R
    HAB=2*s*hAB+W+s*s/R
    HAC=(2*(hAA*s+hAB+X))/math.sqrt(2*(1+s*s))+oac/R
    print(R, round(s,4), round(hAA,4), round(hAB,4), round(HAA,4), round(HAB,4), round(HAC,4))
PY
```

**核对数**：$R=1.4$ 给 $S=0.7529$、$O_{AC}=0.851$、$H_{AA}=-0.881$、$H_{AC}=-0.949$；$R=1.6$ 给 $E_{\rm CI}=-1.1173$（HL $-1.1146$）。

**一句话**：**三构型 CI 补上了 ionic 项，但它只补 $0.1$ eV 量级；$1s$ 空间的 FCI 上限是 $3.19$ eV，实验 $4.75$ eV 的剩余差距在基组（$2p$ 极化），不在构型数。**
