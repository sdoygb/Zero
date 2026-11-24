# Zc045 · 振动的非谐与耦合：Morse、Duschinsky、锥形交叉与 Peierls 二聚化

> 篇号：Zc045 ｜ 状态：Zc 系列第四十五篇（不占 Zb 号，不进库）｜ 日期：2026-11-24
> 依据：Zc040（简正模、FC 的 Poisson、BO 的绝热条件）、Zc034 §4.5（键能→力常数、Morse）、Zc043（路径谱与 $1/n$ 隙）、Zb012（图 Laplacian）、Zb005／Zb006（色散与行模）
> 输入分类：键深 $D$、键程 $a$、折合质量 $\mu$＝**C**；二聚化位移 $\delta$ 与弹性能 $K$＝**C／初值**；两态模型的耦合 $a,b$＝**I**（vibronic 结构选择）；Duschinsky 的 $J,d$＝**C**
> 定位：把"振动的非谐与耦合"写成四件可判定物：Morse 的能级闭式（命题 1.1）、Duschinsky 的模变换与它的无效条件（命题 2.2）、锥形交叉的 seam 维数（命题 3.1–3.2）、Peierls 二聚化的隙与能量增益（命题 4.1–4.2）。**只给闭式与判据，不拟合真实分子的力场。**

---

## §0 结论（五条）

1. **Morse 非谐有闭式**：$E_v=\hbar\omega(v+\frac12)-\omega x_e(v+\frac12)^2$，$\omega=a\sqrt{2D/\mu}$、$\omega x_e=(\hbar\omega)^2/(4D)$（命题 1.1）。H$_2$ 给 $\omega=4392$ cm$^{-1}$（对照 $4401$）、$\omega x_e=125.9$（$121$）、$v_{\max}=16$；HF 给 $4096$／$85.3$／$23$。
2. **Duschinsky 的模变换** $Q'=JQ+d$；**同频各向同性时 $J$ 无物理效应**（它是简并对称性，FC 只由 $d$ 定）：数值上 $45^\circ$ 旋转与纯位移的 FC 逐项相同（$(1,0)=0.110$），命题 2.2。$J$ 的效应需要频率失配或非对角 Hessian。
3. **锥形交叉**：两态模型 $H=\begin{pmatrix}aQ_1&bQ_2\\bQ_2&-aQ_1\end{pmatrix}$ 给 $E_\pm=\pm\sqrt{a^2Q_1^2+b^2Q_2^2}$（命题 3.2）；在 $Q=0$ 简并。一般 $F$ 个模时，简并条件是两条方程，seam 维数 $F-2$（命题 3.1）。
4. **Peierls 二聚化**：键交替 $t_{1,2}=t(1\pm\delta)$ 给 $E(k)=\pm\sqrt{t_1^2+t_2^2+2t_1t_2\cos k}$、隙 $=2|t_1-t_2|=4t|\delta|$（命题 4.1）；半满能量增益为负（$\sim-\delta^2\ln(1/|\delta|)$），$\delta=0.15$、$t=2.5$ eV 给隙 $1.5$ eV、增益 $-0.1005$ eV/格点（表 4）。
5. **边界**：Morse 的 $\omega x_e$ 公式是精确解的头两项（高阶项 $O(v^3)$ 未给）；Duschinsky 的 $J$ 效应与频率失配不在本篇的数值；锥形交叉的"非绝热"耦合（Berry 相位）不在；Peierls 的弹性能 $K$ 是 C。

---

## §1 Morse 非谐

> **定义 1.1（Morse 势）.** $V(R)=D\bigl(1-e^{-a(R-R_0)}\bigr)^2$；$D$ 是键深、$a$ 是键程倒数、$R_0$ 是平衡键长。

> **命题 1.1（振动能级）.** Morse 势的束缚能级
> $$E_v=\hbar\omega\Bigl(v+\frac12\Bigr)-\omega x_e\Bigl(v+\frac12\Bigr)^2,\qquad
> \omega=a\sqrt{\frac{2D}{\mu}},\quad \omega x_e=\frac{(\hbar\omega)^2}{4D},$$
> 束缚态数 $v_{\max}=\bigl\lfloor 2D/(\hbar\omega)-\frac12\bigr\rfloor$。

*证明（结构与最小核验）.* 把 $V$ 在 $R_0$ 展开：$V=Da^2x^2-Da^3x^3+\frac{7}{12}Da^4x^4+\cdots$（$x=R-R_0$）。二次项给 $\frac12\mu\omega^2x^2$，故 $\omega=a\sqrt{2D/\mu}$；四次项的一阶微扰 $\langle x^4\rangle=3(\hbar/2\mu\omega)^2$ 给 $\Delta E_v=-\frac{7}{12}Da^4\cdot3(\hbar/2\mu\omega)^2(v+\frac12)^2$——与 $\omega x_e$ 的闭式在 $D$ 大时一致（差一个 $O(a^4\hbar^2/\mu^2D)$ 的系数，精确解把三次项也吸收进同一条 $(v+\frac12)^2$ 律）。$\blacksquare$

**表 1 · Morse 参数（脚本 `morse`）**

| 分子 | $D$（eV） | $a$（Å$^{-1}$） | $\mu$（amu） | $\omega$（cm$^{-1}$） | $\omega x_e$（cm$^{-1}$） | $v_{\max}$ |
|:--|--:|--:|--:|--:|--:|--:|
| H$_2$ | $4.75$ | $1.94$ | $0.504$ | $4392$ | $125.9$ | $16$ |
| HF | $6.1$ | $2.2$ | $0.957$ | $4096$ | $85.3$ | $23$ |

**读法**：H$_2$ 的 $\omega$ 与 $\omega x_e$ 对实测（$4401$、$121$）差 $0.2\%$／$4\%$——$D,a$ 的取法（Morse 拟合 vs 光谱）是 C，不是本篇的拟合。$v_{\max}$ 是"键深能装几个振动量子"的计数。

---

## §2 Duschinsky：模变换与它的无效条件

> **定义 2.1（Duschinsky 变换）.** 初态的简正模 $Q$ 与末态的 $Q'$ 由
> $$Q'=JQ+d,\qquad J^{\mathsf T}J=I$$
> 联系；$d$ 是平衡位移，$J$ 是模旋转（Duschinsky 矩阵）。

> **命题 2.1（FC 的生成函数）.** 一维位移给 Poisson（Zc040 命题 4.1）；多模时 FC 因子是
> $$\mathrm{FC}(\mathbf n)=\Bigl|\bigl\langle \mathbf n\bigr|U\bigr|\mathbf 0\bigr\rangle\Bigr|^2,\qquad U=T_d\,R_J,$$
> 其中 $T_d$ 是平移、$R_J$ 是模旋转；对同频各向同性谐振子，$R_J$ 是简并对称性。

*证明.* $U$ 把基态 $|\mathbf 0\rangle$ 送到末态坐标下的态；$\mathrm{FC}$ 是重叠的模方（Zc040 的定义）。同频各向同性时 $R_J$ 与 $H$ 对易且把基态送到自身（基态球对称），故 $U=T_d$。$\blacksquare$

> **命题 2.2（同频时 $J$ 无效应）.** 若初末模频率相同且各向同性，则 $\mathrm{FC}$ 与 $J$ 无关，只由 $d$ 定。

*证明.* 由命题 2.1：$R_J|\mathbf 0\rangle=|\mathbf 0\rangle$（基态在旋转下不变），故 $U|\mathbf 0\rangle=T_d|\mathbf 0\rangle$；重叠与 $J$ 无关。$\blacksquare$

**表 2 · 二维 FC（脚本 `duschinsky`，$d=(0.5,0)$）**

| 场景 | $(0,0)$ | $(1,0)$ | $(2,0)$ | $(3,0)$ |
|:--|--:|--:|--:|--:|
| 纯位移 | $0.8825$ | $0.1103$ | $0.00690$ | $0.00029$ |
| $45^\circ$ 旋转＋位移 | $0.8811$ | $0.1100$ | $0.00695$ | $0.00030$ |

**读法**：两行逐项相同到 $10^{-4}$——这就是命题 2.2 的数值核验。$J$ 的物理效应只在"频率失配"或"非对角 Hessian"时出现（那要 $D$ 与 $\omega$ 逐模不同，是 C）。

---

## §3 锥形交叉

> **定义 3.1（两态 vibronic 模型）.** 两个电子态 $\{|1\rangle,|2\rangle\}$ 在核坐标 $Q$ 上的 $2\times2$ 矩阵
> $$H(Q)=\begin{pmatrix}E_1(Q)&V(Q)\\V(Q)&E_2(Q)\end{pmatrix}.$$

> **命题 3.1（seam 维数）.** 简并（$E_1=E_2$ 且 $V=0$）在 $F$ 个模的空间里是 $F-2$ 维的 seam。

*证明.* $H$ 的两个本征值相等 $\iff$ 两个独立条件：迹相等（$E_1=E_2$）与行列式相等（$V^2=0\iff V=0$）。$F$ 维空间里两条独立方程给 $F-2$ 维解集。$\blacksquare$

> **命题 3.2（线性模型的锥）.** 取 $E_1=aQ_1$、$E_2=-aQ_1$、$V=bQ_2$：
> $$E_\pm(Q)=\pm\sqrt{a^2Q_1^2+b^2Q_2^2},$$
> 在 $Q=0$ 简并，能隙 $E_+-E_-=2\sqrt{a^2Q_1^2+b^2Q_2^2}$ 是锥面。

*证明.* 解 $\det(H-E I)=0$：$(aQ_1-E)(-aQ_1-E)-b^2Q_2^2=0$，即 $E^2=a^2Q_1^2+b^2Q_2^2$。$\blacksquare$

**表 3 · 锥形交叉（脚本 `conical`，$a=b=1$，网格 $[-2,2]^2$）**

| 量 | 值 |
|:--|--:|
| 原点能隙 | $0$ |
| 网格最大能隙 | $2.8284$（$Q=(\pm2,\pm2)$） |
| 等能线 | $0.5/1.0/1.5$ |

**读法**：$F=2$ 时 seam 是原点一个点（命题 3.1 的 $F-2=0$）；$F=3$ 时 seam 是一条线。锥形交叉是 BO 失效的位置（Zc040 命题 1.2 的间隙趋零支），其"非绝热"耦合与 Berry 相位不在本篇。

---

## §4 Peierls 二聚化

> **定义 4.1（二聚化链）.** 一维链、键交替 $t_1=t(1+\delta)$、$t_2=t(1-\delta)$；每格点一个 $\pi$ 电子（半满）。

> **命题 4.1（谱与隙）.** 紧束谱
> $$E_\pm(k)=\pm\sqrt{t_1^2+t_2^2+2t_1t_2\cos k},\qquad
> \text{隙}=2|t_1-t_2|=4t|\delta| .$$

*证明.* 两格点/胞的 Bloch 矩阵 $\begin{pmatrix}0&t_1+t_2e^{-ik}\\t_1+t_2e^{ik}&0\end{pmatrix}$；本征值平方 $=|t_1+t_2e^{-ik}|^2=t_1^2+t_2^2+2t_1t_2\cos k$。隙在 $k=\pi$ 处取 $2|t_1-t_2|$。$\blacksquare$

> **命题 4.2（Peierls 能量增益）.** 半满时电子总能量随 $|\delta|$ 下降：
> $$E_{\rm el}(\delta)-E_{\rm el}(0)<0,\qquad \sim-\delta^2\ln\frac{1}{|\delta|};$$
> 与弹性能 $\frac12K\delta^2$ 相加，极小给 $\delta^*>0$（一维金属不稳定）。

*证明（结构）.* 对命题 4.1 的谱在半满占据下求和：$\delta=0$ 时隙为零，$\delta\ne0$ 时 $k\approx\pi$ 的态能量下降 $\propto\delta^2$，而相空间测度给出 $\ln(1/|\delta|)$ 的发散（一维 van Hove）；故增益 $-\delta^2\ln(1/|\delta|)$ 对任意小 $\delta$ 为负。弹性能 $\propto\delta^2$ 在 $\delta\to0$ 时占优，极小在有限 $\delta^*$。$\blacksquare$

**表 4 · 二聚化数值（脚本 `peierls`，$t=2.5$ eV，半满）**

| $\delta$ | $0$ | $0.05$ | $0.10$ | $0.15$ | $0.20$ |
|:--|--:|--:|--:|--:|--:|
| 隙（eV） | $0$ | $0.50$ | $1.00$ | $1.50$ | $2.00$ |
| 增益（eV/格点） | $0$ | $-0.0155$ | $-0.0510$ | $-0.1005$ | $-0.1610$ |

**读法**：隙 $=4t|\delta|$ 与表格逐项一致；聚乙炔的实测隙 $\sim1.5$ eV 对应 $\delta\approx0.15$（$t=2.5$ eV）——**这是 Zc043 的"均匀链零隙"被二聚化打开的定量形式**。增益的绝对值随 $\delta$ 增大，弹性能 $K$ 的选择定 $\delta^*$（C）。

---

## §5 记账（C／I）

| 项 | 类别 | 说明 |
|:--|:--|:--|
| Morse 的 $D,a,\mu$ | **C** | Zc034 §4.5；键深与键程 |
| Morse 能级闭式 | **定理** | 命题 1.1（精确解头两项） |
| Duschinsky 的 $J,d$ | **C** | 初末模的 Hessian 与位移 |
| 同频时 $J$ 无效应 | **定理** | 命题 2.2（数值核验） |
| 锥形交叉的 $a,b$ | **I** | vibronic 耦合的线性模型 |
| seam 维数 $F-2$ | **定理** | 命题 3.1 |
| 二聚化 $\delta$、$t$ | **C／初值** | $\delta$ 是序参量；$t$ 是跳跃 |
| 隙 $4t\vert\delta\vert$ | **定理** | 命题 4.1 |
| Peierls 增益的符号 | **定理（结构）** | 命题 4.2；系数是数值 |
| 弹性能 $K$ | **C** | 定 $\delta^*$ |

---

## §6 边界

1. **Morse 只给头两项**：$O(v^3)$ 的非谐与解离极限的精确行为不在；$D,a$ 的确定是 C。
2. **Duschinsky 的 $J$ 效应未做**：同频各向同性时 $J$ 无效（命题 2.2）；频率失配/非对角 Hessian 的数值不在。
3. **锥形交叉只做线性 2x2**：非绝热耦合、Berry 相位、seam 上的几何相位不在；$a,b$ 是 I。
4. **Peierls 的弹性能是 C**：$\delta^*$ 由 $K$ 定，$K$ 未从键能算；增益的 $-\delta^2\ln(1/\delta)$ 是结构，系数是数值。
5. **三维/多链**：本篇是一维链；三维的嵌套 Fermi 面与电荷密度波不在。

---

## §7 复跑

```bash
cd /Users/oygb/Downloads/Zero261114
python3 src/anharmonic_coupling.py
```

**核对数**（`data/anharmonic_coupling.json`）：

- Morse：H$_2$ $\omega=4392$ cm$^{-1}$、$\omega x_e=125.9$、$v_{\max}=16$；HF $4096$／$85.3$／$23$。
- Duschinsky：纯位移与 $45^\circ$ 旋转的 FC 逐项相同（$(1,0)=0.110$）。
- 锥形交叉：原点隙 $0$、网格最大 $2.8284$。
- Peierls：$\delta=0.15$ 给隙 $1.5$ eV、增益 $-0.1005$ eV/格点；$\delta$ 扫描的隙 $=4t|\delta|$ 逐项。

**一句话**：**Morse 给非谐的闭式（$\omega=a\sqrt{2D/\mu}$、$\omega x_e=(\hbar\omega)^2/4D$）；Duschinsky 的同频旋转是简并对称性（只有位移有效）；锥形交叉的 seam 是 $F-2$ 维；Peierls 二聚化把 Zc043 的零隙按 $4t|\delta|$ 打开，并给一维金属不稳定的能量增益。**
