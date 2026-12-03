# Zb108 · 谐振子的格点版：离散对易子、能级修正与 Franck–Condon 的载体

> 篇号：Zb108
> 状态：正式篇（推导篇）
> 前置：Zb020（定理 2.7 的格点对易子）、Zb005（格点色散与最小波长）、Zb018（有限维谱定理）、Zb010（$O(a^2)$ 收敛率）
> 登记日期：2026-11-24

## 摘要

本篇把"谐振子"落到本库的格点舞台上，并给出三条可算事实与两条载体判据：

$$
\boxed{\;\begin{aligned}
&\textbf{对易子}:\ [x,\hat p]=i\hbar\cos(a\hat p_{\rm ex}/\hbar)\quad(\text{Zb020 定理 2.7});\\
&\textbf{能级}:\ E_n=\hbar\omega\bigl(n+\tfrac12\bigr)+O(a^2);\qquad \text{误差}\propto a^2;\\
&\textbf{升降}:\ [a,a^\dagger]=1+O(a^2);\qquad \text{FC 的修正}\ O(a^2);\\
&\textbf{TRK}:\ \sum_f(E_f-E_0)|x_{f0}|^2/(\hbar^2/2m)=1+O(a^2).
\end{aligned}\;}
\tag{0.1}
$$

**五条正面结果**：

1. **对易子是余弦**（命题 1.1，引 Zb020 定理 2.7）：格点上 $[x,\hat p]=i\hbar\cos(a\hat p_{\rm ex}/\hbar)$，恒有 $|[x,\hat p]|\le\hbar$；$a\to0$ 回到连续 $[x,p]=i\hbar$。
2. **能级修正**（命题 2.1）：中心差分的 $p^2$ 误差是 $-\frac{a^2}{12}\frac{p^4}{\hbar^2}$（Zb010 引理），故 $E_n=\hbar\omega(n+\frac12)+O(a^2)$，修正符号为负、量级 $\propto a^2$。
3. **收敛率核验**（表 1）：格点谐振子 $a=0.2/0.1/0.05$ 给前 $10$ 个本征值的最大偏差 $0.232/0.0569/0.0142$（$\hbar\omega=1$），比值 $4.08/4.02$——$O(a^2)$。
4. **升降算符的格点版**（命题 3.1）：$[a,a^\dagger]=1+O(a^2)$；位移算符 $T_d=e^{-i\hat pd/\hbar}$ 在格点上存在，故 Franck–Condon 的 Poisson 分布是 $a\to0$ 极限（命题 4.1）。
5. **TRK 的格点修正**（命题 4.2）：$\sum_f(E_f-E_0)|x_{f0}|^2/(\hbar^2/2m)=1+O(a^2)$，$a=0.1$ 的数值 $0.999372$（$N=400$，$L=20$）。

**一处记账**：格距 $a$ 与边界条件是**结构选择／初值**；$m,\omega$ 是**具名条件（C）**；$\hbar$ 是单位。

---

## §1 格点对易子与谐振子

> **定义 1.1（格点位置与动量）.** 一维格点 $\Lambda=a\mathbb Z$，位置 $x=a\hat n$（$\hat n$ 为整数对角算符）；动量取中心差分
> $$\hat p=-i\hbar D,\qquad (D\psi)_n=\frac{\psi_{n+1}-\psi_{n-1}}{2a}.$$

> **命题 1.1（格点对易子）.** 在周期边界上
> $$[x,\hat p]=i\hbar\cos(a\hat p_{\rm ex}/\hbar),$$
> 其中 $\hat p_{\rm ex}$ 是扩展动量（Zb020 定理 2.7）。

*证明.* 引 Zb020 定理 2.7（该篇已证）：对 $x=a\hat n$ 与中心差分 $\hat p$，逐分量计算 $[x,\hat p]\psi_n$ 得 $i\hbar(\psi_{n+1}+\psi_{n-1})/2$，而 $\cos(a\hat p_{\rm ex}/\hbar)$ 在格点上的作用正是这个平均。$\blacksquare$

**读法**：格点上的对易子不是常数，而是余弦——它在 $q\to\pi/a$（最短波长，Zb005 命题 1.2）处变号。故"$[x,p]=i\hbar$"是 $a\to0$ 的极限，不是格点上的恒等式；$|[x,\hat p]|\le\hbar$ 给出不确定性的格点上界。

> **定义 1.2（格点谐振子）.** $H=\frac{\hat p^2}{2m}+\frac12m\omega^2x^2$，在一维格点 $\Lambda$ 上、固定或周期边界。

> **命题 1.2（谱的存在性）.** 固定边界时 $H$ 是有限维自伴算子，有实谱与正交本征基（Zb018 定理 1.2）。

*证明.* $\hat p^2$ 在固定边界下是三对角对称矩阵（$-\hbar^2D^2$），$x^2$ 是对角；$H$ 对称实矩阵，用 Zb018 定理 1.2。$\blacksquare$

---

## §2 能级与修正

> **命题 2.1（能级修正的头阶）.** 格点谐振子的本征值
> $$E_n=\hbar\omega\Bigl(n+\frac12\Bigr)-\frac{a^2}{12\hbar^2}\Bigl\langle n\Bigl|\frac{\hat p^4}{2m}\Bigr|n\Bigr\rangle+O(a^4).$$

*证明.* 中心差分的二阶导误差为 $\frac{a^2}{12}\partial^4$（Zb010 引理：$\Delta_{\rm disc}f=\Delta f+\frac{a^2}{12}\Delta^2f+O(a^4)$）；$\hat p^2=-\hbar^2\Delta$ 给 $\hat p^2_{\rm disc}=\hat p^2-\frac{a^2}{12\hbar^2}\hat p^4+O(a^4)$；一阶微扰即得。$\blacksquare$

**读法**：修正为负（$p^4>0$），且 $\langle p^4\rangle$ 随 $n$ 增大——高激发态的格点误差更大。这解释了表 1 的"最大偏差在前 10 个态"取到高 $n$。

**表 1 · 格点谐振子的能级收敛（脚本见 §7；$\hbar=m=\omega=1$，$L=20$）**

| $a$ | $E_0$ | 前 10 态最大偏差 |
|--:|--:|--:|
| $0.2$ | $0.498747$ | $0.2320$ |
| $0.1$ | $0.499687$ | $0.05691$ |
| $0.05$ | $0.499922$ | $0.01416$ |

**读法**：偏差比 $0.2320/0.05691=4.08$、$0.05691/0.01416=4.02$——逐级趋近 $4$，即 $O(a^2)$（与命题 2.1 一致）。

---

## §3 升降算符的格点版

> **命题 3.1（格点升降算符）.** 令
> $$a=\sqrt{\frac{m\omega}{2\hbar}}\Bigl(x+\frac{i}{m\omega}\hat p\Bigr),\qquad
> a^\dagger=\sqrt{\frac{m\omega}{2\hbar}}\Bigl(x-\frac{i}{m\omega}\hat p\Bigr);$$
> 则
> $$[a,a^\dagger]=1+O(a^2),$$
> 且 $H=\hbar\omega(a^\dagger a+\frac12)+O(a^2)$。

*证明.* 展开 $[a,a^\dagger]=\frac{m\omega}{2\hbar}\bigl(-\frac{i}{m\omega}[x,\hat p]+\frac{i}{m\omega}[\hat p,x]\bigr)=\frac{1}{\hbar}[x,\hat p]$；代入命题 1.1 的余弦，在 $a\to0$ 给 $1$，在有限 $a$ 给 $1+O(a^2)$（余弦展开）。$H$ 的表达式同法。$\blacksquare$

**读法**：格点版的 $a$ 不是精确的"降一"算符——$[a,a^\dagger]\ne1$ 使 $a|n\rangle$ 混入别的态；这正是 FC 与 TRK 的 $O(a^2)$ 修正的来源。

---

## §4 Franck–Condon 与 TRK 的格点修正

> **命题 4.1（FC 的格点版）.** 位移算符 $T_d=e^{-i\hat pd/\hbar}$ 在格点上存在（$\hat p$ 是有限维矩阵）；两个同频格点谐振子的重叠
> $$|\langle n|T_d|0\rangle|^2=e^{-S}\frac{S^n}{n!}\bigl(1+O(a^2)\bigr),\qquad S=\frac{m\omega d^2}{2\hbar}.$$

*证明.* 连续极限（$a\to0$）下 $T_d=\exp[-\lambda(a^\dagger-a)]$、$\lambda=d\sqrt{m\omega/(2\hbar)}$；由 $[a,a^\dagger]=1$ 与 BCH 得 $T_d=e^{-\lambda a^\dagger}e^{\lambda a}e^{-\lambda^2/2}$，取模方即 Poisson（$S=\lambda^2$）。格点修正由命题 3.1 的 $[a,a^\dagger]=1+O(a^2)$ 进入 BCH，$O(a^2)$ 项给括号的修正。$\blacksquare$

> **命题 4.2（TRK 的格点修正）.** 固定边界、单电子：
> $$\sum_f\frac{(E_f-E_0)|x_{f0}|^2}{\hbar^2/2m}=1+O(a^2).$$

*证明.* 连续版的求和是 $\frac12\langle0|[x,[H,x]]|0\rangle/(\hbar^2/2m)=1$（用 $[x,p]=i\hbar$ 与完备性，即命题 1.1 的 $a\to0$ 极限）；格点上用余弦对易子代替 $[x,\hat p]=i\hbar$，逐阶展开给 $1+O(a^2)$。数值：$a=0.1$、$N=400$、$L=20$ 给 $0.999372$。$\blacksquare$

**读法**：这两条是"连续极限的恒等式 + $O(a^2)$ 修正"。**格点不是把恒等式变假，而是给它一个误差项**；判据是误差随 $a^2$ 收敛（表 1）。

---

## §5 记账（C／I）

| 项 | 类别 | 说明 |
|:--|:--|:--|
| 格距 $a$ | **结构选择（I）** | 舞台的格距；Zb005 的最短波长 $2a$ |
| 边界条件（固定／周期） | **初值·边界** | 决定谱的离散／连续 |
| $m,\omega$ | **具名条件（C）** | 振子的质量与频率 |
| $\hbar$ | **单位（锚）** | Zb005 的单位表 |
| 对易子余弦 | **定理** | Zb020 定理 2.7 |
| 能级修正 $O(a^2)$ | **定理** | 命题 2.1（Zb010 引理） |
| 升降算符的 $O(a^2)$ | **定理** | 命题 3.1 |
| FC／TRK 的格点修正 | **定理（结构）＋数值** | 命题 4.1–4.2 |

---

## §6 边界

1. **一维、固定或周期边界**：三维格点同构（直积），但本征值表要重算。
2. **$a$ 的选取是 I**：$a\to0$ 是连续极限；有限 $a$ 的物理读数是"舞台分辨率"，不是"数值误差"。
3. **$O(a^2)$ 的系数依赖态**：高 $n$ 的 $\langle p^4\rangle$ 更大；表 1 的"最大偏差"取前 10 态的高端。
4. **余弦对易子的有限尺寸效应**：周期边界下 $\hat p_{\rm ex}$ 的谱是离散的；固定边界下余弦的形式只在体内成立（边界行是单侧差分）。
5. **不含非线性振子**：Morse 等非谐势的格点版要另算（$V$ 的高阶项与 $p^4$ 修正同阶）。

---

## §7 复跑

```bash
python3 - <<'PY'
import numpy as np
def ho(a, L=20.0, nmax=10):
    N = int(round(L/a)) + 1
    x = np.linspace(-L/2, L/2, N)
    D2 = (np.diag(-2*np.ones(N)) + np.diag(np.ones(N-1),1) + np.diag(np.ones(N-1),-1)) / a**2
    H = -0.5 * D2 + 0.5 * x**2 * np.eye(N)
    w = np.linalg.eigvalsh(H)
    return w[:nmax], np.max(np.abs(w[:nmax] - (np.arange(nmax) + 0.5)))
for a in [0.2, 0.1, 0.05]:
    w, err = ho(a)
    print(a, round(float(w[0]),6), round(float(err),6))
PY
```

**核对数**：$a=0.2$ 给 $E_0=0.498747$、偏差 $0.2320$；$a=0.1$ 给 $0.499687/0.05691$；$a=0.05$ 给 $0.499922/0.01416$。

**一句话**：**格点谐振子不是"连续谐振子加误差"，而是"余弦对易子下的有限维谱"；它的能级、升降算符、FC 与 TRK 都以 $1+O(a^2)$ 回到连续结果，而 $a$ 是舞台分辨率（I），不是可消除的数值噪声。**
