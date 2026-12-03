# Zb109 · 有限维的 Rayleigh–Schrödinger 微扰：非简并、简并与二阶修正

> 篇号：Zb109
> 状态：正式篇（推导篇）
> 前置：Zb018（有限维谱定理与投影算符）、Zb020（自旋与对易子；可选）
> 登记日期：2026-11-24

## 摘要

本篇把微扰论写成有限维的投影代数，并给出三条定理与一条充分判据：

$$
\boxed{\;\begin{aligned}
&\textbf{一阶}:\ E_n^{(1)}=\langle n|V|n\rangle;\\
&\textbf{二阶}:\ E_n^{(2)}=\sum_{m\ne n}\frac{|\langle m|V|n\rangle|^2}{E_n-E_m};\\
&\textbf{简并}:\ \text{在简并子空间 }D\text{ 上对角化 }V\big|_D\ \Longrightarrow\ \text{分裂};\\
&\textbf{收敛充分条件}:\ \|V\|<\frac12\min_{n\ne m}|E_n-E_m|\ \Longrightarrow\ \text{级数收敛}.
\end{aligned}\;}
\tag{0.1}
$$

**五条正面结果**：

1. **一阶**（定理 1.1）：$E_n^{(1)}=\langle n|V|n\rangle$；一阶态修正 $\psi_n^{(1)}=\sum_{m\ne n}|m\rangle\frac{\langle m|V|n\rangle}{E_n-E_m}$。
2. **二阶**（定理 1.2）：$E_n^{(2)}=\sum_{m\ne n}\frac{|\langle m|V|n\rangle|^2}{E_n-E_m}$；符号由间隙定（向低能态的耦合给负）。
3. **简并**（定理 2.1）：$V$ 在简并子空间上的投影对角化；一阶分裂是 $V|_D$ 的本征值。
4. **判据**（命题 3.1）：$\|V\|<\frac12\min|E_n-E_m|$ 时 Neumann 级数收敛；$2\times2$ 的精确解与二阶的差可算（表 1）。
5. **记账**：$H_0$ 的谱是导出（Zb018）；$V$ 是具名条件（C）；小参数 $\lambda$ 是结构选择（I）。

**一处读法**：$2\times2$ 的基态二阶 $E^{(2)}=-V^2/\Delta$ 与精确解的差在 $V/\Delta\ll1$ 时是 $O(V^4/\Delta^3)$——这是"微扰可用"的定量刻度。

---

## §1 设置与一阶

> **定义 1.1（微扰设置）.** 有限维 Hilbert 空间 $\mathcal H$、自伴 $H_0$、$V$；$H(\lambda)=H_0+\lambda V$，$\lambda\in\mathbb R$ 是小参数。$H_0|n\rangle=E_n|n\rangle$（Zb018 定理 1.2 给正交本征基）。

> **假设 1.1（非简并）.** 本节内 $E_n$ 互不相同。

> **定理 1.1（一阶）.** $E_n(\lambda)=E_n+\lambda E_n^{(1)}+O(\lambda^2)$ 且
> $$E_n^{(1)}=\langle n|V|n\rangle,\qquad
> \psi_n^{(1)}=\sum_{m\ne n}\frac{\langle m|V|n\rangle}{E_n-E_m}|m\rangle .$$

*证明.* 把 $H(\lambda)|\psi_n(\lambda)\rangle=E_n(\lambda)|\psi_n(\lambda)\rangle$ 按 $\lambda$ 展开：$|\psi_n\rangle=|n\rangle+\lambda\psi_n^{(1)}+\cdots$、$E_n(\lambda)=E_n+\lambda E_n^{(1)}+\cdots$。$O(\lambda)$ 的方程
$$(H_0-E_n)\psi_n^{(1)}=(E_n^{(1)}-V)|n\rangle .$$
左乘 $\langle n|$：左边 $\langle n|(H_0-E_n)=0$，故 $E_n^{(1)}=\langle n|V|n\rangle$。再左乘 $\langle m|$（$m\ne n$）：$(E_m-E_n)\langle m|\psi_n^{(1)}\rangle=-\langle m|V|n\rangle$，故分量如式；取 $\langle n|\psi_n^{(1)}\rangle=0$ 的规范。$\blacksquare$

---

## §2 二阶

> **定理 1.2（二阶）.** $$E_n^{(2)}=\sum_{m\ne n}\frac{|\langle m|V|n\rangle|^2}{E_n-E_m}.$$

*证明.* $O(\lambda^2)$ 的方程
$$(H_0-E_n)\psi_n^{(2)}=(E_n^{(1)}-V)\psi_n^{(1)}+E_n^{(2)}|n\rangle .$$
左乘 $\langle n|$：左边为零，得 $E_n^{(2)}=\langle n|V|\psi_n^{(1)}\rangle=\sum_{m\ne n}\frac{\langle n|V|m\rangle\langle m|V|n\rangle}{E_n-E_m}$，即上式。$\blacksquare$

**读法**：二阶的符号由分母定——向**低能**态（$E_m<E_n$）的耦合给负贡献、向**高能**态给正。基态只有高能态可耦合，故基态二阶恒负（"关联能压低基态"的代数内容）。

---

## §3 简并

> **定理 2.1（简并一阶）.** 设 $D=\operatorname{span}\{|n_1\rangle,\dots,|n_k\rangle\}$ 是 $H_0$ 的简并子空间（同一 $E_D$）。则一阶分裂由 $V$ 在 $D$ 上的投影 $V_D=P_DVP_D$ 的本征值给：
> $$E_{D,\alpha}^{(1)}=\mu_\alpha\quad(\mu_\alpha\ \text{是}\ V_D\ \text{的本征值}),$$
> 一阶本征态是 $V_D$ 的本征向量。

*证明.* 在 $D$ 内，$O(\lambda)$ 方程 $(H_0-E_D)\psi^{(1)}=(E^{(1)}-V)\psi^{(0)}$ 的两边投影到 $D$：左边为零（$D$ 上 $H_0=E_D$），故 $V_D\psi^{(0)}=E^{(1)}\psi^{(0)}$——即 $V_D$ 的本征方程。$\blacksquare$

**读法**：简并微扰的"先对角化 $V_D$"不是技巧，是 $D$ 上 $H_0$ 为标量的代数后果。一阶分裂后，二阶用分裂后的子空间按定理 1.2 算。

---

## §4 判据与 2x2 闭式

> **命题 3.1（收敛的充分条件）.** 若 $\|V\|<\frac12\min_{n\ne m}|E_n-E_m|$，则微扰级数收敛。

*证明.* 把 $H_0-E_n$ 的逆写成 $(\Delta_n)^{-1}$，其中 $\Delta_n$ 的最小奇异值是 $\min_{m\ne n}|E_m-E_n|$；Neumann 级数 $\sum_k(V\Delta_n^{-1})^k$ 的收敛条件是 $\|V\Delta_n^{-1}\|<1$，由假设给 $\le\|V\|/\min|E_m-E_n|<\frac12$。$\blacksquare$

> **命题 3.2（2x2 的精确与二阶）.** $H=\begin{pmatrix}0&V\\V&\Delta\end{pmatrix}$ 的基态
> $$E_{\rm exact}=\frac12\bigl(\Delta-\sqrt{\Delta^2+4V^2}\bigr),\qquad
> E^{(2)}=-\frac{V^2}{\Delta};$$
> 差 $E_{\rm exact}-E^{(2)}=-\frac{V^4}{\Delta^3}+O(V^6/\Delta^5)$。

*证明.* 精确解由特征方程给；把根式按 $V/\Delta$ 展开：$\Delta\sqrt{1+4V^2/\Delta^2}=\Delta+2V^2/\Delta-2V^4/\Delta^3+\cdots$，代入即得。$\blacksquare$

**表 1 · 2x2 的精确 vs 二阶（$\Delta=1$，脚本见 §7）**

| $V$ | $E_{\rm exact}$ | $E^{(2)}$ | 差 |
|--:|--:|--:|--:|
| $0.1$ | $-0.009901$ | $-0.01$ | $+9.9\times10^{-5}$ |
| $0.3$ | $-0.083139$ | $-0.09$ | $+6.9\times10^{-3}$ |
| $0.5$ | $-0.207107$ | $-0.25$ | $+4.3\times10^{-2}$ |
| $1.0$ | $-0.618034$ | $-1.0$ | $+3.8\times10^{-1}$ |

**读法**：$V/\Delta=0.1$ 时差 $1\%$；$V/\Delta=1$ 时差 $38\%$——命题 3.1 的"$\|V\|<\Delta/2$"给出可用的边界（$V=0.5$ 差 $4\%$）。

---

## §5 记账（C／I）

| 项 | 类别 | 说明 |
|:--|:--|:--|
| $H_0$ 的谱与投影 | **导出** | Zb018 定理 1.2 |
| $V$ | **具名条件（C）** | 微扰算符；本库不规定它从哪来 |
| 小参数 $\lambda$ | **结构选择（I）** | 展开的记账参数，不是物理量 |
| 一阶／二阶／简并分裂 | **定理** | 定理 1.1／1.2／2.1 |
| 收敛判据 | **充分条件（命题 3.1）** | 不是必要条件 |

---

## §6 边界

1. **有限维**：谱是有限集，Neumann 级数在 $\|V\|$ 小于半间隙时收敛；连续谱的微扰（如原子）要另处理连续部分的求和/积分。
2. **非简并假设**：定理 1.1–1.2 要 $E_n$ 非简并；简并见定理 2.1，且简并子空间外的耦合要按分裂后的子空间重算。
3. **收敛判据是充分的**：$\|V\|<\Delta/2$ 不是必要；$V/\Delta=1$ 的 2x2 仍有精确解（表 1），只是微扰级数不收敛。
4. **不含时**：含时微扰与跃迁概率不在本篇。
5. **$V$ 的物理来源是 C**：本篇只给"给定 $V$ 后的投影代数"。

---

## §7 复跑

```bash
python3 - <<'PY'
import math
for V in [0.1, 0.3, 0.5, 1.0]:
    ex = 0.5*(1 - math.sqrt(1 + 4*V*V))
    mp2 = -V*V
    print(V, round(ex,6), round(mp2,6), round(ex-mp2,6))
PY
```

**核对数**：$V=0.1$ 给 $-0.009901/-0.01/+9.9\times10^{-5}$；$V=0.5$ 给 $-0.207107/-0.25/+0.0429$；$V=1$ 给 $-0.618034/-1.0/+0.381966$。

**一句话**：**有限维微扰论就是"在 $H_0$ 的本征基上做投影"：一阶是本征值、二阶是非对角平方除以间隙、简并是先对角化 $V_D$；收敛的充分条件是 $\|V\|$ 小于半间隙，而 $2\times2$ 的精确解给出"二阶何时够用"的刻度。**
