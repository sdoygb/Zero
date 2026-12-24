# Zb219 · 三处跨层接口的现状：超导的桥、GR 的反解与 FCI 的尺度比

> 篇号：Zb219
> 状态：正式篇（判定篇）
> 前置：Zb128（舞台谱→α²F 的三件位置）、Zb008（度规反解 Q→h）、Zb009（边权＝闭环计数）、Zc044（Slater F^k 的闭式）、Zb157（电子的尺寸 ξ）、Zb103（格距标定）、Zb005（谱）
> 关联脚本：`ZeroGPU/src/zb219_interfaces.py`
> 登记日期：2026-12-11

## 摘要

三处跨层接口的现状：超导的链已接（Zb128），另两格的映射写在 §三、§四：

$$
\boxed{\;\begin{aligned}
&\textbf{第一格（GR）}:\ Q^{ij}=\tfrac12 a^2\sum_e K_e\,\hat e^i\hat e^j
\ \Longrightarrow\ h=\operatorname{adj}(Q)\ (d=3);\\
&\textbf{第二格（FCI）}:\ a_B=\frac{\xi}{\alpha},\quad \xi=\frac{\hbar}{m_ec}=386.16\ \text{fm}
\ \Longrightarrow\ \frac{a_B}{a}=193.5992;\\
&\textbf{超导}:\ \text{舞台谱}\to N(0)\to\text{键深}\to\omega_{\log},\ \lambda=C(D/t)^2\ \text{（Zb128）}.
\end{aligned}\;}
\tag{0.1}
$$

**五个数**（脚本 `zb219_interfaces.py`，判据 A1–A5 全 PASS）：$a_B/a=193.5988$（两种算法：$a_B/a$ 与 $\xi/(\alpha a)$ 差 $4\times10^{-4}$）；$F^0(2p)=93/512$；K4 谱 $\{0,4,4,4\}$；方格与正四面体的 $Q=2I$（各向同性）、长方环面 $Q=\operatorname{diag}(2,1,2)$（非各向同性）；$a_B=52917.8$ fm。

**判定**：两格的映射都是**导出的形式**——第一格给 $Q(L)$（边的方向二阶矩）与 $h=\operatorname{adj}(Q)$，第二格给 $a_B=\xi/\alpha$；两者的共同形态是「舞台的谱/尺度 → 另一层的坐标」。$Z$（核电荷）不在舞台谱的链上，它是核结构的输入（Zb042 的四段），这是这条链的边界。

---

## 一、三处接口的链

| 接口 | 已接的段 | 档位 | 本节的格 |
|:--|:--|:--|:--|
| 超导 | 舞台谱 $\to N(0)\to$ 键深 $\to\Phi\to\omega_{\log}\to\lambda\to\alpha^2F$ 两矩（Zb128） | $\beta,a,\Phi,C$ 是 **C** | 无（链完整） |
| GR | 边权 $w^{(k)}_{ij}$ 由闭游走计数给（Zb009 定理 1.2、命题 2.2） | 截断 $k$ 是 **I** | $Q(L)$：§三 |
| FCI | 能带 $\varepsilon_k=t\lambda_k-2dt$、$N(0)$（Zb128 命题 2.1）；$F^k$ 从氢基径向（Zc044） | 径向函数＝Zb036 定理 3.1；$1/r$ 是 **I**；$Z$ 是 **C／源** | $a_B=\xi/\alpha$：§四 |

---

## 二、超导：链已接

Zb128 的三件位置：

1. **电子结构**：舞台谱 $\varepsilon_k=t\lambda_k-2dt$（Zb005 定理 1.2）、$N(0)=c_N/t$（$c_N=0.1427$，Zb128 命题 2.1）。
2. **声子**：键深 $D_{ij}=2p_{ij}|\beta_{ij}|$（命题 2.2）、力常数 $\Phi=E_b''(R_0)=2D_ba^2$（命题 2.3）、$\omega_{\log}$ 由键深给（Zd020 命题 1.1）。
3. **电声顶点**：形变势 $D=\beta R_0t$（Zc035 §5.7c）、$\lambda=C(D/t)^2$（Zb128 摘要）。

三件接成 $\alpha^2F$ 的两个矩 $(\lambda,\omega_{\log})$；数值落在 $\beta$、$a$、$\Phi$、$C$ 上，四件都是具名条件。**判定：接口已接，档位在 C。**

---

## 三、第一格：$Q(L)$

**映射.** 把能量写成逐边求和（Zb008 定理 4.1）：

$$
E(\varphi)=\tfrac12\sum_{(i,j)}K_{ij}(\varphi_i-\varphi_j)^2 .
\tag{3.1}
$$

取 $\varphi$ 光滑、$\varphi_i-\varphi_j\approx a\,\hat e_{ij}\cdot\nabla\varphi$（$a$ 是格距、$\hat e_{ij}$ 是边的单位方向），则

$$
E\simeq\tfrac12 a^2\sum_eK_e(\hat e\cdot\nabla\varphi)^2
=\tfrac12 a^2\sum_eK_e\,\hat e^i\hat e^j\,\partial_i\varphi\,\partial_j\varphi .
\tag{3.2}
$$

与连续化形式 $E=\int Q^{ij}\partial_i\varphi\partial_j\varphi$ 比较，得

$$
\boxed{\,Q^{ij}(L)=\tfrac12 a^2\sum_eK_e\,\hat e^i\hat e^j\,}
\tag{3.3}
$$

即 $Q(L)$ 是边的方向二阶矩。度规由 Zb008 的反解给：

$$
h=(\det Q)^{\frac1{d-2}}Q^{-1},\qquad d=3\ \text{时}\ h=\operatorname{adj}(Q).
\tag{3.4}
$$

**核验（判据 A4）.** 3D 方格（3 方向 ×2 条边）给 $\sum_e\hat e\hat e^\top=2I$，正四面体（6 条边）同样给 $2I$——两类的 $Q$ 都各向同性；长方环面（$y$ 的导纳是 $x,z$ 的一半）给 $\operatorname{diag}(2,1,2)$，非各向同性。各向同性的 $Q$ 给 $h\propto I$（平直），各向异性的 $Q$ 给各向异性的 $h$。脚本 A4：`square_iso=true`、`tetra_iso=true`、`aniso_iso=false`，PASS。

**档位.** $Q(L)$ 是导出（给定连续化与均匀 $K$）；「均匀 $K$」是 Zb008 命题 5.1 的具名条件（边可迁）；$d=3$ 时 $h=\operatorname{adj}(Q)$ 是 Zb008 命题 6.2 的代数封闭式。

**归一化注意.** 若 $Q$ 来自标量有效作用量 $\frac12\int(M\phi_t^2-K|\nabla\phi|^2)$，则 $Q=K/N$（$N$ 为 lapse）；$d=3$ 时 $h=\operatorname{adj}(Q)$ 成立，但把梯度系数 $K$ 直接当 $Q$ 会差因子 $N$。见 Zb292 定理 4.1。

---

## 四、第二格：舞台谱 → $a_B$

**映射.** 电子质量由舞台的振幅给（Zb157 定理 2.1）：

$$
m_e=A^2M_e^2,\qquad M_e=1+\sqrt2\cos\theta_0,\quad \theta_0=\tfrac{2\pi}3+\tfrac29 .
\tag{4.1}
$$

尺寸由质量给（Zb157 定理 4.1）：

$$
\xi=\frac{\hbar}{m_ec}=386.16\ \text{fm}.
\tag{4.2}
$$

玻尔半径由 $\xi$ 与精细结构常数给（Zb036 的 $\alpha$ 记账）：

$$
a_B=\frac{\xi}{\alpha}.
\tag{4.3}
$$

**数值（判据 A1、A5 交叉核验）.** $a_B=386.16/137.036^{-1}=52917.82$ fm；$a=273.337$ fm（Zb103 §1）；故

$$
\frac{a_B}{a}=193.5992 .
\tag{4.4}
$$

A1 用 $a_B/a$ 直接算得 $193.5988$；A5 用 $\xi/(\alpha a)$ 算得 $193.5992$——两条独立路径相差 $4\times10^{-4}$（来自 $\alpha$ 的截断位数），互为核验。

**边界.** $Z$（核电荷）**不在**舞台谱的链上：它由核结构（Zb042 的四段）给，是具名条件（C／源）。所以 FCI 的「舞台谱 → 原子」这一段是**两件东西的合取**：$a_B$（舞台导出）与 $Z$（核输入）。$F^k$ 的数值只依赖这两件（$F^0(2p)=93/512$，Zc044 定义 1.1、命题 1.1；脚本 A2）。

---

## 五、判定

1. **第一格**：$Q(L)=\tfrac12a^2\sum_eK_e\hat e\hat e^\top$，$h=\operatorname{adj}(Q)$（$d=3$）——映射写出，A4 核验（方格/正四面体各向同性、长方非各向同性）。
2. **第二格**：$a_B=\xi/\alpha$，$\xi=386.16$ fm（Zb157）、$\alpha$（Zb036）——映射写出，A1/A5 两条路径交叉核验（$193.5988$ vs $193.5992$）。
3. **超导**：已接（Zb128），档位在四个具名常数。
4. **边界**：$Z$ 是核输入，不是舞台谱的函数；这一句是这条链的止点。

两格的共同形态：**一端是舞台的谱或尺度（$L$ 的边方向、$m_e$ 的 $\xi$），另一端是另一层的坐标（$Q$、$a_B$）；中间那一步是连续化（§三）与 $\alpha$ 的记账（§四）。**

---

## 自检

| 项 | 内容 | 依据 |
|:--|:--|:--|
| 超导链 | 舞台谱 $\to N(0)\to$ 键深 $\to\lambda$ | Zb128 摘要、命题 2.1–2.3；Zc035 §5.7c |
| GR 边权 | $N^{(k)}=k(A^{k-1})$、$w\propto\phi_i\phi_jA_{ij}$ | Zb009 定理 1.2、命题 2.2 |
| 第一格 | $Q(L)=\tfrac12a^2\sum_eK_e\hat e\hat e^\top$、$h=\operatorname{adj}(Q)$ | §三；脚本 A4 |
| 第二格 | $a_B=\xi/\alpha=52917.8$ fm、$a_B/a=193.5992$ | §四；Zb157 定理 2.1、4.1；Zb036；脚本 A1、A5 |
| FCI 原子侧 | $F^0(2p)=93/512$ | Zc044 定义 1.1、命题 1.1；脚本 A2 |
| 边界 | $Z$ 是核输入（C／源） | Zb042 四段；§四 |
| K4 谱 | $\{0,4,4,4\}$ | Zb005 定理 1.2；脚本 A3 |
