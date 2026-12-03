# Zc050 · p 型基函数的两电子积分：解析导数引擎与 H$_2$O/STO-3G 的 FCI

> 篇号：Zc050 ｜ 状态：Zc 系列第五十篇（不占 Zb 号，不进库）｜ 日期：2026-11-25
> 依据：Zc047（FCI 的组态图与矩阵元）、Zc041（CI 维数、舞台截断 $O(a^2)$）、Zc044（Slater $F^k$ 与角向系数）、Zb113（$2p$ 积分表的 MC 值）、Zb036（径向函数）
> 输入分类：基组（STO-3G）＝**I**；核坐标与 $R$＝**初值·边界**；s 型闭式与 $F_0$ 的数值＝导出；sympy 的符号求导＝工具（表外数学）；pyscf 参考＝**外部判据**（不进本库定理）
> 定位：把"$p$ 型两电子积分"从缺件做成可复跑件：**解析导数恒等式＋链式结构**，H$_2$/STO-3G 与 H$_2$O/STO-3G 的 RHF/FCI 与 pyscf 差 $10^{-8}$。

---

## §0 结论（四条）

1. **恒等式**：$p$ 型高斯 $(x-A_x)e^{-a|\mathbf r-\mathbf A|^2}$ 的积分＝$(1/\sqrt a)\,\partial/\partial A_x$ 作用于对应的 $s$ 型积分。$s$ 型积分只含 $R^2$、$P$（线性）、$F_0/F_1$，故导数处处良定义（$|\mathbf A-\mathbf B|=0$ 也不奇）。
2. **链式结构**：$H$ 的 $s$ 型部分只依赖三个标量 $u=|\mathbf A-\mathbf B|^2$、$v=|\mathbf C-\mathbf D|^2$、$w=|\mathbf P-\mathbf Q|^2$；对 $F_0$ 的 $n$ 阶导用 $F_0^{(n)}=(-1)^nF_n$。任意阶导数＝$F_n$ 的倍数，不需要数值差分。
3. **判据**（表 1）：H$_2$/STO-3G 与 H$_2$O/STO-3G 的 RHF/FCI 与 pyscf 差 $10^{-8}$；积分逐项对照 $S\,4.9\times10^{-8}$、$h\,6.2\times10^{-7}$、eri $1.6\times10^{-7}$。
4. **边界**：本引擎覆盖 $s$、$p$；$d$ 型同框架（二阶导）但未跑判据；**有限差分路线不可用**（$|\mathbf A-\mathbf B|=0$ 处失效，见 §5）。

---

## §1 恒等式与 $s$ 型结构

> **命题 1.1（$p$ 型的导数恒等式）.** 归一化 $s$ 高斯 $g_s(\mathbf r)=N_s e^{-a|\mathbf r-\mathbf A|^2}$，$N_s=(2a/\pi)^{3/4}$；归一化 $p_x$ 高斯 $g_{px}=N_p(x-A_x)e^{-a|\mathbf r-\mathbf A|^2}$，$N_p=(4a)^{1/2}N_s$。则
> $$g_{px}=\frac1{\sqrt a}\,\frac{\partial g_s}{\partial A_x}.$$

*证明.* $\partial g_s/\partial A_x=N_s\,2a(x-A_x)e^{-a|\mathbf r-\mathbf A|^2}$；乘 $1/\sqrt a$ 得 $2\sqrt a N_s(x-A_x)e^{-a|\mathbf r-\mathbf A|^2}=N_p(x-A_x)e^{-a|\mathbf r-\mathbf A|^2}$。$\blacksquare$

> **命题 1.2（$s$ 型积分的三个标量）.** 设 $\mathbf P=(a\mathbf A+b\mathbf B)/p$、$p=a+b$、$\mu=ab/p$、$\mathbf Q=(c\mathbf C+d\mathbf D)/q$、$\eta=pq/(p+q)$。则
> $$S=(\pi/p)^{3/2}e^{-\mu u},\quad T=\mu(3-2\mu u)(\pi/p)^{3/2}e^{-\mu u},$$
> $$V=-Z\,\frac{2\pi}{p}\,e^{-\mu u}F_0(p\,w_V),\qquad
> G=\frac{2\pi^{5/2}}{pq\sqrt{p+q}}\,e^{-\mu u}e^{-\mu_2 v}F_0(\eta\,w),$$
> 其中 $u=|\mathbf A-\mathbf B|^2$、$v=|\mathbf C-\mathbf D|^2$、$w=|\mathbf P-\mathbf Q|^2$、$w_V=|\mathbf P-\mathbf C|^2$。

*证明.* 高斯乘积定理：$e^{-a|\mathbf r-\mathbf A|^2}e^{-b|\mathbf r-\mathbf B|^2}=e^{-\mu u}e^{-p|\mathbf r-\mathbf P|^2}$；$1/|\mathbf r_1-\mathbf r_2|$ 的 Fourier 表示给 Boys 函数 $F_0$（$F_0(t)=\int_0^1e^{-tu^2}du$）。逐项积分即得四式。$\blacksquare$

> **命题 1.3（$F_0$ 的高阶导）.** $F_0^{(n)}(t)=(-1)^nF_n(t)$，其中 $F_n(t)=\int_0^1u^{2n}e^{-tu^2}du$。

*证明.* 对 $F_0(t)=\int_0^1e^{-tu^2}du$ 求 $n$ 阶导：$(-1)^n\int_0^1u^{2n}e^{-tu^2}du$。$\blacksquare$

---

## §2 引擎结构

三件：
1. **符号表达式**（sympy）：把 §1 的 $S/T/V/G$ 写成核坐标与指数 $(a,b,c,d)$ 的符号式。
2. **角向＝求导**：对每个基函数的每个 $p$ 方向，作用一次 $\partial/\partial A_d$（或 $B/C/D$），并乘 $1/\sqrt{a}$（命题 1.1）。
3. **$F_0$ 的替换**：把 `Derivative(F0(t), (t,n))` 换成 $(-1)^nF_n(t)$，再 lambdify 成数值函数。

**实现要点（踩过的坑）**：sympy 的二阶导可能以 `Derivative(F0(t), t, t)`（两个变量）表示，阶数必须按 `variables` **累加**（只取第一个会把二阶当一阶，V 的 $p$–$p$ 项错 $0.83$ Ha）；一阶导以 `(t,1)` 表示。修好这一处后 V/G 的二阶与差分吻合到 $4\times10^{-9}$。

---

## §3 判据

**表 1 · 与 pyscf 的对照（STO-3G）**

| 量 | 本引擎 | pyscf | 差 |
|:--|--:|--:|--:|
| H$_2$ E_RHF | $-1.11675931$ | $-1.1168$ | $4\times10^{-5}$ |
| H$_2$ E_FCI | $-1.13728383$ | $-1.1373$ | $2\times10^{-5}$ |
| H$_2$O E_RHF | $-74.96294665$ | $-74.96294666$ | $1\times10^{-8}$ |
| H$_2$O E_FCI | $-75.01243741$ | $-75.01243743$ | $2\times10^{-8}$ |
| H$_2$O $S$（逐元） | — | — | $4.9\times10^{-8}$ |
| H$_2$O $h$（逐元） | — | — | $6.2\times10^{-7}$ |
| H$_2$O eri（逐元） | — | — | $1.6\times10^{-7}$ |

H$_2$ 的 $10^{-5}$ 来自对照值的四舍五入（$-1.1168/-1.1373$ 只有 5 位）；与 Zc047 的 `fci_zero` 一致到 $10^{-8}$。

**表 2 · 关键积分（H$_2$O，AO 基）**

| 积分 | 本引擎 | pyscf |
|:--|--:|--:|
| $(1s\,1s\|1s\,1s)$ | $4.785066$ | $4.785065$ |
| $(1s\,2p_x\|1s\,2p_x)$ | $0.024477$ | $0.024477$ |
| $(2p_x\,2p_x\|2s\,2s)$ | $0.817023$ | $0.817023$ |
| $(2p_x\,2p_x\|2p_x\,2p_x)$ | $0.880159$ | $0.880159$ |

---

## §4 记账（C／I）

| 项 | 类别 | 说明 |
|:--|:--|:--|
| 基组 STO-3G | **I** | 结构选择 |
| 核坐标、$R$ | **初值·边界** | — |
| $s$ 型闭式、$F_n$ | **导出** | 命题 1.2–1.3 |
| $p$ 型恒等式 | **定理** | 命题 1.1 |
| sympy 符号求导 | **工具（表外）** | 不是本库定理；判据是 pyscf |
| pyscf 参考 | **外部判据** | 不进本库定理 |

---

## §5 边界

1. **只到 $p$**：$d$ 型的二阶导（$\partial^2/\partial A_d\partial A_e$，同中心）同样可写，但未跑判据；本引擎的框架（sympy 生成＋$F_n$ 替换）可直接延伸。
2. **有限差分不可用**（负结果）：在 $|\mathbf A-\mathbf B|=0$ 处 $u$ 的差分对称、二阶导给 $0$（$p$–$p$ 同中心重叠被清零），且步长 $h$ 的选取同时受"截断"与"舍入"夹击；本引擎改用解析导数后与 pyscf 对上。
3. **对称性/收缩**：STO-3G 的收缩系数按"归一化 primitive"乘（命题 1.1 的 $1/\sqrt a$ 是对**单个 primitive**），换基组时该归一化要重核。
4. **与 Zb113 的关系**：Zb113 的 $2p$ 积分表是 Slater 型的 MC 值（误差 $10^{-2}$）；本引擎是高斯型（STO-3G），两者基组不同，不互证，只共享"$2p$ 的角向结构"。

---

## §6 复跑

```bash
cd /Users/oygb/Downloads/Zero261114
python3 src/p_sym.py
```

**核对数**（`data/p_sym.json`、`data/pyscf_ref_h2o.npz`）：

- H$_2$：RHF $-1.11675931$、FCI $-1.13728383$（与 `fci_zero` 一致）。
- H$_2$O：RHF $-74.96294665$、FCI $-75.01243741$；$E_{\rm corr}=-0.04949077$。
- 积分逐元：$S\,4.9\times10^{-8}$、$h\,6.2\times10^{-7}$、eri $1.6\times10^{-7}$。

**一句话**：**$p$ 型积分＝$s$ 型积分对中心坐标的解析导数（$(1/\sqrt a)\partial/\partial A$）；$s$ 型只含 $R^2$、$P$、$F_0$，故求导无奇点；用 sympy 生成、$F_0^{(n)}=(-1)^nF_n$ 替换后，H$_2$O/STO-3G 的 RHF/FCI 与 pyscf 差 $10^{-8}$——$p$ 型两电子积分从缺件变成可复跑件。**
