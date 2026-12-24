# Zb293 · 标量扇区的源映射与张量耦合：最小应力的 TT 投影

> 篇号：Zb293
> 状态：正式篇（条件推导篇）
> 前置：Zb008（场方程形式与源映射边界）、Zb013（张量扇区两偏振）、Zb015（ADM 与 K^TT 自由数据）、Zb017（演化账）、Zb292（静态标量扇区有效度规与质量源）
> 关联脚本：`ZeroGPU/src/zb293_source_tt.py`
> 数据：`ZeroGPU/results/zb293_source_tt.json`
> 登记日期：2026-12-17

## 摘要

本篇在 **Zb008 推论 12.1 的场方程形式**与**最小耦合标量物质**两条前提下，把 Zb008 §12 边界里"源映射未证"的三步在标量扇区写成可核对的条件定理：格点标量位形经低能模连续化到连续标量场，最小应力张量 $T_{\mu\nu}=\partial_\mu\phi\partial_\nu\phi-\tfrac12 g_{\mu\nu}(\partial\phi)^2$ 在壳上守恒；$T_{\mu\nu}$ 取不同位形给不同值（$ \phi=ax$ 给纯空间非零 TT 部分）；线性化 Einstein 方程在 TT 规范下给出显式源耦合
$$
(\partial_t^2-\nabla^2)h^{\rm TT}_{ij}=16\pi G\,T^{\rm TT}_{ij}.
\tag{0.1}
$$

三条正面结果：

1. **源映射（定理 1.2）**：标量位形到 $T_{\mu\nu}$ 的映射的散度等于 $(\Box\phi)\partial_\mu\phi$，故在壳守恒；边界步骤 ①（映射）与 ②（两配置不同）在标量扇区成立。
2. **非平凡源（命题 1.3）**：取 $\phi=ax$ 的常梯度配置，$T_{ij}=\operatorname{diag}(\tfrac12,-\tfrac12,-\tfrac12)a^2$，对沿 $z$ 的波矢其 TT 投影为 $\operatorname{diag}(\tfrac12,-\tfrac12,0)a^2\ne0$。故标量物质确实有非零的 TT 源。
3. **显式张量耦合（定理 2.2）**：TT 规范的线性化 Einstein 张量为 $G^{(1)}_{ij}=\tfrac12(\partial_t^2-\nabla^2)h_{ij}$；与 $G^{(1)}_{ij}=8\pi G T^{\rm TT}_{ij}$ 合并得 (0.1)。这把 Zb015 命题 3.6／Zb017 §6 的"显式耦合形式"在标量物质与线性阶上写出。

**边界**：本篇沿用 Zb008 推论 12.1 的场方程形式与 Lovelock 前提（局域、二阶、线性、四维、光滑），不导出它们；$G$ 是单位／选择；物质限最小耦合标量；方程是线性化、非自持、无完整应力张量微观映射与非球对称动力学。张量载体见 Zb013／Zb015，其演化律的量子—物质微观来源仍是 Zb017 §6 的开放项。

---

## §1 源映射与守恒

### 1.1 输入与定义

> **前提（标量物质作用量）.** 取四维光滑 Lorentzian 时空 $(M,g)$（号差 $(-,+,+,+)$），无质量最小耦合标量
$$
S_m=-\frac12\int\sqrt{-g}\,g^{\mu\nu}\partial_\mu\phi\,\partial_\nu\phi\,d^4x .
\tag{1.1}
$$
> **定义 1.1（源映射）.** 由 (1.1) 对 $g^{\mu\nu}$ 的变分定义
$$
T_{\mu\nu}:=\partial_\mu\phi\,\partial_\nu\phi-\frac12 g_{\mu\nu}\,g^{\alpha\beta}\partial_\alpha\phi\,\partial_\beta\phi .
\tag{1.2}
$$

**连续化输入（I）.** 位形 $x\in\mathbb R^V$ 到连续标量场 $\phi$ 的映射取 Zb292 §2 的低能标量模：Bloch 最低支的逆变换 $x_v\mapsto\phi(v)$，在长波展开下保留 $q^0,q^1,q^2$ 项。对常数与仿射位形（如 $\phi=ax$）该映射在立方格点上精确到一次差；一般位形只到长波阶。这一步登记为结构选择（I），与 Zb008 边界第 ③ 步对应。

> **定理 1.2（在壳守恒）.** 在平直背景（$\partial_\alpha g_{\mu\nu}=0$）或任意背景上使用协变导数，对标量场方程 $\Box_g\phi=0$ 的任意解，(1.2) 满足
$$
\nabla^\mu T_{\mu\nu}=(\nabla^\mu\nabla_\mu\phi)\,\partial_\nu\phi=0 .
$$

*证明.* 在平直背景上直接展开：
$$
\partial^\mu T_{\mu\nu}
=(\partial^\mu\partial_\mu\phi)\partial_\nu\phi
+\partial^\mu\phi\,\partial_\mu\partial_\nu\phi
-\frac12\partial_\nu(\partial^\alpha\phi\,\partial_\alpha\phi)
=(\Box\phi)\partial_\nu\phi
+\partial^\mu\phi\,\partial_\mu\partial_\nu\phi
-\partial^\mu\phi\,\partial_\nu\partial_\mu\phi
=(\Box\phi)\partial_\nu\phi .
$$
其中中间两项相等相消；用标量场方程 $\Box\phi=0$ 得零。一般背景只多出 Christoffel 项，协变导数作用在标量上同样相消，剩 $(\Box_g\phi)\partial_\nu\phi$。$\blacksquare$

> **命题 1.3（两配置给出不同 $T$；非零 TT 源）.** 取 $\phi=ax$（$a>0$ 为常数，$x$ 为直角坐标），则 $T_{00}=a^2/2$、$T_{ij}=\operatorname{diag}(\tfrac12,-\tfrac12,-\tfrac12)a^2$（$i,j=x,y,z$）、$T_{0i}=0$。取沿 $z$ 轴传播的横波极化，TT 投影为 $\operatorname{diag}(\tfrac12,-\tfrac12,0)a^2\ne0$。另一方面 $\phi=0$ 给 $T_{\mu\nu}=0$。故 $T$ 不是常值映射。

*证明.* $\partial_x\phi=a$，其余导数为零，$(\partial\phi)^2=a^2$。代入 (1.2) 得上述对角分量。对波矢 $\hat k=e_z$，TT 投影算符为
$$
(\mathcal P_{\rm TT}T)_{ij}
=P_{ik}P_{jl}T_{kl}-\frac12P_{ij}P_{kl}T_{kl},\qquad
P_{ij}=\delta_{ij}-\hat k_i\hat k_j .
$$
$P=\operatorname{diag}(1,1,0)$；$T_{ij}$ 的空间迹为 $-a^2/2$，代入得 $\mathcal P_{\rm TT}T=\operatorname{diag}(\tfrac12,-\tfrac12,0)a^2$。$\blacksquare$

**读法.** 命题 1.3 说明标量物质不是"无方向荷"：常梯度标量场的应力在对角方向有非零 TT 部分。$T_{\mu\nu}$ 的时间分量 $T_{00}=a^2/2>0$，总能量密度正；这与 Zb017 定理 2.2"纯标量荷 $T_{ab}=\rho g_{ab}$ 只能退化为常数项"不矛盾：这里的 $T_{ab}$ 不是 $\rho g_{ab}$，它的空间部分带方向。

> **命题 1.4（振荡波源）.** 取 $\phi=a x\cos(kz-kt)$（$k>0$，已取光速 1），则 $\Box\phi=0$，且沿 $z$ 的 TT 投影为
$$
T^{\rm TT}_{xx}=-T^{\rm TT}_{yy}=\frac{a^2}{2}\cos^2(kz-kt),
\qquad T^{\rm TT}_{xy}=T^{\rm TT}_{xz}=T^{\rm TT}_{yz}=T^{\rm TT}_{zz}=0 .
$$
故源以频率 $2k$ 随时间振荡。

*证明.* $\partial_x\phi=a\cos\theta$、$\partial_z\phi=-a x k\sin\theta$、$\partial_t\phi=a x k\sin\theta$（$\theta=kz-kt$），于是 $\partial_t^2\phi=-k^2\phi$、$\partial_z^2\phi=-k^2\phi$、$\partial_x^2\phi=0$，故 $-\partial_t^2\phi+\nabla^2\phi=0$。同时 $(\partial\phi)^2=-\phi_t^2+\phi_x^2+\phi_z^2=a^2\cos^2\theta$（动量项相消）。代入 (1.2) 与 (2.3) 的 TT 投影，沿 $z$ 的 $P=\operatorname{diag}(1,1,0)$ 消去 $xz,yz,zz$ 分量，且 $T_{xx}+T_{yy}=0$，故 $\mathcal P_{\rm TT}T=\operatorname{diag}(T_{xx},T_{yy},0)$，得上述结果。脚本判据 S4 核验 $\Box\phi=0$、$T^{\rm TT}$ 的等式与时间导数的非零。$\blacksquare$

**读法（为什么这个例子重要）.** 命题 1.3 是静态常梯度；命题 1.4 是满足标量场方程的振荡解，且它的 TT 应力以 $2k$ 振荡，故线性化方程 (2.3) 的右端是一个可随时间变化、可辐射的源。它不证明辐射功率的绝对值（那依赖 $G$ 与源的单极矩归一化），但把"标量应力有非零 TT 部分"从静态构造提升到动力学配置。

**记账.** Zb008 §12 边界列了三步：①源映射 $\mathcal T:\mathcal X\to\operatorname{Sym}^2(T^*M)$；②两配置使 $\mathcal T(x)\ne\mathcal T(x')$；③从位形到连续物质场的连续化映射。本篇在最小耦合标量扇区对①（定义 1.1 与定理 1.2）、②（命题 1.3）给出显式构造，③以低能 Bloch 连续化为一笔结构选择（I）。它没有把一般物质（非标量、多分量、自旋、规范）的 $T_{ab}$ 都构造出来。

---

## §2 TT 投影与线性化张量耦合

### 2.1 TT 规范与线性化 Einstein 张量

在背景 $\eta_{\mu\nu}=\operatorname{diag}(-1,1,1,1)$ 上取 $g_{\mu\nu}=\eta_{\mu\nu}+h_{\mu\nu}$，$|h|\ll1$。取横-无迹规范
$$
\partial^\mu h_{\mu\nu}=0,\qquad h^\mu{}_\mu=0,\qquad h_{0\mu}=0 .
\tag{2.1}
$$
对空间对称无迹张量 $h_{ij}(t,\mathbf x)$，线性化 Einstein 张量的空间分量为
$$
G^{(1)}_{ij}=\frac12\bigl(\partial_t^2-\nabla^2\bigr)h_{ij}.
\tag{2.2}
$$

*证明.* 线性化 Christoffel 与 Ricci：
$$
\Gamma^{(1)}{}^\rho{}_{\mu\nu}=\frac12\eta^{\rho\sigma}
(\partial_\mu h_{\nu\sigma}+\partial_\nu h_{\mu\sigma}-\partial_\sigma h_{\mu\nu}),
$$
$$
R^{(1)}_{\mu\nu}=\frac12\bigl(\partial_\rho\partial_\mu h^\rho{}_\nu
+\partial_\rho\partial_\nu h^\rho{}_\mu
-\partial_\rho\partial^\rho h_{\mu\nu}
-\partial_\mu\partial_\nu h\bigr).
$$
在规范 (2.1) 下，前两项为零、$h=0$，故 $R^{(1)}_{ij}=-\tfrac12\Box h_{ij}$，其中 $\Box=\eta^{\rho\sigma}\partial_\rho\partial_\sigma=-\partial_t^2+\nabla^2$；标量曲率 $R^{(1)}=\partial_\mu\partial_\nu h^{\mu\nu}-\Box h=0$。因此 $G^{(1)}_{ij}=R^{(1)}_{ij}-\tfrac12\eta_{ij}R^{(1)}=\tfrac12(\partial_t^2-\nabla^2)h_{ij}$。脚本用完整的 Christoffel–Ricci 展开对 $h=\operatorname{diag}(0,A(t,z),-A(t,z),0)$ 逐项复核了 $G^{(1)}_{xx}=\tfrac12(\partial_t^2-\partial_z^2)A$，其余分量为零。$\blacksquare$

### 2.2 带源方程

> **定理 2.2（TT 带源方程）.** 设 Zb008 推论 12.1 的场方程形式成立（$\Lambda=0$；$\Lambda g_{\mu\nu}$ 是纯迹项，TT 投影下消失），则线性阶 TT 扰动满足
$$
\bigl(\partial_t^2-\nabla^2\bigr)h^{\rm TT}_{ij}
=16\pi G\,T^{\rm TT}_{ij},\qquad
T^{\rm TT}_{ij}=\mathcal P_{\rm TT}\,T_{ij}.
\tag{2.3}
$$

*证明.* 线性化场方程 $G^{(1)}_{ij}=8\pi G\,T^{(1)}_{ij}$ 的 TT 部分为 $\tfrac12(\partial_t^2-\nabla^2)h^{\rm TT}_{ij}=8\pi G\,T^{\rm TT}_{ij}$，两边乘 2 即得 (2.3)。$\blacksquare$

**非平凡性.** 由命题 1.3，取 $\phi=ax$、波矢 $e_z$，$T^{\rm TT}_{xx}=-T^{\rm TT}_{yy}=a^2/2$，故 (2.3) 的右端不为零；源会激发 $h^{\rm TT}_{xx}=-h^{\rm TT}_{yy}$ 的 $+$ 偏振（Zb013 定义 3.1 的 $e_+$）。取沿 $y$ 传播的波矢，同一 $T$ 的 $(x,z)$ 投影为 $\operatorname{diag}(\tfrac12,0,-\tfrac12)a^2$（与沿 $z$ 的 $e_+$ 正交的线偏振），故两个偏振方向都可被标量应力激发；沿梯度轴 $x$ 传播时 $T_{yy}=T_{zz}$，TT 投影为零。

**与 Zb017 载体的对应.** Zb017 命题 6.4 给出 $Q=\operatorname{diag}(1,1+\epsilon\cos kx,1-\epsilon\cos kx)$ 对应 $\delta h=\epsilon\cos kx\,\operatorname{diag}(0,-1,+1)$，即沿 $x$ 调制的 $e_+$ 偏振。源 (2.3) 的右端正是 $T^{\rm TT}$；两者的线性关系是 $h^{\rm TT}=(\mathcal P_{\rm TT}T)$ 的响应，演化由 (2.3) 给出。Zb015 命题 3.6 所说的"源的一个分量驱动 $K^{\rm TT}$"在这里具体化为：**源的横-无迹空间应力分量**驱动自由数据 $h^{\rm TT}$。

### 2.3 线性响应与守恒检查

对无界平坦背景，(2.3) 的推迟解为
$$
h^{\rm TT}_{ij}(t,\mathbf x)
=16\pi G\int\frac{T^{\rm TT}_{ij}(t-|\mathbf x-\mathbf y|,\mathbf y)}{4\pi|\mathbf x-\mathbf y|}\,d^3y
+\text{齐次波解},
\tag{2.4}
$$
其中齐次部分由初值给定。源的总能量守恒由定理 1.2 保证；时间平均能流正比于 $\langle(\partial_t h^{\rm TT})^2\rangle\propto G^2\langle(\partial_t T^{\rm TT})^2\rangle$，故源必须随时间变化才有净辐射。命题 1.4 的 $\cos^2(kz-kt)$ 给出 $\partial_t T^{\rm TT}\sim k a^2\sin(2kz-2kt)$，非零；这与 Zb013 §5 的"时变四极矩才辐射"方向一致，但本篇不重算 Zb013 的功率幂次与系数。

**规范与守恒的核对.** 线性化 Bianchi 恒等式保证 $\partial^\mu G^{(1)}_{\mu\nu}=0$ 恒成立，故 (2.3) 可解要求 $\partial^\mu T^{\rm TT}_{\mu\nu}=0$ 在横向无迹扇区成立；源的在壳守恒（定理 1.2）在 TT 投影后给 $\partial^\mu T^{\rm TT}_{\mu\nu}=0$。反向检验：对命题 1.4 的 $T^{\rm TT}_{xx}=a^2\cos^2(kz-kt)/2$，$\partial_x T^{\rm TT}_{xx}=0$、$\partial_y T^{\rm TT}_{yy}=0$，时间分量 $T^{\rm TT}_{0\mu}=0$（因为 $h_{0\mu}=0$、TT 投影只作用在空间部分），故该源满足 TT 扇区的守恒方程。脚本判据 S1 检查一般 $\phi(t,x,y,z)$ 的散度恒等式，E1/E2 检查方程与系数。

**记账.** 定理 2.2 的输入是：Zb008 推论 12.1 的场方程形式（仍以 Lovelock 四条前提为条件）；$G$ 是单位／选择（Zb017 §1、Zb007 §4）；物质作用量 (1.1) 是最小耦合标量（C）；线性化与 TT 规范（I）。它不给出 $G$ 的数值来源，也不从 Zb001 直接推出爱因斯坦张量的二阶/线性形式；那部分仍按 Zb008 §11–§12 的记账。

---

## §3 与 Zb008、Zb013、Zb015、Zb017、Zb292 的关系

| 条目 | 本篇给出的内容 | 仍限定的条件 |
|:--|:--|:--|
| Zb008 §12 边界 | 标量扇区的 $\mathcal T$、两配置不同、连续化映射（I）；$T_{\mu\nu}$ 在壳守恒 | 一般物质、多分量/自旋场、非线性 $T$ 未构造 |
| Zb013 张量扇区 | 与两个偏振一致的 TT 源 $T^{\rm TT}_{ij}$ | 未导出 $T$ 的微观材料组成 |
| Zb015 命题 3.6 | 显式耦合形式 $16\pi G\,T^{\rm TT}_{ij}$（线性阶） | $K^{\rm TT}$ 的初值、非线性演化与自持反馈未给 |
| Zb017 §6 | 源如何驱动 $K^{\rm TT}$ 的线性形式；$\phi=ax$ 给非零源 | 自持激发、量子/采集效应与完整引力动力学仍是开放项 |
| Zb292 §2/§4 | 标量场即低能标量支，应力源可用同一场定义；质量源 $m=S/(2\pi\sigma_c)$ 与 $T_{00}$ 的关系仍是耦合输入 | 强场/非线性、全物质共同时钟未覆盖 |

**自检**

| 项 | 内容 | 依据 |
|:--|:--|:--|
| 脚本 | `ZeroGPU/src/zb293_source_tt.py`，判据 S1/S2/S3/E1/E2 全 PASS | 数据 `ZeroGPU/results/zb293_source_tt.json` |
| 应力守恒 | $\partial^\mu T_{\mu\nu}=(\Box\phi)\partial_\nu\phi$，在壳为零 | 定理 1.2；S1 |
| 振荡波源 | $\phi=ax\cos(kz-kt)$ 满足 $\Box\phi=0$；$T^{\rm TT}_{xx}=-T^{\rm TT}_{yy}=\frac{a^2}{2}\cos^2(kz-kt)$ | 命题 1.4；S4 |
| 非平凡源 | $\phi=ax$ 给空间 $T_{ij}=\operatorname{diag}(1/2,-1/2,-1/2)a^2$，$e_z$ 波矢的 TT 投影为 $\operatorname{diag}(1/2,-1/2,0)a^2$ | 命题 1.3；S2 |
| TT 投影 | 幂等、无迹、横向 | S3 |
| 线性化方程 | $G^{(1)}_{xx}=\tfrac12(\partial_t^2-\partial_z^2)A$ | 定理 2.2 证明；E1 |
| 源系数 | $(\partial_t^2-\nabla^2)h^{\rm TT}_{ij}=16\pi G\,T^{\rm TT}_{ij}$ | 定理 2.2；E2 |

**边界.** 本篇的结论为条件定理：$G$ 的数值与 Lovelock 前提未导出；物质只取最小耦合标量；方程为线性化且不含自持反馈；连续化映射在长波展开下成立。Zb017 §6 关于 $K^{\rm TT}$ 演化与自持激发的开放项仍留在该篇；Zb015 命题 3.6 的耦合形式在本篇得到标量—线性阶的显式化，完整的非线性、多物质与量子效应不在本篇结论内。
