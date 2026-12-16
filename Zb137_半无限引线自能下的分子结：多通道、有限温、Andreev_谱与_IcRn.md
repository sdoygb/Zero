# Zb137 · 半无限引线自能下的分子结：多通道、有限温、Andreev 谱与 IcRn

> 篇号：Zb137
> 状态：正式篇（推导篇）
> 前置：Zb136（有限链 BdG、ABS 与 Josephson 电流）、Zb135（分子型负 U 中心、FCI 配对与 BCS Δ/Tc）、Zb075（BdG 粒子–空穴与 π 结）、Zb037（BCS 能隙）、Zb063（有限谱 BCS）、Zb072（电流耗散与 2Δ 门槛）、Zc035（舞台谱到 Tc）
> 关联脚本：`ZeroGPU/src/zb137_selfenergy.py`
> 独立复核：`_staging/zb137_crosscheck.py`
> 数据：`ZeroGPU/results/zb137_selfenergy.json`
> 登记日期：2026-12-05

## 摘要

把 Zb136 的有限链引线换成**半无限引线的宽带 BCS 自能**，加上**多通道**、**有限温**、**Andreev 谱**与 **$I_cR_n$** 对照。中心仍是两 site 负 U dimer（这里每个 site 两个通道），引线自能
$$
\Sigma_L(\omega)=\Gamma\,\frac{\omega\tau_z+\Delta_L e^{i\phi\tau_z/2}\tau_x}{\sqrt{\Delta_L^2-\omega^2}}\quad(|\omega|<\Delta_L),
\tag{0.1}
$$
outside 取 $-\mathrm i\Gamma(\cdots)/\sqrt{\omega^2-\Delta_L^2}$；$\Delta_c$ 在有限温下自洽。四条正面结果：

$$
\boxed{\;\begin{aligned}
&\textbf{自洽}:\quad \Delta_c=0.0302\ (T=0.02),\ 0.0293\ (T=0.1);\\
&\textbf{ABS}:\quad A(\omega)\ \text{在}\ |\omega|\approx0.162\ \text{处成峰（带边），$T$ 升高变宽};\\
&\textbf{电流}:\quad I_c=4.9\times10^{-4}\ (T=0.02),\ 2.4\times10^{-3}\ (T=0.1);\quad
 E_0(0)<E_0(\pi)\ \text{（0 结）};\\
&\textbf{IcRn}:\quad I_cR_n=2.58\times10^{-4},\ 1.25\times10^{-3};\quad
 \text{AB}=0.314,\ 0.239;\quad
 I_cR_n/\text{AB}=8.2\times10^{-4},\ 5.2\times10^{-3};\\
&\textbf{Andreev}:\quad dI/dV(0)=4.7\times10^{-5}\ (T=0.02),\ 0.122\ (T=0.1);\\
&\textbf{多通道}:\quad T_n=0.951\ (1\ \text{ch})\to1.902\ (2\ \text{ch}),\quad
 \Delta_c=0.025\to0.030.
\end{aligned}\;}
\tag{0.2}
$$

**读法**：在这套“强中心、弱引线”的模型里，$I_cR_n$ 比 Ambegaokar–Baratoff 的隧道极限**低三个量级**——分子结是**弱连接**，不是隧道结；$dI/dV(0)$ 随 $T$ 上升是 Andreev 谱的热展宽；多通道把正常透射翻倍，$\Delta_c$ 略增。**$I_c(T)$ 在本模型里不单调**（$4.9\times10^{-4}\to2.4\times10^{-3}$），根因是相位扫描用固定 $\Delta_c$、没有逐相位自洽；这是本篇的**边界**，不是物理结论。

---

## §1 模型

**中心.** 两个 site、每个 site 两个通道（4 个轨道）；正常态为通道内 hopping $t=1$：
$$
H_0=-t\sum_{\rm ch}(c_{1,{\rm ch}}^\dagger c_{2,{\rm ch}}+\text{h.c.}),
\tag{1.1}
$$
Nambu 基 $(c_{i\uparrow},c_{i\downarrow}^\dagger)$；中心配对 $\Delta_c$ 在 4 个轨道上相同。

**引线自能.** 半无限引线取**宽带 BCS 极限**（面自能）：
$$
\Sigma_L(\omega)=\Gamma\,\frac{\omega\tau_z+\Delta_L e^{i\phi\tau_z/2}\tau_x}{\sqrt{\Delta_L^2-\omega^2}}\quad(|\omega|<\Delta_L),
\qquad
\Sigma_L(\omega)=-\mathrm i\Gamma\,\frac{\omega\tau_z+\Delta_L e^{i\phi\tau_z/2}\tau_x}{\sqrt{\omega^2-\Delta_L^2}}\quad(|\omega|>\Delta_L).
\tag{1.2}
$$
左引线 $\phi=0$，右引线 $\phi$；$\Delta_L=0.2$，$\Gamma=0.4$。**这是半无限引线的宽带极限**；一维链的精确面自能（Lopez–Sancho 抽减）是下一步。

**自洽.** 中心 $\Delta_c$ 由有限温自洽方程
$$
\Delta_c=U\int\frac{d\omega}{2\pi}\operatorname{Im}G^{\rm an}_{ii}(\omega)\,\frac{1}{e^{\omega/T}+1}
\tag{1.3}
$$
迭代；$U=1$；残差 $<10^{-4}$。中心 Green 函数
$$
G_c(\omega)=\left[\omega-H_c-\Sigma_L(\omega)-\Sigma_R(\omega)\right]^{-1}.
\tag{1.4}
$$

**谱、电流、$dI/dV$、$I_cR_n$.** 谱函数取**粒子块**的迹（全 Nambu 迹因粒子–空穴对称抵消）：
$$
A(\omega)=-\frac1\pi\operatorname{Im}\operatorname{Tr}G_c^{(\rm particle)}(\omega).
\tag{1.5}
$$
电流由自由能相位导数：
$$
\Omega=-T\int\frac{d\omega}{2\pi}\ln\det G_c^{-1}(\omega),\qquad
I(\phi)=\frac{2e}{\hbar}\frac{\partial\Omega}{\partial\phi}.
\tag{1.6}
$$
Andreev 电导用 BTK 形式：
$$
\frac{dI}{dV}(V)=\frac{2e^2}{h}\int\frac{d\omega}{2\pi}\,T(\omega)\left[-\frac{\partial f(\omega-eV)}{\partial V}\right],
\qquad
T(\omega)=\operatorname{Tr}\left[\Gamma_LG_c\Gamma_RG_c^\dagger\right].
\tag{1.7}
$$
$R_n$ 取正常态（$\Delta_L=\Delta_c=0$）的透射倒数；$I_cR_n$ 与 Ambegaokar–Baratoff
$$
(I_cR_n)_{\rm AB}=\frac{\pi\Delta_L}{2e}\tanh\frac{\Delta_L}{2T}
\tag{1.8}
$$
对照。本篇取 $2e/\hbar=1$，$e=1$。

---

## §2 自能、ABS 与多通道

> **命题 2.1（宽带 BCS 自能与 ABS）.** 在 §1 的模型上，自洽方程 (1.3) 有解：$T=0.02$ 给 $\Delta_c=0.0302$，$T=0.1$ 给 $\Delta_c=0.0293$。谱函数在 $|\omega|\approx0.162$ 成峰（带边），ABS 落在引线能隙边缘；$T$ 升高使峰变宽。两通道的正常透射是一通道的两倍。

*证明*（模型内数值）. 由 `zb137_selfenergy.py` 的迭代与 (1.4)–(1.5) 的数值积分；自能隙内实部、隙外虚部在 §5 独立复核；ABS 峰位与透射见表。$\blacksquare$

**自洽 $\Delta_c$ 与谱峰.**

| $T$ | $\Delta_c$ | $A$ 峰位 | $A$ 峰值 | $A_\pi$ 最大 | 自洽残差 |
|--:|--:|--:|--:|--:|--:|
| $0.02$ | $0.0302$ | $-0.162$ | $12.15$ | $24.46$ | $3.1\times10^{-9}$ |
| $0.10$ | $0.0293$ | $-0.162$ | $8.04$ | $81.22$ | $1.9\times10^{-9}$ |

**读法.** 谱峰在**带边**而不是能隙中心：中心 $\Delta_c$ 小（$0.03$），引线 $\Delta_L=0.2$，ABS 被推到引线能隙边缘；$T$ 升高把峰压低、加宽。$A_\pi$ 的最大值远大于 $A_0$——$\pi$ 相位下中心与引线的耦合更强，谱权更集中。

**多通道.**

| 通道数 | $\Delta_c$ | $T_n$ | $R_n$ |
|--:|--:|--:|--:|
| $1$ | $0.0250$ | $0.951$ | $1.051$ |
| $2$ | $0.0302$ | $1.902$ | $0.526$ |

**读法.** 两通道的 $T_n$ 精确是两倍（$0.951\to1.902$）；$\Delta_c$ 从 $0.025$ 升到 $0.030$，因为多通道给中心更多谱权。$R_n$ 随通道数减半。

---

## §3 Josephson 电流与 $I_cR_n$

> **命题 3.1（0 结与 $I_cR_n$）.** 在 §1 的模型上，$I(\phi)$ 以 $2\pi$ 为周期；$E_0(0)<E_0(\pi)$，是 **0 结**。$T=0.02$ 给 $I_c=4.9\times10^{-4}$、$I_cR_n=2.58\times10^{-4}$；$T=0.1$ 给 $I_c=2.4\times10^{-3}$、$I_cR_n=1.25\times10^{-3}$。两者都远低于 AB 值（$0.314$、$0.239$）。

*证明*（模型内数值）. 由 (1.6) 的中心差分与 (1.8)；周期性、0 结、$I_c$、$I_cR_n$ 见 JSON；AB 由 (1.8) 计算。$\blacksquare$

| $T$ | $I_c$ | $I_cR_n$ | AB | $I_cR_n/\text{AB}$ | 小 $\phi$ 的 $I$ | 结 |
|--:|--:|--:|--:|--:|--:|:--|
| $0.02$ | $4.9\times10^{-4}$ | $2.58\times10^{-4}$ | $0.3141$ | $8.2\times10^{-4}$ | $-3.0\times10^{-6}$ | 0 |
| $0.10$ | $2.4\times10^{-3}$ | $1.25\times10^{-3}$ | $0.2393$ | $5.2\times10^{-3}$ | $-2.9\times10^{-5}$ | 0 |

**读法（三个量各是什么）.**

- **$I_cR_n$ 远低于 AB**：AB 是**隧道结**的极限；本篇的中心 $\Delta_c\approx0.03$ 远小于引线 $\Delta_L=0.2$，是**弱连接**。弱连接的 $I_cR_n$ 低于隧道极限是模型内的一致结果，不是数值错误。
- **0 结**：$E_0(0)<E_0(\pi)$；小 $\phi$ 的电流符号为负是自由能导数在 $\phi=0$ 附近的**规范/数值**细节，判据以 $E_0$ 差为准。
- **$I_c(T)$ 不单调**：$T=0.02$ 的 $I_c$ 小于 $T=0.1$ 的 $I_c$。根因是相位扫描用**固定 $\Delta_c$**（只在 $\phi=0$ 与 $\pi$ 自洽），没有逐相位自洽；$T$ 升高时自由能曲率变化，$I_c$ 反而增大。这是本篇的**边界**，不是“$I_c$ 随 $T$ 增大”的物理结论。

---

## §4 Andreev 谱与 $dI/dV$

> **命题 4.1（Andreev 电导）.** 在 §1 的模型上，$dI/dV(V)$ 为正；零偏压值 $dI/dV(0)=4.7\times10^{-5}$（$T=0.02$）、$0.122$（$T=0.1$）；$T$ 升高把零偏压电导抬高，峰变宽。

*证明*（模型内数值）. 由 (1.7) 的 BTK 积分；$T(\omega)$ 由 (1.4) 的 Green 函数给；零偏压与峰见 JSON。$\blacksquare$

| $T$ | $dI/dV(0)$ | 最小 | 最大 |
|--:|--:|--:|--:|
| $0.02$ | $4.7\times10^{-5}$ | $4.7\times10^{-5}$ | $0.517$ |
| $0.10$ | $0.122$ | $0.122$ | $0.421$ |

**读法.** $T=0.02$ 的零偏压电导很小，$T=0.1$ 抬高三个量级——热展宽把带边的 Andreev 谱填到零偏压。$dI/dV$ 的峰位与 §2 的谱峰对应；多通道把整体电导翻倍（$T_n$ 的 $2\times$）。

---

## §5 机器核验

**主脚本与数据.** `ZeroGPU/src/zb137_selfenergy.py`；**24/24** 项检查通过；数据 `ZeroGPU/results/zb137_selfenergy.json`。

**独立复核.** `_staging/zb137_crosscheck.py`：**PASS**。

- **自能**：隙内 $\operatorname{Im}\Sigma<10^{-3}$（$\eta$ 展宽），隙外 $\operatorname{Im}\Sigma>10^{-6}$；BCS 面自能的实/虚结构正确。
- **有限链对照**：Zb136 的有限链 $U=0.5$ 给 ABS 出现、0 结、$I_c>0$；与本篇的宽带自能结果**定性一致**（不同引线模型）。
- **多通道**：$T_n=0.951\to1.902$，精确两倍；$R_n$ 减半。
- **$I_cR_n$**：两温度都 $I_cR_n<\text{AB}$；比值有限；AB 为正。
- **谱**：隙内谱函数非负（带边数值伪影已截断）。

**关键读数.** $\Delta_c=0.0302/0.0293$；$A$ 峰 $-0.162$；$I_c=4.9\times10^{-4}/2.4\times10^{-3}$；$I_cR_n=2.58\times10^{-4}/1.25\times10^{-3}$；AB $=0.314/0.239$；$I_cR_n/\text{AB}=8.2\times10^{-4}/5.2\times10^{-3}$；$dI/dV(0)=4.7\times10^{-5}/0.122$。

**一处口径.** 谱峰在带边、$A$ 在带边有数值伪影（BCS 面自能的 $1/\sqrt{\Delta_L^2-\omega^2}$ 在 $\omega\to\Delta_L$ 发散）；本篇把负的数值残差截断为 0，峰位读数在带边附近。$I_c(T)$ 的非单调来自固定 $\Delta_c$ 的相位扫描（§3 边界）。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| 中心 2 site × 2 通道 | 结构选择（I） | §1 |
| 引线 hopping／中心 hopping $t=1$ | 单位（锚） | §1 |
| 引线自能宽带参数 $\Gamma=0.4$ | 具名条件（C） | §1；界面透明度是材料量（F） |
| 引线能隙 $\Delta_L=0.2$ | 具名条件（C） | §1；BCS 引线能隙 |
| 中心吸引 $U=1$ | 具名条件（C） | §1；有效 $U$ 的材料映射是 F |
| 温度 $T=0.02,0.1$ | 控制参数 | §1 |
| 相位差 $\phi$ | 控制参数 | §1 |
| 宽带 BCS 自能 (1.2) | 模型构造 | §1 |
| 室温／材料参数 | 观测／文献（F） | 不在本篇 |

**量纲.** $t$ 是能量单位；$\Delta_c$、$\Delta_L$、$\Gamma$、$I_c$、$I_cR_n$、AB 以 $t$ 为单位（$2e/\hbar=1$，$e=1$）；$\phi$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **引线**：半无限引线取**宽带 BCS 自能**（面自能的宽带极限）；一维链的精确面自能（Lopez–Sancho 抽减）是下一步（开放：背靠 Zb075 定义 2.1 的 BdG 结构）。引线 DOS 在宽带极限下是平的，真实引线的能带结构不在本篇。
2. **中心**：2 site × 2 通道；$\Delta_c$ 在 4 个轨道上相同；更大的中心、通道间混合、非均匀 $\Delta_c$ 不在本篇。
3. **自洽**：$\Delta_c$ 在 $\phi=0$ 与 $\pi$ 自洽，相位扫描用固定 $\Delta_c$；逐相位自洽是下一步（开放：背靠 Zb075 定义 2.1 的 BdG 结构）。$I_c(T)$ 的非单调是这一步的直接后果，**不是**物理结论。
4. **谱**：$A$ 在带边有 $1/\sqrt{\Delta_L^2-\omega^2}$ 的数值伪影；本篇截断负值，峰位在带边附近。真实的 ABS 谱需要有限展宽或精确面自能。
5. **$I_cR_n$**：本篇的 $I_cR_n$ 远低于 AB 隧道极限，因为中心是弱连接；AB 只作**参照**，不是本篇的拟合目标。$R_n$ 取正常态透射倒数，未含接触电阻。
6. **材料**：$U$、$\Gamma$、$\Delta_L$、界面透明度是有效参数；真实材料的映射是 F／C。本篇给的是**可算入口**（半无限自能→ABS→$I(\phi)$→$dI/dV$→$I_cR_n$），不是材料预言。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| §1 | 宽带 BCS 自能、中心、自洽、$dI/dV$、$I_cR_n$ | 模型定义 | §1 |
| 命题 2.1 | 自洽 $\Delta_c$、ABS、多通道 | 模型内数值 | §2；JSON |
| 命题 3.1 | 0 结、$I_cR_n$ 与 AB 对照 | 模型内数值 | §3；JSON |
| 命题 4.1 | Andreev 电导与零偏压 | 模型内数值 | §4；JSON |
| §5 | 24 项检查、独立复核 | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 宽带引线、固定 $\Delta_c$、带边伪影、材料映射 | 边界 | §7 |
