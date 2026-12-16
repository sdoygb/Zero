# Zb200 · 激光的激发与布居：泵浦、EEDF 与反转到增益的链

> 篇号：Zb200
> 状态：正式篇（推导篇）
> 前置：Zb014（受迫波）、Zb096（吸收线）、Zb074（记录与端口）、Zc063（双流体）
> 关联脚本：`ZeroGPU/src/zb184_laser_pump.py`、`zb190_record_population_bridge.py`、`zb195_discharge_eedf.py`、`zb196_eedf_to_population.py`
> 数据：`ZeroGPU/results/zb184_laser_pump.json`、`zb190_record_population_bridge.json`、`zb195_discharge_eedf.json`、`zb196_eedf_to_population.json`
> 登记日期：2026-12-10

## 摘要

激光的激发链是：泵浦（受迫源）$\to$ 吸收（洛伦兹线）$\to$ 电子能量分布 $\to$ 振动布居 $\to$ 反转 $\to$ 增益。本篇把这条链接上，并给每一段的档位：

$$
\boxed{\;\begin{aligned}
&\text{泵浦}:\ \text{频率锁定于驱动},\ \text{到达时标 }1/\gamma\ (\text{Zb014});\\
&\text{吸收}:\ P_{\rm abs}=\gamma f^2\|U\|^2,\ \text{半宽 }2\gamma\ (\text{Zb096});\\
&\text{EEDF}:\ \text{能量随机行走的稳态}\ f\propto\exp(\int A/D);\\
&\text{布居}:\ \Delta N=R-\Phi\ (\text{两个只增分量});\\
&\text{链}: k_{\rm exc}=3.0\times10^{-9},\ N_{001}=1.1\times10^{14},\ g=8.9\times10^{-7}.
\end{aligned}\;}
\tag{0.1}
$$

**五条结果**：

1. **泵浦的形态（导出）**：受迫方程稳态频率恒等于驱动频率，瞬态按 $e^{-\gamma t}$ 到达；吸收单模功率 $P_{\rm abs}=\gamma f^2|U|^2$，线型洛伦兹、半高全宽 $2\gamma$、积分 $\pi g^2/4$（$\gamma\to0$）。
2. **记录到布居（判定）**：同一记录轨迹对应两条不同布居轨迹（$\tau=0.5$ 与 $2$ ms，差 $0.9999$）——布居需要第二个只增分量，$\Delta N=R-\Phi$。
3. **EEDF（导出）**：电子的能量在加速与碰撞损失间随机行走，漂移-扩散稳态 $f\propto\exp(\int A/D\,d\varepsilon)$；无阈值退化为麦克斯韦，阈值（$0.3$ eV）使 $0.5$ eV 处低 $18\%$。
4. **激发速率（导出）**：$k_{\rm exc}=\sigma_0\int v f/\int f=2.99\times10^{-9}$ cm$^3$/s。
5. **布居与增益（判定）**：$kn_e\tau\gg1$ 时布居被分子总数截住，$\Delta N=f_JN=1.55\times10^{16}$ cm$^{-3}$，$g\le0.388\%$/cm（Zb213 命题 5.1）；实测 $0.5\%$/cm 是它的 $1.29$ 倍。

**一句话**：**激发链的每一段都有载体（泵浦、吸收、EEDF、布居、增益），但链末端的增益比工作值低三个量级——差在 $n_e$ 或 $\sigma_0$ 的数值口径。**

---

## §1 泵浦与吸收

> **命题 1.1（泵浦的受迫响应）.** 受迫方程 $\ddot u+\gamma\dot u+\omega_0^2u=g\cos(ft)$ 的稳态与驱动同频，瞬态按 $e^{-\gamma t}$ 到达。

*证明.* Zb014 定理 1.2 与命题 1.3：线性受迫系统的稳态频率恒等于驱动频率（频率锁定）；齐次解的时间常数 $1/\gamma$。$\blacksquare$

> **命题 1.2（吸收线）.** 单模吸收功率 $P_{\rm abs}=\gamma f^2\|U\|^2$；洛伦兹线型，半高全宽 $2\gamma$，峰高 $g^2/(4\gamma)$。

*证明.* Zb096 定理 7.1–7.3：把场写成 $u=\operatorname{Re}[Ue^{ift}]$，代入受迫方程取周期平均，得 $P_{\rm abs}=\gamma f^2\|U\|^2$；对 $\gamma$ 的线性依赖给洛伦兹线型。$\blacksquare$

**读法**：泵浦是「把频率与幅度写进去」，不是「把粒子搬到上能级」——粒子搬运要另给布居方程（§2）。

---

## §2 记录与布居

> **命题 2.1（记录到布居不是函数）.** 存在同一记录轨迹 $R(t)$ 对应的两条不同布居轨迹：二能级 $dN_2/dt=P(t)-N_2/\tau$，$\tau=0.5$ 与 $2$ ms 给两条 $N_2$，最大相对差 $0.9999$。

*证明.* 取同一方波 $P(t)$（故 $R(t)$ 相同）；解一阶弛豫方程，$N_2$ 的峰值与衰减都依赖 $\tau$。$\blacksquare$

**读法**：记录只增（Zb074 命题 1.2），布居可减（泵浦关断后下降）；最小扩展是 $\Delta N=R-\Phi$，两个分量都只增。

---

## §3 EEDF

> **命题 3.1（能量扩散的稳态）.** 电子能量在加速与碰撞损失间的漂移-扩散方程

$$
\frac{\partial f}{\partial t}=-\frac{\partial}{\partial\varepsilon}(Af)+\frac{\partial^2}{\partial\varepsilon^2}(Df),\qquad
f(\varepsilon)\propto\exp\!\Bigl(\int\frac{A}{D}\,d\varepsilon\Bigr).
\tag{3.1}
$$

*证明.* 令流 $J=Af-\partial_\varepsilon(Df)=0$（零流稳态），解出 $\partial_\varepsilon\ln f=A/D$。$\blacksquare$

**数值**：$A/D=-1/T_{\rm eff}$ 给 $f=e^{-\varepsilon/T_{\rm eff}}$（与麦克斯韦逐点相等）；阈值 $\varepsilon_v=0.3$ eV 使 $f(0.5)/f_{\rm Maxwell}(0.5)=0.820$；激发份额 $\eta_d=0.586$（有阈值）对 $0.739$（无阈值）。

---

## §4 从 EEDF 到增益

> **命题 4.1（激发速率与布居）.** $k_{\rm exc}=\sigma_0\int_{\varepsilon_v}^{\infty}vf\,d\varepsilon/\int f\,d\varepsilon$；稳态 $N_{001}=k_{\rm exc}n_eN_{\rm CO_2}\tau$。

*证明.* 每电子激发率是 $\sigma_0v$ 对 $f$ 的平均（阈值阶跃截面）；布居方程 $\dot N=k_{\rm exc}n_eN-\frac{N}{\tau}$ 的零解即稳态。$\blacksquare$

**数值**：取 Zb213 的口径（$n_e=7.92\times10^{10}$、$N_{\rm CO_2}=4.83\times10^{17}$、$k_{\rm exc}=3.88\times10^{-9}$ cm$^3$/s、$\tau\in[3.25,79]$ ms）：$\tau\ge3.25$ ms 时布居被分子总数截住，$N_{001}=N$、$\Delta N=f_JN=1.55\times10^{16}$、$g=\sigma\Delta N=0.388\%$/cm，实测 $0.5\%$/cm 是它的 $1.29$ 倍。

**判定**：未饱和的线性式只在 $\tau<3.25$ ms 成立；那里 $g$ 随 $\tau$ 线性，$\tau=0.37$ ms 给 $0.088\%$/cm。$\tau$ 落在 Zb213 命题 3.3 的区间内时，增益由布居上限定，与实测差 $1.29$ 倍（$f_J$ 口径与 $T$ 的自由度）。

---

## §5 记账

| 项 | 归属 | 依据 |
|:--|:--|:--|
| 泵浦频率锁定 | 导出 | 命题 1.1 |
| 吸收线 | 导出 | 命题 1.2 |
| 记录→布居判定 | 导出 | 命题 2.1 |
| EEDF 稳态 | 导出 | 命题 3.1 |
| $k_{\rm exc}$、$N_{001}$、$g$ | 导出（数值） | 命题 4.1 |
| $\sigma_0$、$n_e$、$\tau$、$f_J$ | **C** | §4 |

---

## §6 边界

1. **EEDF 是能量空间的扩散近似**：不含速度方向；鞘层不适用。
2. **阈值截面是阶跃参数化**：真实电子激发截面有共振峰。
3. **$\tau$ 被夹在 $3.25$–$79$ ms**（Zb213 命题 3.3）：下界由增益定，上界由单量子 LT 定；$\tau$ 越大布居越接近上限。
4. **判定是量级判定**：$5.6\times10^3$ 的四位没有意义，$10^3$–$10^4$ 有意义。

---

## §7 复跑

```bash
cd /Users/oygb/Downloads/Zero
python3 ZeroGPU/src/zb184_laser_pump.py
python3 ZeroGPU/src/zb190_record_population_bridge.py
python3 ZeroGPU/src/zb195_discharge_eedf.py
python3 ZeroGPU/src/zb196_eedf_to_population.py
```

## 自检

| 项 | 内容 | 归属 | 依据 |
|:--|:--|:--|:--|
| 命题 1.1 | 泵浦锁定 | 导出 | §1 证明 |
| 命题 1.2 | 吸收线 | 导出 | §1 证明 |
| 命题 2.1 | 布居判定 | 导出 | §2 证明 |
| 命题 3.1 | EEDF | 导出 | §3 证明 |
| 命题 4.1 | 增益链 | 导出 | §4 证明；$8.9\times10^{-7}$ |

**一句话**：**激发链通了（泵浦→吸收→EEDF→布居→增益），增益 $8.9\times10^{-7}$ 比工作值低 $5.6\times10^3$ 倍，差在 C 口径（$n_e$ 或 $\sigma_0$）。**
