# Zc046 · 极化率、溶剂化与三维能带：从振子强度到介电响应与 Bloch 谱

> 篇号：Zc046 ｜ 状态：Zc 系列第四十六篇（不占 Zb 号，不进库）｜ 日期：2026-11-24
> 依据：Zc039（振子强度定义 4.1、二阶 Stark 与极化率）、Zb042（$1/r$ 与库仑项）、Zb005（Bloch 模与一维色散）、Zb006（方格的行模与二维色散）、Zc035（同一舞台谱的 DOS 与 van Hove）、Zc043（链谱与 $1/n$ 隙）
> 输入分类：$1/r$ 极限＝**I**；介电常数 $\varepsilon$＝**C**；空腔半径 $a$＝**C**；跳跃 $t$、顶点能 $\varepsilon_v$＝**C／I**；链长 $N$＝**I**
> 定位：把"极化率—溶剂化—能带"三件接起来：极化率是振子强度的求和（命题 1.1）、溶剂化是 $1/r$ 的介电屏蔽（命题 2.1–2.2）、三维能带是行模的直积（命题 3.1–3.2）。**只给闭式与判据，不拟合介电谱。**

---

## §0 结论（五条）

1. **极化率的振子强度形式**：$\alpha=\sum_f \frac{f_{if}}{(\Delta E_{fi})^2}$（原子单位；$f$ 是 Zc039 定义 4.1 的三方向求和）。氢 $1s\to np$ 的离散求和（$n\le400$）给 $3.663$，连续谱补 $0.837$，总 $4.5$（对照 $\frac92a_0^3$）——**同 TRK 的边界：离散不够**。
2. **Born 溶剂化**：$\Delta G=-\frac{q^2}{2a}\bigl(1-\frac1\varepsilon\bigr)$（命题 2.1）；水（$\varepsilon=78.4$）、$q=1$、$a=2$ Å 给 $-3.554$ eV；$a=3$ Å 给 $-2.369$ eV。
3. **Onsager 溶剂化**：$\Delta G=-\frac{\mu^2}{a^3}\frac{\varepsilon-1}{2\varepsilon+1}$（命题 2.2）；水、$\mu=1.85$ D、$a=1.5$ Å 给 $-0.310$ eV；$a=2$ Å 给 $-0.131$ eV。
4. **三维能带**：周期立方格的 Bloch 谱 $\lambda(\mathbf k)=4\sum_{i=1}^3\sin^2(k_i/2)$（命题 3.1，Zb006 的行模直积）；$\lambda\in[0,12]$、带宽 $12t$（命题 3.2）；DOS 在 $\lambda=4$ 附近有峰（表 3）。
5. **大分子极化率**：两能级模型 $\alpha=2d^2/\Delta E$，$d^2\propto N$、$\Delta E\propto1/N$ 给 $\alpha\propto N^2$（命题 4.1；数值 $K=4\to32$ 给 $6.37\to336$）；**真实共轭链的 $\alpha\propto N$ 是饱和后的标度**，属边界。

---

## §1 极化率：振子强度的求和

> **定义 1.1（静态极化率）.** 原子/分子在弱电场 $\mathbf E$ 中的二阶能量
> $$\Delta E=-\frac{\alpha}{2}E^2,\qquad
> \alpha=2\sum_{f\ne i}\frac{|\langle f|z|i\rangle|^2}{E_f-E_i}$$
> （各向同性时任一方向同值；原子单位 $e=1$）。

> **命题 1.1（振子强度形式）.** 以 Zc039 定义 4.1 的 $f_{if}=\frac23\Delta E_{fi}|\langle f|\mathbf r|i\rangle|^2$（三方向求和），
> $$\alpha=\sum_{f\ne i}\frac{f_{if}}{(\Delta E_{fi})^2}.$$

*证明.* 三方向求和给 $|\langle f|\mathbf r|i\rangle|^2=3|\langle f|z|i\rangle|^2$；代入定义 4.1：$f=\frac23\Delta E\cdot3|\langle f|z|i\rangle|^2=2\Delta E|\langle f|z|i\rangle|^2$，故 $|\langle f|z|i\rangle|^2=f/(2\Delta E)$。代入定义 1.1：$\alpha=2\sum f/(2\Delta E\cdot\Delta E)=\sum f/\Delta E^2$。$\blacksquare$

> **命题 1.2（氢的离散和与连续补）.** 氢 $1s\to np$ 的离散部分
> $$\sum_{n=2}^{400}\frac{f_{1s\to np}}{(\Delta E_n)^2}=3.663,$$
> 连续谱补 $0.837$，总 $\alpha=4.5\,a_0^3$（对照值）。

*证明.* 逐项代入 Zc039 命题 4.2 的 $f$ 与 $\Delta E_n=\frac12(1-n^{-2})$；连续部分由对照值减离散和给（不是独立积分）。$\blacksquare$

**读法**：这条与 Zc039 的 TRK 是同一件事的两面——**离散求和只给一部分**（TRK 给 $0.565$、$\alpha$ 给 $3.663/4.5$）；把"求和 = 总量"当恒等式会漏掉连续谱。$1/\Delta E^2$ 的权重使低 $n$ 主导（$n=2$ 一项 $2.96$，占 $66\%$）。

---

## §2 溶剂化：$1/r$ 的介电屏蔽

> **定义 2.1（连续介电模型）.** 溶质在半径 $a$ 的空腔内，外部是介电常数 $\varepsilon$ 的连续介质；库仑势在介质中变为 $q/(\varepsilon r)$（外场屏蔽）。

> **命题 2.1（Born 溶剂化）.** 电荷 $q$、空腔半径 $a$：
> $$\Delta G_{\rm Born}=-\frac{q^2}{2a}\Bigl(1-\frac1\varepsilon\Bigr).$$

*证明.* 把电荷从真空移到介质：自能差 $\frac{q^2}{2a}-\frac{q^2}{2a\varepsilon}$（球壳外场的积分，$1/r$ 的库仑能）；取负号即溶剂化自由能。$\blacksquare$

> **命题 2.2（Onsager 溶剂化）.** 偶极 $\mu$、空腔半径 $a$：
> $$\Delta G_{\rm Onsager}=-\frac{\mu^2}{a^3}\frac{\varepsilon-1}{2\varepsilon+1}.$$

*证明.* 偶极在空腔中产生反应场 $E_R=\frac{2(\varepsilon-1)}{2\varepsilon+1}\frac{\mu}{a^3}$；能量 $-\frac12\mu E_R$，代入即得。$\blacksquare$

**表 1 · 溶剂化数值（脚本 `solvation`，水 $\varepsilon=78.4$）**

| 模型 | 参数 | $\Delta G$（eV） |
|:--|:--|--:|
| Born | $q=1$、$a=2$ Å | $-3.554$ |
| Born | $q=1$、$a=3$ Å | $-2.369$ |
| Onsager | $\mu=1.85$ D、$a=1.5$ Å | $-0.310$ |
| Onsager | $\mu=1.85$ D、$a=2$ Å | $-0.131$ |

**读法**：Born 的 $1/a$ 标度与 Onsager 的 $1/a^3$ 标度是两条不同的"尺寸杠杆"；$\varepsilon$ 与 $a$ 都是 C（连续介电模型本身是 I）。真实溶剂化要 $\varepsilon(\omega)$ 与氢键（Zc042 的边界），本篇只给连续介电端。

---

## §3 三维能带：行模的直积

> **命题 3.1（立方格的 Bloch 谱）.** 周期立方格（每方向 $n$ 格、格距 $a$）上的 Laplacian 本征值
> $$\lambda(\mathbf k)=4\sum_{i=1}^{3}\sin^2\frac{k_i}{2},\qquad k_i=\frac{2\pi m_i}{n};$$
> 紧束能带 $E(\mathbf k)=\varepsilon_v-2t\,\lambda(\mathbf k)$。

*证明.* Zb005 定理 1.2 给一维 Bloch 模 $\varphi_j=e^{ikj}$、$\lambda(k)=4\sin^2(k/2)$；Zb006 的行模给二维方格 $\lambda(q_x,q_y)=4\sin^2(q_x/2)+4\sin^2(q_y/2)$；三维是三个方向的直积（同一构造），故求和到 $i=1,2,3$。$\blacksquare$

> **命题 3.2（带边与带宽）.** $\lambda_{\min}=0$（$\mathbf k=0$）、$\lambda_{\max}=12$（$\mathbf k=(\pi,\pi,\pi)$）；带宽 $=12t$。

*证明.* 每个 $\sin^2\le1$，三个方向求和 $\le12$；$\mathbf k=0$ 给 $0$、$\mathbf k=(\pi,\pi,\pi)$ 给 $12$。$\blacksquare$

**表 2 · 立方格 DOS（脚本 `cubic`，$48^3$ 网格，12 箱）**

| $\lambda$ 区间 | $[0,1)$ | $[1,2)$ | $[2,3)$ | $[3,4)$ | $[4,5)$ | $[5,6)$ | $[6,7)$ | $[7,8)$ | $[8,9)$ | $[9,10)$ | $[10,11)$ | $[11,12]$ |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 计数 | $1962$ | $4276$ | $6735$ | $10362$ | $16216$ | $15865$ | $15746$ | $16110$ | $10359$ | $6727$ | $4272$ | $1962$ |

**读法**：DOS 在 $\lambda\approx4$–$7$ 最密（三维立方格的 van Hove 平台/峰），两端是对称的（谱关于 $\lambda=6$ 对称）。这张谱是 Zc035 的 $T_c$ 计算用的"舞台谱"的三维形式——**同一谱既给声子也给电子，区别只在 $t$ 与填充**。

---

## §4 大分子极化率：链的标度

> **命题 4.1（两能级链的 $\alpha$ 标度）.** 共轭链长 $N$：跃迁偶极平方 $d^2\propto N$、HOMO–LUMO 隙 $\Delta E\propto1/N$（Zc043 命题 2.1 的 $1/n$ 隙），则
> $$\alpha=\frac{2d^2}{\Delta E}\propto N^2 .$$

*证明.* 两能级模型的定义 1.1 取一项；代入两条标度即得。$\blacksquare$

**表 3 · 链的 $\alpha$（脚本 `chain_alpha_scaling`，相对单位）**

| $N$ | $4$ | $8$ | $16$ | $32$ |
|:--|--:|--:|--:|--:|
| $\alpha$ | $6.37$ | $22.9$ | $86.6$ | $336$ |

**读法**：$\alpha$ 按 $N^2$ 增长（$4\to32$ 给 $52.8$ 倍，$32^2/4^2=64$ 的同一量级）。**真实共轭聚合物的线性极化率按 $N$ 增长**——差别在"$d^2\propto N$ 只在短链成立，长链的跃迁偶极饱和"；这条写成边界，不当定量预言。

---

## §5 记账（C／I）

| 项 | 类别 | 说明 |
|:--|:--|:--|
| $1/r$、Bloch 行模 | **I** | Zb042、Zb005／Zb006 |
| $\varepsilon$、$a$ | **C** | 连续介电模型 |
| 极化率的振子强度形式 | **定理** | 命题 1.1 |
| 氢的离散和／连续补 | **导出＋对照** | 命题 1.2；连续部分是差值 |
| Born／Onsager | **定理（给定 $\varepsilon,a$）** | 命题 2.1–2.2 |
| 三维 Bloch 谱 | **定理** | 命题 3.1（行模直积） |
| 带边／带宽 | **定理** | 命题 3.2 |
| 链的 $\alpha\propto N^2$ | **定理（两能级）／边界** | 命题 4.1；饱和后是 $N$ |
| $t,\varepsilon_v$ | **C／I** | 紧束参数 |

---

## §6 边界

1. **极化率的离散和不是总量**：氢离散 $3.663$ vs $4.5$；连续谱补 $0.837$ 是差值，不是独立积分（同 Zc039 的 TRK 边界）。
2. **溶剂化是连续介电**：$\varepsilon$ 与 $a$ 是 C；氢键/溶剂结构/$\varepsilon(\omega)$ 不在（Zc042 的边界）。
3. **三维能带是"舞台谱"**：$t$ 与 $\varepsilon_v$ 是 C；真实晶体的结构相（Zb072 §11）仍是输入。
4. **链的 $\alpha$ 标度只到 $N^2$**：长链的饱和与激子效应不在；真实 $\alpha\propto N$ 是边界。
5. **没有多体/激子**：DOS 是单粒子谱；相互作用（Zc041 的多参考）不在。

---

## §7 复跑

```bash
cd /Users/oygb/Downloads/Zero261114
python3 src/polarization_band.py
```

**核对数**（`data/polarization_band.json`）：

- 极化率：离散和 $3.663$（$n\le400$）、连续补 $0.837$、总 $4.5$。
- Born：$q=1,a=2$ Å 给 $-3.554$ eV；$a=3$ Å 给 $-2.369$。
- Onsager：$\mu=1.85$ D、$a=1.5$ Å 给 $-0.310$ eV；$a=2$ Å 给 $-0.131$。
- 立方格：$\lambda_{\min}=0$、$\lambda_{\max}=12$、DOS 峰在 $\lambda\approx4$–$7$。
- 链：$N=4\to32$ 的 $\alpha$ $6.37\to336$（$\propto N^2$）。

**一句话**：**极化率是振子强度的 $1/\Delta E^2$ 求和（离散不够，连续补剩余）；溶剂化是 $1/r$ 的介电屏蔽（Born 的 $1/a$、Onsager 的 $1/a^3$）；三维能带是行模的直积（$\lambda=4\sum\sin^2(k_i/2)$，带宽 $12t$）；链的 $\alpha$ 按 $N^2$ 标度（饱和后降为 $N$）。**
