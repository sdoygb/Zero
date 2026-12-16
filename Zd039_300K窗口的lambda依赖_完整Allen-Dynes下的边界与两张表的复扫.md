# Zd039 · 300 K 窗口的 $\lambda$ 依赖：完整 Allen–Dynes 下的边界与两张表的复扫

> 篇号：Zd039
> 状态：正式篇（推导篇）
> 前置：Zd002（四个材料数）、Zd003（McMillan 窗口）、Zd010（候选扫描）、Zb072 §11（Allen–Dynes 形式与 $\mu^*$）
> 关联脚本：`ZeroGPU/src/zd039_window_ad.py`
> 数据：`ZeroGPU/results/zd039_window_ad.json`；材料表沿用 `_staging/批量Tc_全表.csv`（1058 条）与 `_staging/MP_声子_分档_全表.csv`（7678 条）
> 登记日期：2026-12-04

## 摘要

Zd003 的 $T_c/\omega_{\log}<0.275$ 是 McMillan 形式（$f_1=f_2=1$）的上限。完整 Allen–Dynes 多出两个因子，其中 $f_1$ 随 $\lambda$ 增长，故比值

$$
R(\lambda;\mu^*,r):=\frac{T_c}{\omega_{\log}}
=\frac{1}{1.2}\exp\Bigl[-\frac{1.04(1+\lambda)}{\lambda-\mu^*(1+0.62\lambda)}\Bigr]f_1(\lambda)f_2(\lambda,r),
\qquad r:=\frac{\omega_2}{\omega_{\log}}
\tag{0.1}
$$

**无上界**（定理 1.1）。于是 300 K 的必要条件不是一条常数 $\omega_{\log}$ 门，而是曲线

$$
\omega_{\log}^{\rm req}(\lambda;\mu^*,r)=\frac{300}{R(\lambda;\mu^*,r)} .
\tag{0.2}
$$

**三条结果**：

1. **无上界（定理 1.1）**：$r\ge1$ 时 $f_2\ge1$，$f_1\ge(\lambda/\Lambda_1)^{1/2}$，$\exp[g(\lambda)]\to e^{-1.04/a}>0$（$a=1-0.62\mu^*$），故 $R\to\infty$。McMillan 的 $0.275$ 是 $f_1=f_2=1$ 的极限，不是完整 AD 的上限。
2. **边界表（命题 2.1）**：$\mu^*=0.10$、$r=1.00$–$1.17$ 时，$\omega_{\log}^{\rm req}$ 在 $\lambda=2$ 是 $1767$–$1842\ \mathrm K$，$\lambda=3$ 是 $1271$–$1363\ \mathrm K$，$\lambda=4$ 是 $1036$–$1136\ \mathrm K$，$\lambda=5$ 是 $894$–$996\ \mathrm K$，$\lambda=8$ 是 $670$–$765\ \mathrm K$。常数 $1091\ \mathrm K$ 在 $\lambda\le4$ 是保守近似，在 $\lambda\ge5$ 高于边界。
3. **两张表的复扫（命题 3.1）**：JARVIS 1051 条有解，$0/1051$ 过 300 K（$r=1.0$／$1.17$／$2.0$ 三档都 $0$），最高 $36.6\ \mathrm K$（MoN，$r=1.17$）；MP 7608 条有解，$0/7608$，最高 $15.2\ \mathrm K$。空集不是被常数门误杀：在曲线门下，最近的材料仍差 $8.5$–$10$ 倍 $\omega_{\log}$。

**一条判定**：300 K 的门是 $\lambda$–$\omega_{\log}$ 平面上的曲线；筛查时若 $\lambda$ 未知，只能用「$\lambda\le\Lambda$ 上最弱的那条」当必要条件，$\Lambda$ 由稳定性／AD 适用域给（输入）。在 $\Lambda=5$ 时这条最弱门是 $894\ \mathrm K$，在 $\Lambda=8$ 时是 $670\ \mathrm K$。

---

## §1 完整 AD 的比值

> **定义 1.1（完整 Allen–Dynes）.** 取
> $$T_c=\frac{\omega_{\log}}{1.2}\exp\Bigl[-\frac{1.04(1+\lambda)}{\lambda-\mu^*(1+0.62\lambda)}\Bigr]f_1f_2,$$
> $$f_1=\Bigl[1+\Bigl(\frac{\lambda}{\Lambda_1}\Bigr)^{3/2}\Bigr]^{1/3},\quad
> \Lambda_1=2.46(1+3.8\mu^*),$$
> $$f_2=1+(r-1)\frac{\lambda^2}{\lambda^2+\Lambda_2^2},\quad
> \Lambda_2=1.82(1+6.3\mu^*)\,r,$$
> $$r=\frac{\omega_2}{\omega_{\log}},\qquad
> \omega_2=\Bigl[\frac{2}{\lambda}\int\alpha^2F(\omega)\,\omega\,d\omega\Bigr]^{1/2}.$$
> 常数 $1.04$、$1.2$、$0.62$、$2.46$、$3.8$、$1.82$、$6.3$ 是 Allen–Dynes 形式的标准常数（Zb072 §11.5 的口径）。

> **命题 1.1（McMillan 是 $f_1=f_2=1$ 的特例）.** 在定义 1.1 中令 $f_1=f_2=1$，则 $R(\lambda)$ 严格增、且
> $$R(\lambda)<\frac{1}{1.2}\exp\Bigl[-\frac{1.04}{1-0.62\mu^*}\Bigr].$$
> $\mu^*=0.10$ 时上限是 $0.2750$。

*证明.* 与 Zd003 定理 1.1 同：$g(\lambda)=-1.04(1+\lambda)/(a\lambda-\mu^*)$，$g'=1.04(a+\mu^*)/(a\lambda-\mu^*)^2>0$，$\lim g=-1.04/a$。$\blacksquare$

> **定理 1.1（完整 AD 的比值无上界）.** 设 $0\le\mu^*<1/0.62$，$a=1-0.62\mu^*$，$r\ge1$。则 $R(\lambda;\mu^*,r)$ 在 $\lambda\to\infty$ 时无上界：
> $$\lim_{\lambda\to\infty}R(\lambda;\mu^*,r)=+\infty.$$

*证明.* 记 $g(\lambda)$ 如命题 1.1。由 $\lim g=-1.04/a$，有 $\exp[g(\lambda)]\to e^{-1.04/a}>0$。$r\ge1$ 给 $f_2\ge1$。又 $(1+x)^{1/3}\ge x^{1/3}$，取 $x=(\lambda/\Lambda_1)^{3/2}$ 得
$$f_1=\Bigl[1+\Bigl(\frac{\lambda}{\Lambda_1}\Bigr)^{3/2}\Bigr]^{1/3}\ge\Bigl(\frac{\lambda}{\Lambda_1}\Bigr)^{1/2}.$$
于是
$$R(\lambda)\ge\frac{1}{1.2}\,e^{g(\lambda)}\Bigl(\frac{\lambda}{\Lambda_1}\Bigr)^{1/2}\xrightarrow{\lambda\to\infty}+\infty. \qquad\blacksquare$$

**读法.** McMillan 的上限来自 $g$ 的极限；完整 AD 的 $f_1$ 以 $\lambda^{1/2}$ 增长，把这条上限打掉。**$f_1$ 的 $\sqrt{\lambda}$ 是拟合形式在大 $\lambda$ 端的行为，不是物理预言**；AD 的适用域要另给 $\lambda$ 的上界（§5 边界 1）。

> **推论 1.2（300 K 的必要条件是一条曲线）.** 对给定的 $(\mu^*,r)$，$T_c\ge300\ \mathrm K$ 等价于
> $$\omega_{\log}\ge\omega_{\log}^{\rm req}(\lambda;\mu^*,r)=\frac{300}{R(\lambda;\mu^*,r)}.$$

*证明.* (0.1) 两边乘 $\omega_{\log}$，代入 $T_c=300$ 解出。$\blacksquare$

---

## §2 边界表

> **命题 2.1（$\omega_{\log}^{\rm req}$ 的数值）.** $\mu^*=0.10$，$r=1.00$／$1.06$／$1.17$：

| $\lambda$ | McMillan (K) | AD, $r=1.00$ (K) | AD, $r=1.06$ (K) | AD, $r=1.17$ (K) |
|--:|--:|--:|--:|--:|
| $1.0$ | $4308$ | $4100$ | $4078$ | $4047$ |
| $1.5$ | $2632$ | $2415$ | $2389$ | $2352$ |
| $2.0$ | $2086$ | $1842$ | $1811$ | $1767$ |
| $2.5$ | $1822$ | $1547$ | $1512$ | $1462$ |
| $3.0$ | $1667$ | $1363$ | $1325$ | $1271$ |
| $4.0$ | $1495$ | $1136$ | $1096$ | $1036$ |
| $5.0$ | $1402$ | $996$ | $955$ | $894$ |
| $6.0$ | $1345$ | $898$ | $858$ | $797$ |
| $8.0$ | $1301$ | $765$ | $728$ | $670$ |
| $10.0$ | $1235$ | $678$ | $643$ | $588$ |

*证明.* 把 (0.1) 的 $R$ 代入 (0.2)，逐点求值（脚本 `src/zd039_window_ad.py`，$T_c=300$；McMillan 列取 $f_1=f_2=1$）。$\blacksquare$

**读法（三条）.**

1. **修正随 $\lambda$ 增大**：$\lambda=2$ 时完整 AD 比 McMillan 低 $12\%$–$15\%$；$\lambda=5$ 时低 $29\%$–$36\%$；$\lambda=8$ 时低 $41\%$–$48\%$。用 McMillan 的门筛高 $\lambda$ 候选，会把边界抬得过高。
2. **常数 $1091\ \mathrm K$ 的位置**：$\lambda\le4$ 时曲线在 $1036$–$1842\ \mathrm K$，$1091$ 落在下沿附近，作为**保守**预筛（放进来多、漏掉少）成立；$\lambda\ge5$ 时曲线降到 $894$–$996\ \mathrm K$，$1091$ 高于边界，会把 $\omega_{\log}$ 在 $996$–$1091\ \mathrm K}$ 的高 $\lambda$ 候选误丢。
3. **$\mu^*$ 的口径**：表用 $0.10$；取 $0.12$ 时 $\lambda=4$ 的带是 $1087$–$1149\ \mathrm K$，与 slab 模型谱的估计一致（$r=1.06$–$1.17$）。$\mu^*$ 每变 $0.01$，边界移约 $5\%$。

---

## §3 两张表的复扫

**数据与口径.** JARVIS 1058 条：$\lambda$、$\omega_{\log}$、$\mu^*$ 取 `_staging/批量Tc_全表.csv` 的表值；$r$ 取 $1.00$／$1.17$／$2.00$ 三档（不逐条用原始谱的 $r$，因为 $r$ 的尾部超出 AD 拟合域，见 §5 边界 2）。MP 7678 条：$\lambda$、$\omega_{\log}$ 取 `_staging/MP_声子_分档_全表.csv`，$\mu^*=0.10$，$r$ 同上。$T_c$ 用定义 1.1。

> **命题 3.1（复扫）.**

| 表 | 条数 | 有解 | 过 300 K（$r=1.00$／$1.17$／$2.00$） | 最高 $T_c$ | 最高条目 |
|:--|--:|--:|:--|--:|:--|
| JARVIS | $1058$ | $1051$ | $0$／$0$／$0$ | $36.6\ \mathrm K$（$r=1.17$） | MoN（$\lambda=1.367$，$\omega_{\log}=307.3\ \mathrm K$） |
| MP | $7678$ | $7608$ | $0$／$0$ | $15.2\ \mathrm K$（$r=1.17$） | HMo（$\lambda=1.03$，$\omega_{\log}=195.9\ \mathrm K$） |

*证明.* 逐条代入定义 1.1；有解指 $\lambda>\mu^*(1+0.62\lambda)$（脚本 `src/zd039_window_ad.py`，数据 `data/zd039_window_ad.json`）。$\blacksquare$

**JARVIS 前五（$r=1.17$）**：

| 材料 | $\lambda$ | $\omega_{\log}$ (K) | $T_c^{\rm AD}$ (K) | $T_c^{\rm McMillan}$ (K) |
|:--|--:|--:|--:|--:|
| MoN | $1.367$ | $307.3$ | $36.6$ | $33.0$ |
| CV | $2.325$ | $172.6$ | $34.1$ | $27.7$ |
| B$_2$Mg | $0.696$ | $846.3$ | $30.4$ | $29.3$ |
| B$_2$Ca | $0.868$ | $511.7$ | $29.6$ | $28.1$ |
| NZr | $0.955$ | $423.2$ | $29.2$ | $27.5$ |

**读法（三条）.**

1. **三档 $r$ 的复扫都给 $0/1051$**：最高 $36.6\ \mathrm K$ 离 300 K 差 $8.2$ 倍。MP 的最高 $15.2\ \mathrm K$ 差 $19.7$ 倍。
2. **最近的材料差 $8.5$–$10$ 倍 $\omega_{\log}$**：MoN 的 $\omega_{\log}^{\rm req}(\lambda=1.367)$ 是 $2613$–$2674\ \mathrm K$，差 $8.5$–$8.7$ 倍；B$_2$Mg 在 $\lambda=0.696$ 的边界约 $8.4\times10^3\ \mathrm K$，差约 $10$ 倍。这是「补 $\omega$」的代价，不是「补 $\lambda$」的代价。
3. **空集的原因是 joint 楔形**：$\lambda\ge2$ 的 131 条里 $\omega_{\log}$ 最大 $172.6\ \mathrm K$，而 $\lambda=2$ 的边界是 $1767$–$1842\ \mathrm K$，差 $10$ 倍以上；$\lambda\ge5$ 的 31 条里最大 $48.7\ \mathrm K$，而 $\lambda=5$ 的边界是 $894$–$996\ \mathrm K$，差 $18$ 倍以上。

---

## §4 对筛查的意思

1. **门是曲线，不是常数**：给定 $(\lambda,\mu^*,r)$，用 (0.2) 判；$T_c=300\ \mathrm K$ 的必要条件是 $\omega_{\log}\ge\omega_{\log}^{\rm req}$。常数门只在 $\lambda\le4$ 作保守预筛。
2. **$\lambda$ 未知时的最弱必要门**：在网格上 $\omega_{\log}^{\rm req}$ 随 $\lambda$ 单调减（命题 2.1 的列），故在 $\lambda\le\Lambda$ 的范围内，最弱的必要条件是 $\omega_{\log}\ge\omega_{\log}^{\rm req}(\Lambda)$。$\Lambda=5$ 给 $894\ \mathrm K$，$\Lambda=8$ 给 $670\ \mathrm K$。这条门不误丢高 $\lambda$ 候选，但会放进更多的低 $\lambda$ 候选——它适合做「先粗筛、再算 $\lambda$」。
3. **顺序**：原来的「先 $\omega$ 后 $\lambda$」是按常数门写的。曲线门下，$\omega$ 门阈值依赖 $\lambda$，两件事耦合：要么先估 $\lambda$（分档），再按 (0.2) 判；要么用第 2 条的最弱门做粗筛。两种写法都不需要先算全部 $\lambda$。
4. **体相 300 K 的结论不变**：JARVIS 与 MP 在曲线门下仍是 $0/1051$、$0/7608$；要过 300 K，得换舞台（界面／高压）或换信道（非声子）。本篇只给「给定 $(\lambda,\omega_{\log})$ 的必要条件」，不给材料。

---

## §5 边界

1. **AD 形式的适用域**：$f_1\propto\sqrt{\lambda}$ 是拟合形式在大 $\lambda$ 端的行为；$\lambda$ 的上界由晶格稳定性与 AD 适用域给（输入）。定理 1.1 是「AD 形式内」的命题，不是「物理上 $T_c/\omega_{\log}$ 真能无限大」。
2. **$r$ 的取值**：JARVIS 原始谱的 $r=\omega_2/\omega_{\log}$ 中位 $1.42$、四分位 $[1.18,2.71]$、最大 $63.2$（$n=1040$）；尾部超出 AD 拟合域。复扫固定 $r=1.00$／$1.17$／$2.00$ 三档，是控制变量，不是逐条读数。
3. **$\mu^*$**：边界表用 $0.10$；JARVIS 用表内逐条的 $\mu^*$，MP 用 $0.10$。$\mu^*$ 的 $O(10\%)$ 不确定给边界 $O(5\%)$ 的移动。
4. **数据**：两张表的 $T_c$ 是 Allen–Dynes 计算值（JARVIS）与分档模型值（MP），不是实测；空集是「这张表」的空集，不是「世界」的空集。
5. **$300\ \mathrm K$ 是约定**：换目标温度把 (0.2) 的分子换掉即可。

---

## 复跑

```bash
cd /Users/oygb/Downloads/Zero261117
python3 src/zd039_window_ad.py
```

**核对数**：$\lambda=2$ 的 $1767$–$1842\ \mathrm K$；$\lambda=4$ 的 $1036$–$1136\ \mathrm K$；$\lambda=5$ 的 $894$–$996\ \mathrm K$；$\lambda=8$ 的 $670$–$765\ \mathrm K$；JARVIS $0/1051$、max $36.6\ \mathrm K$；MP $0/7608$、max $15.2\ \mathrm K$。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1 | 完整 AD 与 $f_1,f_2$ | 标准形式 | Zb072 §11.5 |
| 命题 1.1 | McMillan 是 $f_1=f_2=1$ 的特例 | 定理 | §1、Zd003 定理 1.1 |
| 定理 1.1 | $R$ 无上界 | 定理（AD 形式内） | §1 |
| 推论 1.2 | 300 K 的必要条件 | 推论 | §1 |
| 命题 2.1 | 边界表 | 数值 | 脚本 |
| 命题 3.1 | 两张表复扫 | 数值 | 脚本、数据 |
| §4 判定 | 曲线门与最弱门 | 判定 | §2–§3 |
| §5 边界 | 五条 | 边界 | — |
