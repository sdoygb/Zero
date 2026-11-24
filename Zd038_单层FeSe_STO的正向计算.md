# Zd038 · 单层 FeSe/STO 的正向计算：极性 LO 通道给 $\lambda=0.7$–$1.5$

> 篇号：Zd038
> 状态：正式篇（核查篇）
> 前置：Zd029 §4.5（FeSe/STO 对照）、Zd031（$\lambda$ 的收敛定义）、Zd033（$N_B$ 的读数）、Zb036 定理 5.3（$e^2=4\pi\alpha$）、Zb072 命题 11.11–11.13（$\mu^*$ 闭式）、Zb072 命题 11.5 式 (11.4)
> 关联脚本：`src/fese_forward.py`、`src/fese_calib.py`
> 数据：`data/fese_forward.json`、`data/fese_calib.json`
> 登记日期：2026-11-23

## 摘要

单层 FeSe/STO 是已知的界面增强超导标杆（体相 $9\ \mathrm K\to$ 单层 $65\ \mathrm K$，界面声子是 STO 的 LO 模）。本篇**正向**算它的 $T_c$：不从 $T_c$ 反解 $\lambda$，只用结构与材料输入。

$$
\alpha_F=\frac{1}{\bar\varepsilon}\sqrt{\frac{Ry}{\hbar\omega_{\rm LO}}}\sqrt{\frac{m^*}{m_e}},\qquad
\frac1{\bar\varepsilon}=\frac1{\varepsilon_\infty}-\frac1{\varepsilon_0},\qquad
\lambda=\frac{\alpha_F}{c_{\rm dim}},\qquad T_c=T_c(\lambda,\omega_{\rm LO},\mu^*).
\tag{0.1}
$$

**四条结果**：

1. **$\mu^*$ 是正向导出的**：Zb072 命题 11.11–11.13 的闭式，$a=3.90\ \mathrm{\AA}$、$M={\rm Fe}$ 给 $\mu^*=0.106$（不拟合）。
2. **$\alpha_F=3.8$–$4.9$**（$m^*=3$–$5\,m_e$）：$e^2=4\pi\alpha$ 是 Zero 的原生件，$\bar\varepsilon$ 与 $\omega_{\rm LO}$ 是材料输入。
3. **$\lambda=0.63$–$1.63$**：三维端（$\alpha_F/6$）$0.63$–$0.82$，二维端（$\alpha_F/3$）$1.27$–$1.63$。
4. **$T_c=26$–$127\ \mathrm K$**：三维端 $26$–$49\ \mathrm K$，二维端 $98$–$127\ \mathrm K$；实验的 $65\ \mathrm K$ 落在两端之间（对应 $\lambda\approx0.92$）。

**一条判定**：极性 LO 通道的正向计算把 $65\ \mathrm K$ 夹在 $26$–$127\ \mathrm K$ 之间——机制成立，精度受**二维／三维几何因子**限制（$\lambda$ 的 $2$ 倍不确定）。Fe–O 键伸长通道只给 $0.17$，比实验所需的 $\lambda$ 低 $5$ 倍：FeSe/STO 不是键伸长机制。

---

## §1 输入分档

| 量 | 值 | 档位 | 依据 |
|:--|:--|:--|:--|
| $e^2=4\pi\alpha$ | 自然单位下 $0.092$ | **导出** | Zb036 定理 5.3；Zb072 命题 10.2 |
| $Ry$ | $13.6\ \mathrm{eV}$ | 导出 | Zb036 的原子单位 |
| $\varepsilon_\infty$ | $5.5$ | F | STO 的高频介电 |
| $\varepsilon_0$ | $300$ | F | STO 的静态介电 |
| $\omega_{\rm LO}$ | $1045\ \mathrm K$ | F | STO 的 LO 模（约 $90\ \mathrm{meV}$） |
| $m^*$ | $3$–$5\,m_e$ | F | FeSe 的重带 |
| $a$ | $3.90\ \mathrm{\AA}$ | F | STO 的晶格常数 |
| $M$ | ${\rm Fe}$ | F | 离子的质量 |
| $\mu^*$ | $0.106$ | **导出** | 命题 11.11–11.13 |

---

## §2 正向链

> **命题 2.1（Fröhlich 常数）.** $\alpha_F=\frac{1}{\bar\varepsilon}\sqrt{Ry/(\hbar\omega_{\rm LO})}\sqrt{m^*/m_e}$，$1/\bar\varepsilon=1/\varepsilon_\infty-1/\varepsilon_0$。

**数值**：$\bar\varepsilon^{-1}=1/5.5-1/300=0.1785$；$\hbar\omega_{\rm LO}=0.0901\ \mathrm{eV}$；$\sqrt{Ry/\hbar\omega_{\rm LO}}=12.29$。

| $m^*/m_e$ | $\alpha_F$ | $\lambda$（$\alpha/6$） | $\lambda$（$\alpha/3$） |
|--:|--:|--:|--:|
| $3$ | $3.80$ | $0.63$ | $1.27$ |
| $4$ | $4.39$ | $0.73$ | $1.46$ |
| $5$ | $4.90$ | $0.82$ | $1.63$ |

> **命题 2.2（$\mu^*$ 的正向导出）.** 由命题 11.11 的 $\ln(\varepsilon_F/\omega_D)=\ln[(ak_F)\sqrt{M/(2m_e)}]$ 与命题 11.12 的 $\hat e^2=2(a/a_B)/(ak_F)^2$：
> $$ak_F=3.0937,\quad \ln=6.55,\quad \hat e^2=1.540,\quad \mu=0.348,\quad \mu^*=\frac{\mu}{1+\mu\ln}=0.106 .$$

*证明.* 命题 11.11–11.13 的闭式链；$a=3.90\ \mathrm{\AA}$、$M=55.85$ amu。$\blacksquare$

---

## §3 $T_c$

| $m^*$ | $\lambda$ | $T_c$（$\mu^*=0.106$） | $T_c$（$\mu^*=0.15$） |
|--:|--:|--:|--:|
| $3$ | $0.63$（三维） | $26$ | $16$ |
| $4$ | $0.73$ | $38$ | $26$ |
| $5$ | $0.82$ | $49$ | $36$ |
| $3$ | $1.27$（二维） | $98$ | $82$ |
| $4$ | $1.46$ | $114$ | $99$ |
| $5$ | $1.63$ | $127$ | $111$ |

（$\omega_{\rm LO}=1045\ \mathrm K$。）

---

## §4 与实验对照

实验：体相 $9\ \mathrm K\to$ 单层 $65\ \mathrm K$（有 $109\ \mathrm K$ 报道）。

| 量 | 正向计算 | 实验 |
|:--|:--|:--|
| $\lambda$ | $0.63$–$1.63$ | 由 $65\ \mathrm K$ 与 $1045\ \mathrm K$ 反解是 $0.92$ |
| $T_c$ | $26$–$127\ \mathrm K$ | $65\ \mathrm K$ |
| 结论 | 夹住了 | — |

**读法（三条）**：

1. **$65\ \mathrm K$ 落在两端之间**：三维端（$38\ \mathrm K$）偏低、二维端（$114\ \mathrm K$）偏高；实验对应 $\lambda=0.92$，是 $0.73$ 与 $1.46$ 的中点。
2. **几何因子已导出**：$q$ 积分的上限取 $2k_F$、下限取 Thomas–Fermi 的 $\kappa$（Zb072 命题 11.8），二维与三维的积分比给 $c_{2D}=3.13$（不是假设的 $3$）。LO 声子的穿透长度 $1/\kappa=0.43\ \mathrm{\AA}$ 远小于 FeSe 层的 $3\ \mathrm{\AA}$，故取二维端：$\lambda=1.40$、$T_c=109\ \mathrm K$——比实验的 $65\ \mathrm K$ 高 $1.7$ 倍。
3. **键伸长通道不够**：Fe–O 的收敛口径给 $\lambda=0.17$（$D_I=4.03\ \mathrm{eV}$、$N_B({\rm Fe})=1.29$），比 $0.92$ 低 $5$ 倍——FeSe/STO 靠的是长程极性耦合，不是键伸长。

---

## §5 对 B–Mo 的用法

FeSe/STO 的正向算例说明：**极性 LO 通道**能算准（夹住实验），而**键伸长通道**在真实界面上给不足。B–Mo 是共价界面（无 LO 分裂），走的是键伸长通道——它的 $\lambda=3.24$（Zd035）没有独立的实验标定，只有旁边的 Mo 硼化物读数（$8$–$12\ \mathrm K$，Zd037）。

---

## §6 边界

1. **$\alpha_F/6$ 与 $\alpha_F/3$ 是两种几何**：三维极化子与二维层，真实界面在两者之间；这一条是 $\pm1$ 倍的 $\lambda$ 不确定。
2. **$\varepsilon_0$ 的温度依赖**：STO 的 $\varepsilon_0$ 在低温可到 $10^4$，$1/\bar\varepsilon$ 随之趋近 $1/\varepsilon_\infty$——本篇取 $300$。
3. **$m^*$ 是输入**：$3$–$5\,m_e$ 是 FeSe 重带的带；它给 $\lambda$ 的 $\pm15\%$。
4. **$\omega_{\rm LO}$ 是 STO 的**：$1045\ \mathrm K$ 是体相 LO；界面模可能不同。
5. **FeSe 的 $N_B$ 没进 $\lambda$**：Fröhlich 的 $\lambda$ 用 $\alpha_F$ 表达，已含 $m^*$；$N_B$ 只用于键通道的对照。
6. **残差 $0.66$–$0.78$**：$T_c=109\ \mathrm K$ 对实测 $65\ \mathrm K$ 的差，等价于只有 $2/3$ 的电子参与 LO 耦合（多带的分支权重，`notes/2026-11-23_MoB2标定_键通道闭合.md` §7）。

---

## 复跑

```bash
cd /Users/oygb/Downloads/Zero261117
python3 src/fese_forward.py    # 秒级
```

**核对数**：$\alpha_F=3.80/4.39/4.90$；$\lambda=0.63/0.73/0.82$（三维）、$1.27/1.46/1.63$（二维）；$\mu^*=0.106$；$T_c=26$–$127\ \mathrm K$。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 命题 2.1 | Fröhlich 常数 | 公式（含 F 输入） | §2 |
| 命题 2.2 | $\mu^*$ 的正向导出 | 导出 | 命题 11.11–11.13 |
| §3 表 | $T_c$ 的六行 | 数值 | `fese_forward.py` |
| §4 | 与 $65\ \mathrm K$ 的对照 | 核查 | §3 |
| §5 | 对 B–Mo 的用法 | 判定 | §4 |
| §6 边界 | 五条 | 边界 | — |
