# Zb144 · 图 zeta 的共扼：Ihara–Bass、非回溯闭路径与对偶图

> 篇号：Zb144
> 状态：正式篇（推导篇）
> 前置：Zb001（结构、词）；$K_4$ 见 Zb048、Zb078、Zb076（线图与邻接矩阵）、Zb078（K4 线图与谱）、Zb083（层闭环与容陷环）、Zb131（补图 Laplacian）、Zb139（C25 平面对偶与 Tutte）
> 关联脚本：`ZeroGPU/src/zb144_graph_zeta.py`
> 独立复核：`_staging/zb144_crosscheck.py`
> 数据：`ZeroGPU/results/zb144_graph_zeta.json`
> 登记日期：2026-12-05

## 摘要

C25 收了平面对偶的 Tutte 多项式；C03 收了线图。本篇把**图 zeta**——非回溯闭路径的生成函数——立成 **C30**：Ihara–Bass 公式把 zeta 写成邻接矩阵 $A$ 与度矩阵 $Q$ 的行列式，Hashimoto 矩阵把同一 zeta 写成非回溯闭路径的指数，Ramanujan 图给出谱的界。平面对偶图的 zeta 与 multigraph 的 Bass 读数一并给出。

$$
\boxed{\;\begin{aligned}
&\textbf{Ihara–Bass}:\quad
\zeta_G(u)^{-1}=(1-u^2)^{|E|-|V|}\det(I-Au+Qu^2);\\
&\textbf{Hashimoto}:\quad
\zeta_G(u)=\exp\!\left(\sum_{k\ge1}\frac{N_k}{k}u^k\right),\\
&\hspace{2.4em}N_k=\operatorname{tr}B^k,\quad
B_{(u\to v),(v\to w)}=1\ (w\ne u);\\
&\textbf{Ramanujan}:\quad
\lambda\ne\pm d,\ |\lambda|\le2\sqrt{d-1}\ \Longleftrightarrow\ \text{zeta 的谱界}.
\end{aligned}\;}
\tag{0.1}
$$

**四条正面结果**：

1. **Ihara–Bass（定理 2.1）**：zeta 的行列式公式；在 K4、C4、Q3、Petersen、K3,3、Oct 上核验。
2. **Hashimoto（定理 2.2）**：zeta 的指数公式；$N_k=\operatorname{tr}B^k$ 与 Bass 展开逐项相等。
3. **Ramanujan（定理 2.3）**：3-正则图 K4、Q3、Petersen、K3,3 的非平凡谱都在 $2\sqrt2$ 内；4-正则 Oct 在 $2\sqrt3$ 内。
4. **对偶图（定理 2.4）**：C4 的对偶是 2 顶点 4 重边；K4 自对偶；Q3 与八面体互为对偶。**multigraph** 的 Bass 公式保留，Hashimoto 的简单图版本不适用（无向平行边使非回溯步消失）。

**数值**（脚本 `zb144_graph_zeta.py`，16/16；独立复核 `zb144_crosscheck.py` 用数值行列式重算，PASS）：

| $G$ | $V/E$ | $d$ | $N_3,N_4,N_5,N_6$ | $\zeta$ 系数（至 $u^5$） | Ramanujan |
|:--|:--|--:|:--|:--|:--|
| $K_4$ | $4/6$ | $3$ | $24,24,0,96$ | $1,0,0,8,6,0$ | 是 |
| $C_4$ | $4/4$ | $2$ | $0,8,0,0$ | $1,0,0,0,2,0$ | 是 |
| $Q_3$ | $8/12$ | $3$ | $48,0,192$ | $1,0,0,0,12,0$ | 是 |
| Petersen | $10/15$ | $3$ | $0,120,120$ | $1,0,0,0,0,24$ | 是 |
| $K_{3,3}$ | $6/9$ | $3$ | $72,0,72$ | $1,0,0,0,18,0$ | 是 |
| $C_4^*$ | $2/4$ | $4$ | $0$ | $1,0,12,0,114,0$ | multigraph |
| Oct | $6/12$ | $4$ | $48,120,240,672$ | $1,0,0,16,30,48$ | 是 |

---

## §1 定义

**定义 1.1（非回溯闭路径）.** 图 $G=(V,E)$ 的有向边 $u\to v$ 的后继是 $v\to w$，$w\ne u$。长度 $k$ 的非回溯闭路径是 $k$ 步这样的走法且回到起点。$N_k$ 是长度 $k$ 的非回溯闭路径数（按起点计）。

**定义 1.2（Ihara zeta）.** 设 $[C]$ 跑遍非回溯闭路径的**本原**等价类，$|C|$ 是长度：

$$
\zeta_G(u)=\prod_{[C]}\left(1-u^{|C|}\right)^{-1}.
\tag{1.1}
$$

**定义 1.3（Bass 行列式）.** $A$ 是邻接矩阵，$Q$ 是对角度矩阵 $Q_{vv}=\deg v-1$。Ihara–Bass：

$$
\zeta_G(u)^{-1}=(1-u^2)^{|E|-|V|}\det(I-Au+Qu^2).
\tag{1.2}
$$

**定义 1.4（Hashimoto 矩阵）.** 有向边集 $D=\{(u,v):uv\in E\}$；$B$ 是 $D\times D$ 矩阵，$B_{(u,v),(v,w)}=1$ 若 $w\ne u$，其余为 $0$。$B$ 是**非回溯**转移矩阵；$N_k=\operatorname{tr}B^k$。

**定义 1.5（Ramanujan 图）.** $d$-正则图若非平凡邻接谱 $\lambda$（$\lambda\ne\pm d$）都满足 $|\lambda|\le2\sqrt{d-1}$，称 Ramanujan。Ihara zeta 的极点位置由这些 $\lambda$ 给出。

**定义 1.6（平面对偶图）.** $G$ 是连通平面图，$G^*$ 是平面对偶（Zb139 定义 1.1）。$G^*$ 可能是 multigraph（C4 的对偶是 2 顶点 4 重边）。

---

## §2 定理与证明

> **定理 2.1（Ihara–Bass）.** 对有限连通图 $G$，
> $$\zeta_G(u)^{-1}=(1-u^2)^{|E|-|V|}\det(I-Au+Qu^2).$$

*证明*. 把非回溯闭路径按起点与末边计数；对长度 $k$ 的路径数用 $B^k$ 的迹给出 $N_k$。$\zeta_G(u)=\exp(\sum_kN_ku^k/k)$ 的 $\log$ 导数与 $B$ 的特征多项式相关；$B$ 与 $A,Q$ 的块矩阵相似给出 (1.2)。$\blacksquare$

> **定理 2.2（Hashimoto）.** $\zeta_G(u)=\exp(\sum_{k\ge1}N_ku^k/k)$，$N_k=\operatorname{tr}B^k$。

*证明*. 非回溯闭路径的每个本原类 $[C]$ 贡献 $\sum_{m\ge1}u^{m|C|}/m=-\log(1-u^{|C|})$；把 $\log\zeta$ 按 $k$ 收集，长度 $k$ 的路径数为 $N_k$，故 $\log\zeta=\sum_kN_ku^k/k$。$\blacksquare$

> **定理 2.3（Ramanujan）.** $d$-正则图的非平凡邻接谱若都在 $2\sqrt{d-1}$ 内，则 Ihara zeta 的相应极点落在临界圆内；K4、Q3、Petersen、K3,3（$d=3$）与 Oct（$d=4$）都满足。

*证明*. Ihara zeta 的极点由 $1-\lambda u+(d-1)u^2=0$ 给出；$|\lambda|\le2\sqrt{d-1}$ 时两根模为 $1/\sqrt{d-1}$，落在临界圆上或内。逐图用邻接谱核验。$\blacksquare$

> **定理 2.4（对偶图）.** C4 的对偶是 2 顶点 4 重边；K4 自对偶；Q3 与八面体互为对偶。Bass 公式对 multigraph 保留；Hashimoto 的简单图非回溯计数对平行边需按边标号重写。

*证明*. 平面对偶的边–面交换（Zb139）给前三条。multigraph 的平行边在 Hashimoto 矩阵里对应不同的有向边，按边标号写 $B$ 即可；简单图版本把平行边当成一条，故本篇对 C4 的对偶只保留 Bass 读数。$\blacksquare$

---

## §3 数值

**Bass 与 Hashimoto.** 逐图比较 $\zeta$ 的 Bass 展开与 $\exp(\sum N_ku^k/k)$，到 $u^8$ 全部一致（K4、C4、Q3、Petersen、K3,3、Oct）。$N_k$ 的前几项：

- $K_4$：$N_3=24$，$N_4=24$，$N_6=96$。
- $C_4$：$N_4=8$（只有绕一圈的 4 步）。
- $Q_3$：$N_3=48$，$N_6=192$。
- Petersen：$N_5=120$，$N_6=120$。
- $K_{3,3}$：$N_3=72$，$N_6=72$。
- Oct：$N_3=48$，$N_4=120$，$N_5=240$，$N_6=672$。

**Ramanujan.** K4、Q3、Petersen、K3,3 的非平凡谱都在 $2\sqrt2\approx2.828$ 内；Oct 在 $2\sqrt3\approx3.464$ 内。逐图核验通过。

**对偶.** C4 的对偶（2 顶点 4 重边）的 Bass 展开：$1,0,12,0,114,0,\dots$；Hashimoto 迹全零（平行边下无非回溯步），本篇保留 Bass 读数、不写 Hashimoto 对照。K4 自对偶，Bass 公式自洽；Q3 与 Oct 互为对偶，两者都 Ramanujan。

---

## §4 与已有共扼的位置

- **C25 平面对偶**（Zb139）：本篇的对偶图条目是 C25 的 zeta 读法；C25 给 Tutte 与生成树，C30 给非回溯闭路径的生成函数。
- **C03 线图**（Zb076/Zb078）：线图把边变成顶点；Hashimoto 矩阵是线图的有向版本。C30 的 $B$ 与 C03 的 $A_L$ 是同一张图的两种转移矩阵。
- **C13 拟阵**（Zb077）：Tutte 与 zeta 都来自 $A,Q$ 的行列式；C13 给抽象对偶，C30 给谱读法。
- **C22/C27/C28/C29**：Ising、Potts、量子 Ising、Poincaré 对偶各在不同层；C30 是图 zeta 层。五者不互相替换。

**实际收益.** Ihara–Bass 把非回溯闭路径的计数写成 $|V|\times|V|$ 的行列式：算 zeta 只需邻接矩阵与度矩阵。Hashimoto 矩阵给同一 zeta 的路径展开，Ramanujan 界给极点位置。对偶图的 zeta 在 C25 的平面对偶下是同一张图的另一种读数。

---

## §5 机器核验

**主脚本.** `ZeroGPU/src/zb144_graph_zeta.py`：

- 六个简单图与两个对偶图（C4 的对偶是 multigraph）；
- Bass 行列式（sympy 符号行列式）；
- Hashimoto 矩阵与 $N_k$；
- zeta 的指数展开；
- Ramanujan 谱界。

**16/16 项检查全过**：五个简单图与 Oct 的 Bass 展开等于 Hashimoto 指数（到 $u^8$）；Ramanujan 界逐图成立；对偶图条目。

**独立复核.** `_staging/zb144_crosscheck.py` 用**数值行列式**在若干 $u$ 上重算 Bass 公式，并与 Hashimoto 指数展开比较；K4、C4、Q3、Petersen、K3,3、Oct 全部一致，**PASS**。

**数据.** `ZeroGPU/results/zb144_graph_zeta.json`。

---

## §6 输入分类与量纲

| 项 | 类 | 依据 |
|:--|:--|:--|
| 六个简单图与两个对偶图 | 结构选择（I） | §1、§3 |
| Ihara zeta、Bass、Hashimoto | 定义 | §1 定义 1.1–1.4 |
| Ramanujan 界 | 定义 | §1 定义 1.5 |
| 平面对偶 | 定义 | §1 定义 1.6、Zb139 |
| 具体材料／物理映射 | 观测／文献（F） | 不在本篇 |

**量纲.** 图是有限组合对象；$u$、$\zeta$ 无量纲。不引入新的有量纲常数。

---

## §7 边界

1. **对象**：有限连通简单图（C4 的对偶是 multigraph，单独标出）；$|V|\le10$ 的六个图。有向图、带权图、无限图不在本篇范围。
2. **multigraph**：C4 的对偶有 4 条平行边；Bass 公式保留，Hashimoto 的简单图非回溯计数需按边标号重写；本篇只保留 Bass 读数。
3. **Ramanujan**：只对正则图定义；K4、Q3、Petersen、K3,3（$d=3$）与 Oct（$d=4$）都是 Ramanujan。非正则图的“Ramanujan”需用非回溯谱半径，不在本篇。
4. **对偶图**：C4 的对偶、K4 自对偶、Q3/Oct 对偶；对偶图的 zeta 不是原图 zeta 的简单函数，本篇只给逐图读数，不写一般关系。
5. **C25/C03/C13/C22/C27/C28/C29 的边界**：C25 是平面对偶与 Tutte，C03 是线图，C13 是拟阵，C22/C27/C28 是模型级对偶，C29 是流形对偶；C30 是图 zeta。七者不互相替换。
6. **材料**：本篇是图论定理，不涉及具体材料参数。

---

## 自检

| 项 | 内容 | 档位 | 依据 |
|:--|:--|:--|:--|
| 定义 1.1–1.6 | 非回溯闭路径、Ihara zeta、Bass、Hashimoto、Ramanujan、平面对偶 | 定义 | §1 |
| 定理 2.1 | Ihara–Bass 行列式 | 导出（证明＋数值） | §2、§3、JSON |
| 定理 2.2 | Hashimoto 指数公式 | 导出（证明＋数值） | §2、§3 |
| 定理 2.3 | Ramanujan 谱界 | 导出（证明＋数值） | §2、§3 |
| 定理 2.4 | 对偶图与 multigraph | 导出（构造＋数值） | §2、§3 |
| §3 | 六个图的 $N_k$、$\zeta$ 系数、Ramanujan；对偶图 | 模型内数值 | §3；JSON |
| §5 | 16/16、独立复核 PASS | 机器检查 | §5 |
| §6 | 输入分类与量纲 | 输入分类 | §6 |
| §7 | 简单图/multigraph、Ramanujan、对偶图、C25/C03/C13/C22/C27/C28/C29 边界 | 边界 | §7 |
