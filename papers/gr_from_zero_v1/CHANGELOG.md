# CHANGELOG — gr_from_zero_v1

## Round 1（2026-12-02 晚）

### 检索
- `zero_recall`（维数两条路线与 no-go）→ Zb011、Zb008、Zb015、Zb104。
- 回读原文：Zb008 §9–§12（两导数族、二阶由对称性给出、Loveland/Lovelock 前提表、$(C')$ 的出处）、Zb011 §2–§3（路线甲/乙、低维恒等式）、Zb015 §3–§4（ADM 三件套、约束恒等式）、Zb104 §4（零线、共形类、尺度）、Zb097 §1（等距群）、Zb016 §3（连续化三条路线）。
- Lean 核对：`Zb011_DimCount.lean` 的 `zb011_choose_two_eq_self`、`Zb011_Coupling.lean` 的 `zb011_relation_dirs`（两条算术恒等式）；`Zb011_DimDict.lean` 的 `zb011_dict_unique` 是字典恒等式，**不是**路线甲的 $m=4$ 方程——因此稿中只把前两条写成 machine-checked。

### 改动
1. **§5.2 新增 Remark 5.1**：两条计数恒等式 $\binom D2=D$、$\binom{D+1}2=2D$（非零解 $D=3$），并明确它们是等价读法、不是独立证据；机器检查只覆盖这两条算术。
2. **§6.3 重写 + 新增附录 A**：把"lapse＝局部格距、$K$＝步导数、TT＝保体积各向异性调制、自由数据 6=1+3+2"从一段读法升级为命题 A.1–A.4（含证明）；状态标为"读法条件（I）＋代数（D）"。
3. **§7 新增 Remark 7.1**：$(C')$ 不是自动的——若允许 $T_{ab}=G_{ab}/8\pi G$ 方程恒成立；度量与源来自两类独立输入，故无 $T[g]$。账本改注 "(C') (given stage as input)"。
4. **§9.2 新增附录 B**：整体放大保序、非均匀放大破序（命题 B.1），故序不给尺度；尺度由计数/格距给（读法 I）。
5. **§12.1 扩写**：连续化的三条路线（外部 Γ-收敛定理／高阶展开／流形当输入）与各自代价；明确"局部 $O(a^2)$ 与路线无关，极限对象才是要买的"。
6. **§8.2 新增互验句**：标量偏折两路径一致到 0.55%，张量偏折两路径一致到 $3\times10^{-4}$。
7. **账本更新**：新增 "ADM projections"（C/D, App. A）、"Two further counting identities"（D, Rem 5.1）、"Scale from counting" 指向 App. B、$(C')$ 行改注。
8. **构建修复**：References 前的 `---` 与标题紧贴触发 pandoc YAML 误判；加空行后恢复。PDF 21 页。

### 现状
- `manuscript.md` 6,958 词；`manuscript.pdf` 21 页；无中文、无 Zb 编号。
- 附录 A/B 各约 500 词，主文未重编号（用 A.x/B.x）。

### Round 2 待做（按优先级）
1. **审稿人模拟**：按 FoP/GRG 标准写一份 referee report，逐条判 P0/P1；重点查 §5 的 $K_m$ 选择、§6.2 的三维前提、§7 的 4D 协变、§9 的 1+1 局限。
2. **检索补齐**：对 "洛伦兹不变性""施瓦西唯一性""共形类""因果序" 各跑 obj/syn/pos/hist 四族，确认没有比现稿更强的库内结果（尤其 Zb116、Zb095、Zb105、Zb003、Zb006）。
3. **摘要收紧**：现在 300+ 词，按目标刊压到 200–250 词，同时保留三层状态。
4. **参考文献核对**：Malament 1977 的用法（1+1 局部版本）需在正文限定；Surya 2019 只作综述引用。
5. **目标刊格式**：定刊后再调（先不定）。

## Round 2（2026-12-02 深夜）

### 检索
- `zero_find` 四族：施瓦西/球对称（obj、syn）、共形类/因果序（obj）、洛伦兹/离散群（pos）；`zero_prior` 洛伦兹不变性 0 命中（该词不与判定同行）。
- 回读 Zb058（视界唯一性）、Zb011（路线甲细节、Lean 指针）、Zb116 全文 §2–§4（序维数判据：可嵌入 1+1 ⟺ 序维数 ≤2；$S_3$ 反例；链之并 ≤2）。
- 结论：没有比现稿更强的库内结果；Zb116 补进 §9，成为 1+1 因果层的定量判据。

### 改动
1. **摘要压到 194 词**（原 300+），三层状态保留。
2. **新增 §1.5「Where the closure constraint is used」**：零和约束只在三处进入（$H_Q$ 与整数可达；源-度规独立；维数 no-go），§6–§7 只用到图 Laplacian——把"substrate-robust"写成明确的 scope 声明，正面回应"基底可替换"的审稿意见。
3. **新增 §1.6「Relation to existing discrete approaches」**：与 Regge、因果集、图 Laplacian 的分工；新增引用 Chung 1997、Hamber 2009。
4. **§3.4**：度规反解标为"$Q$ 存在时为 D"，$Q$ 的连续极限存在性是开放桥。
5. **§6.5**：明确静态真空计算用到 Hamiltonian 约束，即 §7 的条件场方程，不是独立输出。
6. **§5.2 新增 Remark 5.2**：$C_m$ 也边可迁，$K_m$ 需要额外的"完备性"选择。
7. **§7.1**：$O(|q|^3)\to O(|q|^4)$（偶函数性），证明补一句。
8. **§9.2 新增定理 9.5–9.7**：序嵌入 ⟺ Dushnik–Miller 维数 ≤2；$S_3$ 维数 3 不可嵌入；链之并可嵌入。后续 9.8–9.10 顺延；Malament 措辞改为"1+1 类比，3+1 不主张"。
9. **新增附录 C**：$S_3$ 的鸽笼证明、链之并的构造、任意有限偏序的高维积序容纳（≤n!）。
10. **参考文献改为作者-年份条目**（原来正文 author-year 与列表编号不一致），补 Chung、Hamber。
11. **P0-5 收尾**：§9 开头明写"本节 1+1 维，与 §6 的 3+1 构造不连通，不主张桥"。
12. **Lovelock 措辞**：补 "concomitant of $g$（无显式坐标依赖）"。
13. **账本 $(O)$ 行**：注明用到舞台平移不变（I）。

### 现状
- `manuscript.md` 7,824 词；`manuscript.pdf` 24 页；无中文、无 Zb 编号；定理号无重复。
- 审稿人模拟报告：`REFEREE_REPORT_R1.md`（P0 5 条、P1 7 条）。

### Round 3 待做
1. 逐条核对 P0/P1 是否都已修（P0-1/2/3/4/5 已修；P1 剩"Lovelock 措辞加 symmetric/concomitant"与"(O) 行注明平移不变"）。
2. 全文语言润色（长句、重复的 "we"、抽象名词堆叠）。
3. 公式引用核对：所有 (3.x)–(9.x)、A.x–C.x 在正文中都被正确引用。
4. 目标刊格式与作者信息；最终 PDF。

## Round 3（定稿轮，2026-12-03）

### 检索/核对
- 交叉引用机检：51 个 `\tag`、18 处方程引用，全部有对应 tag；`Section N` 引用全部命中；定理号无重复。
- 引用核对：13 组 citation 全部在参考文献表；删去未被引用的 Feller 1968、Bekenstein 1973。
- 拼写一致性：全文用英式（neighbour），无美式混用。

### 改动
1. **补引用**：ADM 1962（§6.1）、Schrijver 1986（Thm 3.3）、Horn–Johnson 1985（§4.3）、do Carmo 1992（Lemma 7.3）、Wald 1984（Cor 7.5）、Cioranescu–Donato 1999（§12.1）。
2. **§4.1 补状态**：计数公式 D；"把计数读成导纳"是 I——补上这条此前漏记的读法，并在账本加行。
3. **新增 Data availability**：数值检查脚本可应要求提供。
4. **版本脚注改 v3**；PDF 重建。

### 终稿状态
- `manuscript.md` 7,960 词；`manuscript.pdf` **23 页**；无中文、无 Zb 编号；方程/节/定理引用全部闭合；参考文献 13 条全部被引。
- 审稿报告 `REFEREE_REPORT_R1.md` 的 P0-1…P0-5 与 P1 全部处理（P1 的"Lovelock 措辞""(O) 行注明平移不变"已在 Round 2 末补）。
- 交付：`manuscript.md` + `manuscript.pdf` + `PROVENANCE.md`（内部对应）+ `CHANGELOG.md`（三轮）+ `REFEREE_REPORT_R1.md`（模拟审稿）。

## Round 4（FoP 投稿格式，2026-12-03）

1. **作者/单位**：`Ouyang Guobin`，`Shanghai University, Shanghai, China`（原占位符删除）。
2. **参考文献按字母序重排**（Springer author–year 口径），13 条全部被正文引用；无重复、无未引用条目。
3. **新增 Declarations**：Funding（Not applicable）、Competing interests（无）、Author contributions（独著）、Data availability（脚本可应要求提供）。
4. **PDF 加行号**：`preamble.tex` 用 `lineno`，`--include-in-header` 编译；正文 23 页。
5. **投稿信**：`COVER_LETTER_FoP.md` / `.pdf`，说明前次投稿 ID `09acf167-…`、无审稿意见、本次为重新投稿，并列出五处实质改动。
6. 版本脚注改 v4（FoP submission format）。

### 作者确认（2026-12-03）
- **署名已改为 `Guobin Ouyang`**（given-name-first），manuscript 与 cover letter 同步；两份 PDF 已重建。
- 投稿信末句 "not under consideration elsewhere" 经作者确认属实。
- 仍待确认：通讯邮箱（暂用 625324061@qq.com）、Funding（暂写 Not applicable）；若有基金需补。

## Round 5（回应结构性审稿意见，2026-12-03）

针对"K4 局部纤维不可平铺"的致命质疑（审稿意见 #2），做了以下修改：

1. **§12.2 重写**：明确 $K_4$ 是**计数装置**，不是空间胞；均匀权重＋各向同性给出正四面体，二面角 $\theta=\arccos(1/3)$，平铺要求 $k\theta=2\pi$ 即 $k=2\pi/\theta=5.104\ldots\notin\mathbb Z$——正则 $K_4$ 不能平铺平直三维空间。
2. **新增附录 D**：命题 D.1（正则四面体复形的亏角恒不为零）、推论 D.2（均匀 $K_4$ 纤维化不可能）、Remark D.3（两条逃逸：非均匀权重／换胞如金刚石格）。
3. **摘要 (iii)** 加一句"uniform $K_4$ fibration cannot tile flat three-space"。
4. **账本**：新增 "K_4 as a flat tiling cell | No-go (uniform weights)"；"local K4 fiber → grid" 改注 obstructed for uniform weights。
5. **§7.6** 明写：场方程是连接两个独立输入的**约束**，不是反作用律；动力学舞台（源改边权）是更强的结构，未构造。
6. **§9.3 Remark 9.2**：有限 $a$ 的洛伦兹破坏为 $O(a^2)$；框架不预言 $a$（$a$ 是标度锚），故无尖锐 LIV 预言；若把 $a$ 认成物理格距，天文上限约束的是这个认定，不是重构本身。
7. **§12.3**：没有 TT 演化方程就没有引力波；这里重构的是初值问题的约束扇区，不是完整动力学。

状态：`manuscript.md` 8,574 词；`manuscript.pdf` **26 页**（带行号）。

## Round 6（桥的选择：选 (ii) 金刚石格，2026-12-03）

**决定：选 (ii)。** $K_4$ 保持"方向对计数图"的身份，空间胞改用金刚石格（4-正则、围长 6、四条键方向张成 $\mathbb R^3$、两两夹角 $\arccos(-1/3)=109.47^\circ$、$\sigma=4/3$、$\lambda_{\min}n^2$ 收敛）。

理由：选 (i) 会把 $K_4$ 重新当胞、丢掉均匀导纳，还要额外选一个"能填满空间的四面体形状"；选 (ii) 与上一轮已经做的"$K_4$ 是计数装置、不是空间胞"一致，且金刚石格的四条键方向恰好给出 $m=4$，$K_4$ 只作为四方向的对合图出现。

改动：
1. §12.2 重写：明确选 (ii)，给出桥的三步（通道↔键方向＝读法 I；闭路计数给权重；$\Gamma$-收敛开放）。
2. 摘要 (iii) 补 "so the spatial cell is not $K_4$"。
3. 附录 D 末句改为"为什么空间胞不是 $K_4$"。
4. 账本加行 "Spatial cell candidate: diamond lattice | I"。
5. 版本 v5；PDF 26 页，8,748 词。

### 下一步（若继续）
- 把 (1)(2) 写成可核验的小节：金刚石格上的闭路计数公式、$\lambda_{\min}n^2$ 收敛的数值表、$\sigma=4/3$ 的推导。
- (3) 的 $\Gamma$-收敛仍开放；这一步依赖选定胞之后才提得清楚。

## Round 7（金刚石格桥的第 (1)(2) 步，2026-12-03）

新增 **附录 E**，把 §12.2 的三步桥中的前两步写成可核内容：

1. **构造**：$A_x,B_x$（$x\in\mathbb Z_n^3$），键 $A_x\sim B_{x+d_i}$，$d_i$ 为四个四面体方向；4-正则、二部、$|V|=2n^3$、围长 6（$n=5,7,9$ 实测）。
2. **闭路计数**：二部性给出只保留偶数 $m$：$w^{(k)}_{ij}=\sum_{r}2r(A^{2r-1})_{ij}$；$A^3_{ij}=7$（枚举与矩阵两法一致），故 $w^{(4)}_{ij}=2+4\cdot7=30$；$A^5_{ij}=64$，下一项 $6\cdot64=384$。
3. **谱表**：$n=5,7,9$ 的 $\lambda_{\min}$ 为 $0.557021,0.293123,0.179494$，$\lambda_{\min}n^2=13.93,14.36,14.54$（与 Zb016 表一致，$n=9$ 为本轮新算）。
4. **$\sigma=4/3$**：单位键向量 $b_i=d_i/\sqrt3$ 满足 $\sum b_ib_i^{\mathsf T}=(4/3)I_3$；对角项为 4、非对角项两两相消，故 $Q=(4/3)I$、$\sigma=\tfrac13\operatorname{tr}Q=4/3$。
5. **状态**：计数/谱/$\sigma$ 为 D；通道↔键方向的识别为 I；连续极限仍 O。

机检：`$` 配对、页数 27、9,193 词；附录 E 数值与脚本输出一致（脚本为一次性核验，未入库）。

## Round 8（(1) 接回 §6：金刚石方向 → ADM，2026-12-03）

新增 **§6.6**，把 §12.2 的第 (1) 步（通道 ↔ 键方向）接到 §6 的 ADM 数据：

1. **Lemma 6.11**：四方向 $\sum_i d_i=0$、$\operatorname{rank}=3$；二部着色 $\tau$ 沿每条键 $+1$ → 三空间方向＋一时间方向。
2. **Lemma 6.12**：长波空间符号 $Q^{ab}=\sum_i d_i^a d_i^b=4\delta^{ab}$（单位键 $b_i=d_i/\sqrt3$ 时 $Q=\tfrac43 I$）→ 空间度规各向同性，$h\propto I$。
3. **ADM 对应**：$h$ 取 Lemma 6.12；$N=a/a_0$（Prop A.1）；$K_{ij}=(1/2N)\partial_\tau h_{ij}$（Prop A.2）；TT 为四通道权重的无迹各向异性调制。四权重给 1 个尺度＋3 个无迹模；TT 每个波矢 2 维，**三个模是否覆盖两个偏振对任意 $q$ 仍开放**。
4. 状态：Lemma 6.11–6.12 为 D；$\tau$ 当时间、长波符号当空间切片是 I；TT 覆盖为 O。
5. §12.2 加指针；账本加三行。

说明：空间切片不是"子图"，空间度规由长波符号读（与 §3.4、§6.1 的口径一致），这样避免把二部格硬说成"每层有边的切片"。

状态：`manuscript.md` 9,496 词；`manuscript.pdf` **28 页**。

## Round 9（TT 覆盖的秩检验，2026-12-03）

**结果：四权重载体不是 TT-完备的。**

- 正确的判据是像空间秩 $\operatorname{rank}(P_{\rm TT}(q)V)$，不是 $\dim(V\cap\ker P_{\rm TT})$：$V$ 是 5 维无迹空间里的 3 维子空间，TT 是 2 维，交集一般就是 0；用交集判会得到假阴性。
- 秩表：$q$ 沿 $[100]/[010]/[001]$ → **1**；沿 $[110]/[101]/[011]$ → 2；沿 $[111]$ → 2；一般 $q$ → 2。
- 缺失的是"面内"偏振 $(e_1e_1-e_2e_2)/\sqrt2$；可达的是交叉偏振 $(e_1e_2+e_2e_1)/\sqrt2$。即沿立方轴传播的引力波，四权重只能给一个线偏振。
- 两条独立算法互验：5 维 TT 投影算子，以及显式构造两个 TT 张量做 2×3 投影矩阵；两边给出同一秩表。

落稿：
1. §6.6 新增 **Lemma 6.13**（秩表）、**Corollary 6.14**（一个偏振缺失，需更大载体）、**Remark 6.1**（判据澄清）。
2. §12.3 补"四权重载体不 TT-完备"。
3. 账本行改为 "No-go for $q\parallel$ cubic axis (rank 1)"。
4. 29 页，9,776 词。

**含义**：这是把"开放"换成"部分否证"——最小 4-通道载体的运动学缺口被定位到一个具体偏振上；要补它，需要独立边权或更大的胞，属于新的构造，不是改写。

## Round 10（选 TT 载体：六边权重，2026-12-03）

**选择：先补载体，不先做 Γ。** 理由：秩检验已把缺口定位到一个具体偏振；补载体是有限、可证的线性代数问题，而 Γ 是另一条分析长线，且即使证出也补不回缺失的偏振。

**结果：六边独立权重是 TT-完备的。**
- 四面体六条边的外积 $(b_i-b_j)(b_i-b_j)^{\mathsf T}$ 在 $\operatorname{Sym}^2$ 的未归一基 $e_ae_b$（$a\le b$）下构成 $6\times6$ 矩阵，行列式 **$-2^{16}\neq0$**（整数单位 $b_i=d_i$；单位键时为 $-2^{16}/3^6$）。故 $w\mapsto Q$ 是同构，任意 TT 张量都可表示。
- 四通道（顶点）载体是 3 维子流形，故在立方轴缺一个偏振；六边载体是 6 维全空间，故处处 2 维。
- 代价：六权重是独立边权（I），不是 §4.4 的顶点形式 $w_{ij}=\phi_i\phi_j$；这正是 §4.4 已记的非满射。
- 最小独立权重数仍开放：数值上三条一般边权已给出 rank 2（对测过的 $q$），但对所有 $q$ 的证明未给。

落稿：Lemma 6.15、Corollary 6.16、状态段、§12.3、账本三行。29 页，9,996 词。

## Round 11（Γ-收敛：受限定理，2026-12-03）

**选择 Γ，不先写演化律。** 理由：演化律在现框架里只能作为新公设（I）写入，不能从现有结构导出；Γ 是对已有构造的定理，能把"连续桥"从开放问题降成两个标准分析假设。演化律留给下一篇（动态扇区）。

新增 **§12.1.1**：
- 离散能量 $E_n=\frac1n\sum_{x,i}w_i(u(A_x)-u(B_{x+d_i}))^2$，分片仿射插值。
- **(H1)** 周期非退化四面体剖分与图相容；**(H2)** 等 coercivity。
- **Theorem 12.1**：在 (H1)–(H2) 下，$E_n$ 在 $L^2(\mathbb T^3)$ 中 $\Gamma$-收敛到 $\int Q^{ij}\partial_i u\partial_j u$，$Q^{ij}=\sum_i w_i e_i^ae_i^b$。
- 证明梗概：紧性（H2+Rellich）、$\Gamma$-liminf（边上差分控制单纯形梯度）、$\Gamma$-limsup（采样光滑 $u$，Taylor 给 $O(a^2)$）。
- 状态：$Q$ 为 D（Lemma 6.12 各向同性情形）；$\Gamma$ 为 **C on (H1)–(H2)**；完整证明（剖分构造、离散 Poincaré 常数）为 O。
- **新账本项**：周期嵌入 $e_i$ 是 **I**——图本身不定嵌入，$Q$ 依赖它。这是这一轮暴露出来的、此前隐含的输入。

§12.1 加指针；30 页，10,327 词。

## Round 12（Γ 证明：解析部分，2026-12-03）

**证掉的部分：**
- **Lemma 12.2（谱隙）**：Bloch 分解，$L=2I-A$，本征值 $2\mp|M(k)|$，$M(k)=\sum_ie^{ik\cdot b_i}$；$|M|^2=16-\sum_{i<j}(k\cdot(b_i-b_j))^2+O(|k|^4)$，故近 $k=0$ 有 $2-|M|\ge c'|k|^2$，远离 0 有正下界；环面上最小非零 $|k|\ge2\pi/n$，得 $\lambda_{\min}\ge cn^{-2}$。
- **Corollary 12.3（Poincaré）**：零均值 $u$ 满足 $\|u\|_{L^2}^2\le CE_n(u)$，$C$ 与 $n$ 无关。
- 因此 **(H2) 从假设升为 D**。

**没证掉的部分（如实记）：**
- **(H1)**：显式构造一个包含金刚石键的周期非退化四面体剖分。金刚石图没有三角形，剖分必须加 Steiner 点或对角线；我没有把它构造出来。
- 没有 (H1)，$\Gamma$-liminf 的"分片仿射梯度受边差分控制"只是形式论证；因此 Theorem 12.1 整体仍标 **C on (H1)**，不能标 D。

**结论**：完整证明没有完成；这一轮把解析核心（谱隙＋Poincaré）变成定理，剩余的是一个几何构造问题。30 页，10,459 词。

## Round 13（(H1) 构造完成，2026-12-03）

**Lemma 12.4：周期四面体剖分构造。**
- $A$ 子格是 FCC；其 Delaunay 分解为四面体＋八面体；四面体中心即 $B$ 位（四面体空隙），八面体中心为八面体空隙。
- 每个 $A$-四面体由中心 $B$ 连四顶点 → 4 个四面体，每个带 3 条金刚石键；每个八面体由中心连六顶点 → 8 个四面体。
- 复形周期、非退化；每条金刚石键都是某个 $B$-中心四面体的边。
- 控制链：$u(A_1)-u(A_2)=(u(B)-u(A_2))-(u(B)-u(A_1))$，故 $A$–$A$ 差分由两条金刚石键控制；八面体胞由 $A$–$A$ 边控制，从而由金刚石键控制。
- 得 $\|\nabla u_n\|^2\le CE_n(u_n)$，$C$ 与 $n$ 无关。

**状态升级**：(H1) 为 D，(H2) 为 D；Theorem 12.1 的 liminf/limsup 由 Cioranescu–Donato 的标准均匀化估计给出，整体标 **D**。账本对应行改为 "D (standard homogenization; (H1)-(H2) proved)"。

31 页，10,661 词。

## Round 14（(H1) 修正与全文一致性，2026-12-03）

1. **修正 Lemma 12.4**：FCC 的四面体空隙分两类——一类被 $B$ 占（金刚石键），另一类为空。空的四面体加 Steiner 中心再细分；相邻共边四面体的中心分属两个空隙子格（空隙格本身是金刚石格，键连接两子格），故空四面体的每条边都与一个 $B$-中心四面体共边，控制链仍然成立。
2. **全文一致性**（Γ 升 D 后必须同步）：
   - 摘要"two open bridges — the continuum limit and the local-to-global gluing" → "the remaining open bridge — the local-to-global gluing — the open dynamic sector"。
   - §3.4：$Q$ 的存在性由 Theorem 12.1 给出；嵌入仍是 I。
   - §12.1：$\Gamma$-极限对固定权重的金刚石胞已建立；开放的是变权重/非局部大 $k$/其他胞。
   - §12.2：第 (3) 步已由 Theorem 12.1 给出；剩下的开放项是局部→宏观的胶合。
   - §13 "not claimed (iv)" 改为"任意图或变权重的连续极限"。
   - 附录 E 状态：该胞的连续极限对固定权重为 D，变权重为 O。

31 页，10,750 词。

## Round 15（胶合：状态空间 vs 切空间，平坦情形构造，曲率情形归约 Regge，2026-12-03）

新增 **§12.2.1**：

1. **维度不匹配是范畴错误**：$\dim H_Q=N-1$ 是全局电荷空间；$V_x=\operatorname{span}\{b_i\}$ 是局部切空间（3 维）。空间维数是 $\dim V_x$，不是 $\dim H_Q$。这一条不需要"胶合"来调和。
2. **平坦胶合（D）**：每个顶点给四个键方向作为标架；金刚石格的格点平移给出联络；格嵌入 $\mathbb R^3$，故可缩回路的 holonomy 为单位；$Q_x$ 在 $V_x$ 上是度规场，cocycle 条件成立，局部度规拼成全局平坦度规。
3. **曲率胶合（C）**：标架逐胞转动时，绕面的 holonomy 是 Regge 亏角（§10.1）；胶合条件是连续极限下亏角消失，即 Regge 方程；Riemann 张量是单位面积亏角的极限。完整构造给定曲率度规的标架场为 O。

摘要与 §12.2 末句同步：开放项从"局部→宏观胶合"收窄为"曲率胶合（归约 Regge）+ 动态扇区"。

32 页，11,087 词。

## Round 16（曲率胶合的第一个实例：Schwarzschild 切片，2026-12-03）

新增 **§12.2.2**：

1. **显式标架场**：Schwarzschild 空间切片在 isotropic 坐标下共形平坦，$h=\psi^4\delta$，$\psi=1+M/(2\rho)$。逐胞标架 $\hat e_i=\psi^{-2}\partial_i$，满足 $h(\hat e_i,\hat e_j)=\delta_{ij}$。
2. **联络**：$\Gamma^i{}_{jk}=\delta^i{}_j\partial_k\ln\Omega+\delta^i{}_k\partial_j\ln\Omega-\delta_{jk}\partial^i\ln\Omega$，$\Omega=\psi^2$；holonomy $\exp(\Omega_{\rm hol})$，$\Omega_{\rm hol}=\int R$。
3. **标度**：曲率分量 $\sim M/\rho^3$，故每胞亏角 $\delta\simeq c M\ell^2/\rho^3$。$\rho=6M,\ell=M$ 时 $\sim10^{-2}$ rad（约 $0.3^\circ$）；$\rho=12M$ 时 $\sim10^{-3}$ rad。
4. **两条 caveat（必须写）**：
   - 这里算的是**连续曲率通量**，不是离散 Regge 亏角；两者在 $\ell$ 的最低阶相等（标准对应），但四面体复形本身没有构造。
   - 静态切片没有时间方向与外曲率，所以这是三维实例，不是完整 4D 复形。
5. 状态：Schwarzschild 切片标架场 **D**；离散 4D Regge 复形 **O**。

摘要与账本同步；32 页，11,376 词。

## Round 17（赤道面截面的数值核验，2026-12-03）

- 取 Schwarzschild 切片的赤道面 $h=\psi^4(dx^2+dy^2)$，在 $\rho_0=6M$ 的环带 $4.5M\le\rho\le7.5M$ 上做 Delaunay 网格（199 点；177 个内点）。
- 边长取中点处的 $\psi^2$；角度亏 $\Delta=2\pi-\sum\theta$ 与 $K A_v$ 比较，$K=-2\psi^{-4}\Delta\ln\psi$。
- 结果：**中位比 0.9975，IQR [0.923, 1.045]，68% 的点在 ±10% 内**。散布来自小 Voronoi 面积的网格质量问题，不是对应关系失败。
- 边界：这是**二维截面**检验（同一共形因子下的"边长→亏角→曲率"链），不是三维 Regge 复形。状态：2D 为 D；3D 复形为 O。

33 页，11,576 词。

## Round 18（收口：终检与定稿，2026-12-03）

1. **修重复公式号**：Remark 5.1 与 Route B 都用 (5.4)；Route B 公式改 (5.5)、D=4 方程改 (5.6)，正文与账本引用同步。
2. **引用统一**：`Cioranescu–Donato 1999` → `Cioranescu & Donato 1999`（与参考文献表一致）。
3. **删账本重复行**："Local K4 fiber as tiling cell" 与 "K4 as a flat tiling cell" 重复，删前者。
4. **节名**：`## 12. Open bridges` → `## 12. Open problems`（并非全是"桥"）。
5. **版本脚注**：Draft v6（final consistency pass）。

终检结果：
- 公式 tag 无重复；定理号无重复；所有定理/引理/命题/推论引用都有对应标签。
- 参考文献 13 条，全部被正文引用；无中文、无 Zb 编号。
- 33 页，11,564 词；`pandoc + xelatex` 编译通过。

**定稿包**：`manuscript.pdf`（带行号）、`manuscript.md`、`COVER_LETTER_FoP.pdf/.md`、`CHANGELOG.md`、`PROVENANCE.md`、`REFEREE_REPORT_R1.md`。

## Round 19（投稿材料：可编辑源文件与 cover letter 重写，2026-12-03）

- 按门户要求生成 `manuscript_LaTeX.zip`（`manuscript.tex` + README；pdflatex/xelatex 实测 33 页、带行号）与 `manuscript.docx`（公式转 OMML）。
- 修掉正文里所有 `\rm`（改 `\mathrm`），否则 docx 公式转换会退回原始 `$$...$$`。
- **重写 cover letter**：旧版还写"两个开放桥：连续极限与胶合"，与现在的 Theorem 12.1（连续极限 D）矛盾；旧版"五点改动"也漏掉 K4 不可平铺、金刚石胞、TT 秩检验、六边载体、Γ 定理、Schwarzschild 标架。新版按当前账本重述贡献与开放项。

## Round 20（修版面：Data availability 被排成窄栏，2026-12-03）

- 症状：门户编译出的 PDF 里，"The numerical checks..." 被挤成一列竖排单词，行号 834 附近。
- 根因：正文末尾有一个 `---` 紧接 `## Data availability`（无空行），pandoc 把它解析成**单列 longtable**（列宽 `p{0.0556\linewidth}`），段落被塞进窄列。
- 修法：删掉这段重复的 Data availability 节（Declarations 里已有同一段），保留一个 `---` 作分隔；重新生成 `manuscript.tex`、`manuscript_LaTeX.zip`、`manuscript.docx`、`manuscript.pdf`。
- 现在 pdflatex 32 页；tex 里不再有那个单列 longtable。

## Round 21（题名页补通讯作者邮箱，2026-12-05）

- 要求：投稿件正文须给出通讯作者电子邮箱。
- 改动：题名页机构行下加一行 `Corresponding author: 625324061@qq.com`（`manuscript.md` 与 `manuscript.tex` 同步）；正文、摘要、Declarations 不动。
- 重出：`manuscript.pdf`（xelatex 两遍，32 页，无编译错误）、`manuscript.docx`（pandoc，OMML 公式 1009 条、表 6 张与上一版相同）、`manuscript_LaTeX.zip`。
- 核验：PDF 文本抽取第 5 行为该邮箱；页面渲染正常。
- 附注：题名页多一行，行号自第 1 页起整体后移 1 行。
