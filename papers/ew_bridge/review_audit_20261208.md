# 对《From the electroweak scale to the lepton–proton bridge》评审意见的核对与修订

日期：2026-12-08　对象：`papers/ew_bridge/`（`ew_bridge.md` / `.tex` / `.pdf`）

## 结论

1. 评审点出的五件事里，**两件成立**（公式号断档与相位约定不统一），**两件不成立或不对**（$\bar 5$ 的态数与 $e_R$——当前稿与 PDF 都已是五个态；$m_e/m_p$ 的偏差——方向对但值错），**一件被低估**（公式号不是缺一两个号，而是整个 PDF 的编号与正文引用对不上）。它另说"核心数值均算对"，这一句不成立。
2. 评审说"核心数值均算对"**不对**：轻子三行用的是 $A^2=313.8566$，而同表质子行用的是 $313.856$——一张表混了两个质量单元，差值 $2.1\times10^{-6}$，正好和他们宣称的 $10^{-6}$ 精度同量级。
3. 评审**漏掉**了一个量级更重的错误：式 (4.3a) 的 GUT 归一化写反（$\sqrt{5/3}$ 应为 $\sqrt{3/5}$），与他们自己的式 (4.6) 自相矛盾。

## 一、逐条核对

| # | 评审条目 | 判定 | 依据（复算） |
|:--|:--|:--|:--|
| 1 | §4.1 把 $\bar{\mathbf 5}$ 写成 6 个态、含 $e_R$、$Y(d^c)=-1/3$ | **不成立（当前稿）** | `.md` §4.1、`.tex` §4.1、PDF p.4 三处一致：五个态＝$d^c$(3)＋$L$(2)，明写 $e_R$ 在 $\mathbf{10}$ 里不包含；$Y(d^c)=+1/3$，$\operatorname{tr}Y=3(1/3)+2(-1/2)=0$。`papers/` 全目录 grep `three colour antitriplets` 0 命中。矩阵验算：$\operatorname{tr}T_3^2=0.5$、$\operatorname{tr}Q^2=4/3$、比值 $3/8$，与正文一致。 |
| 2 | $m_e/m_p$ 的偏差算错（评审给 $-1.3\times10^{-5}$，真实应为 $\delta_e-\delta_p\approx-6.4\times10^{-6}$） | **方向对，数不对** | 该比值 $=M_e^2/[3(1-\sqrt5\theta_\kappa^2)]$，与 $A^2$ 无关，可精确算：$5.4461252\times10^{-4}$ vs $5.4461702\times10^{-4}$，即 $-8.3\times10^{-6}$。评审的减法方法对，但代入的是旧表的偏差；修订前的表写 $-5.7\times10^{-6}$（由表内四舍五入后的 $5.44614$ 反算），也不是 $8.3$。 |
| 3 | §4.2 从 (4.7) 跳到 (4.9)，漏 (4.8) | **成立，且比这更严重** | 真正的问题是 `.tex` 用 `\begin{equation}` 自动编号：PDF 印的是 (1)…(27)，正文却按节号引用。实测旧编译的 `aux`：`eq:2.2`→(4)、`eq:4.8`→(25)。读者按正文找公式一个也找不到。已改：有号公式用 `\tag`、无号显示改 `equation*`；`4.10a/b`→`4.9a/b` 消除缺口。 |
| 4 | (2.2) 与 (3.1) 相位写法不统一 | **成立（部分）** | (2.2) 写 $\theta_0=2/9$，(3.1) 写 $2\pi/3+2/9$。集合相同（$k$ 遍历三个值），但**指派对调**：$\theta_0=2/9$ 时 $k=0$ 是 $\tau$，后者 $k=0$ 是 $e$——同一符号指两个对象。已统一为 $2\pi/3+2/9$ 并在 (2.2) 注明 $k=0$ 给电子。 |
| 5 | "核心数值均算对"（$A^2$、$\theta_\kappa$、$q_{\rm slot}$、$m_p$、$\mathfrak g_p$、单圈四个数） | **部分不成立** | 反解旧表轻子行：由 $m_\mu=105.658528$ 得 $A^2=313.85660$，由 $m_\tau=1776.9701$ 得 $313.85660$（即 $v=246.2205$ GeV），而正文与 $m_p$ 行用 $313.856$（$v=246.220$）。同一张表两个 $A^2$，差 $2.1\times10^{-6}$。列出的其他数（$\theta_\kappa=0.0395772$、$q_{\rm slot}=1.099271$、$\mathfrak g_p=5.585676$、$\alpha_U^{-1}=42.3929$、$\alpha_1^{-1}=59.0005$、$\alpha_2^{-1}=29.5659$、$\sin^2\theta_W=0.231164$、$\alpha_s=0.071$）复算无误。 |

## 二、评审漏掉的（按严重度）

1. **式 (4.3a) 归一化写反。** 原文 $Y_{\rm GUT}=\sqrt{5/3}\,Y$；正确是 $\sqrt{3/5}\,Y$。验算：$\operatorname{tr}Y^2=5/6$，$(3/5)\operatorname{tr}Y^2=1/2=\operatorname{tr}T_3^2$ ✓，$(5/3)\operatorname{tr}Y^2=1.389$ ✗。并且与他们自己的 (4.6)（$\alpha_{\rm em}^{-1}=\tfrac53\alpha_1^{-1}+\alpha_2^{-1}$，等价 $g_1=\sqrt{5/3}g'$）自相矛盾——两个写法只能有一个对。已改为 $\sqrt{3/5}$。
2. **公式编号全体错位**（见上表 #3）。
3. **表格没有 caption、没有表号**，而正文三处引用 "Table 1"；且三张表溢出栏宽压进邻栏（原 PDF 已如此：§2.2 两张超 131/65 pt，§4.4 超 110 pt，§5.2 超 95 pt）。已加 caption（表号设为阿拉伯数字，正好对上正文的 "Table 1"），并把文本列改 `p{}`、宽表用 `\resizebox`；现在 **0 overfull**。
4. **Markdown 的强调星号漏进 tex** 两处（"(ii) \*The condensation scale…\*"、"\*as measured at $M_Z$\*"），PDF 上可见字面星号。已改 `\emph`。
5. **§6 开头写 "Five things"，下面实有六节。** 已改为不写数目的表述，避免以后再加节时再错。

## 三、已做的修改

数字（全部以 $A^2=313.856$ MeV、$\theta_\kappa=0.0395772$、$\theta_0=2\pi/3+2/9$ 重算，md / tex / pdf 三处同步）：

| 量 | 改前 | 改后 | 相对偏差 |
|:--|--:|--:|--:|
| $m_e$ | 0.510995 / $-8.4\times10^{-6}$ | 0.510994 | $-1.0\times10^{-5}$ |
| $m_\mu$ | 105.658528 / $+1.4\times10^{-6}$ | 105.658327 | $-4.6\times10^{-7}$ |
| $m_\tau$ | 1776.9701 / $+6.2\times10^{-5}$ | 1776.9667 | $+6.0\times10^{-5}$ |
| $m_e/m_p$ | $5.44614\times10^{-4}$ / $-5.7\times10^{-6}$ | $5.44613\times10^{-4}$ | $-8.3\times10^{-6}$ |

$m_p$、$\mathfrak g_p$、两个核锚点不变（原本就按 $A^2=313.856$ 算）。

文字与结构：

- (2.2)/(3.1) 相位约定统一；$k$ 的指派写明。
- (4.3a) 归一化 $\sqrt{5/3}\to\sqrt{3/5}$。
- (2.1)、(2.2)、(3.1)、(4.8) 的附带条件移入正文，使公式号能落回同一条线上。
- §5.3：$\mu$ 的符合改成 $4.6\times10^{-7}$；"$m_\mu$ 偏高"改为"$m_\mu$ 偏低"（符号确实变了，不能照旧写）；自能一段改写为"$\alpha/\pi$ 比残差大三个量级，要到 $10^{-6}$ 需 $m_e/m_p$ 量级的压低；只记量级，不主张机制"。
- §5.2：加"八行里七行独立，第六行是前两行的比值（也正是去掉 $A^2$ 的组合）"；$B/A$ 峰标注 $^{62}$Ni（$1q$ 早已标 $^2$H）。
- §1：输入清单由 3 改为 4——$v$（锚）、$\Lambda=3$（结构输入，同时定色数与零和计数）、$SU(5)$ 嵌入（I）、跑动所用的粒子内容（C）；并加一句表内四个固定系数的来历指向 §5.1、§6.7。
- §5.1 新增"**The coefficients of the proton sector**"一段：由 $\Lambda=3$ 与 $k_0=(\sqrt2)^2=2$ 给出 $\Delta\Theta=\Lambda^2-k_0^2=9-4=5$（$\sum_i x_i=0$ 的零和计数），故 $q_{\rm slot}=A^2\sqrt5\theta_\kappa^2$ 的 $\sqrt5$ 与 $m_p=3A^2-3q_{\rm slot}$ 的系数是同一条链；磁矩取领头值 $2\Lambda=6$、系数 $\sqrt{k_0}=\sqrt2$。这样 $3$、$\sqrt2$、$\sqrt5$、$6$ 全部由 $\Lambda$ 与弦长生成。
- §6.7 相应收窄为"不推导 **投影因子** $\cos^2(\pi/12)$ 与 **系数指派**（质量用 $\sqrt5$、磁矩用 $\sqrt2$）"，不再把 $\sqrt5$ 的来历也算作未推导。
- 定理包装（Major 2）按"两边兼顾"处理，见下节。
- 新增 §6.8（不推导强作用标度：舞台"单一能标"是本框架的断言，不是对 $\Lambda_{\rm QCD}$ 与渐近自由的推导）。
- §4.2(b)：补一句"若 $M_X$ 真是统一能标，$SU(5)$ 规范玻色子给出的质子衰变会比现有上限低若干量级"，把"$M_X$ 只是记账工具"的理由说破。评审没提，但这是本框架此前的既有结论（`notes/zb/SM闭合核查_20261128.md` 记 $\tau_p\approx5\times10^{23}$ yr 对 $M_X\approx10^{13}$ GeV），不写会被审稿人拿来打 $SU(5)$ 这一支。
- 排版：8 张表加 caption/表号；公式改 `\tag`；`p{}` 列与缩放消除全部溢出；两处漏出的星号修正。

核验脚本 `papers/ew_bridge/audit_table.py`：**139 项断言全过**。它逐项检查
① 三张表里印出的每个预测值与偏差（容差＝末位半个单位，所以"四舍五入"能过、"抄错/用错 $A^2$"过不了）；
② md 与 tex 的表格数字一致（防两处真理源漂移）；
③ SU(5) 的 $\operatorname{tr}Y$、$\operatorname{tr}T_3^2$、$\operatorname{tr}Q^2$、$3/8$、以及 $Y_{\rm GUT}$ 该用 $\sqrt{3/5}$；
④ 单圈跑动的四个数；
⑤ 公式 tag 的引用闭合与逐节连续。
改动前它报 **20 项失败**（就是上面那批数），改动后 0。

编译：`pdflatex ×2`，8 页，0 overfull、0 undefined。

## 四、定理包装：两边兼顾的做法

判据是"能不能不改前两篇、又让本稿不再用定理格式装初等算术"。查原件：

- `electron_geometry_en.md` **没有任何** Theorem/Proposition/Definition 标签（0 处）；
- `quark_stage.md` 有 42 处，但**质量单元在那里是 `Definition 7.1 (mass unit and slot energy)`**，振幅律是 `Definition 8.1`，$\sqrt2$ 与 $2/9$ 是在 §2 的**正文**里讲的，不是命题。

所以本稿改标签**不是**跟前两篇分家，而是**向 `quark_stage` 靠拢**：

| 本稿改前 | 改后 | 与已发表口径的关系 |
|:--|:--|:--|
| Theorem 2.1 (mass unit) | **Definition 2.1 (mass unit)** | 与 `quark_stage` Definition 7.1 同类同位置 |
| Theorem 3.1 (lepton masses) | 正文粗体小标题（无编号），保留公式 (3.1) 与 $k$ 的说明 | 振幅律本就由 Definition 2.2 定义；去掉重复的"定理"外衣 |
| Proposition 3.3 ($A_\ell(\pi/2)=\sqrt2$) | 正文粗体小标题，保留公式 (3.3) | `quark_stage` §2 也是正文叙述 |
| Proposition 3.4 ($2/9=(2/3)(1/3)$) | 同上，保留公式 (3.4) | 同上 |
| Theorem 4.4 (running, "roughly the right size") | 正文粗体小标题 "The one-loop run" | 定理不能写 "roughly"；且 `quark_stage` 无对应条目 |

改后全篇只剩**一个** Theorem：`Theorem 4.2（3/8 是迹比）`——那一条有真正的群论计算与证明，留作定理是站得住的；其余全是 Definition 或正文。公式编号一个没动（tag 与引用都能对上），已用 `audit_table.py` 的 tag 闭合检查复核。

## 五、仍然开放（我没有替你决定的）

1. **§2.4 "一个舞台、一个能标"的措辞强度**。它是本框架与 QCD 维数嬗变分歧的落点，我按"断言"处理（§6.8），没有替它加强也没有替它让步。
2. **投影因子 $\cos^2(\pi/12)$ 要不要也找来历**。现在 §5.1 把 $3,\sqrt2,\sqrt5,6$ 都从 $\Lambda$ 与弦长推出来了，只剩它和"$\sqrt5$ 给质量 / $\sqrt2$ 给磁矩"这条指派。`quark_stage` §9.5 自己也只把它记为 observed structural assignment。

## 六、第二轮审读的处置（2026-12-08 晚）

### 6.1 三处细节瑕疵

1. **反常抵消的表述** —— 接受。原文"makes the anomaly coefficients of the $\mathbf 5$ vanish"在群论上不成立（$\bar{\mathbf 5}$ 单独的立方反常 $A(\bar5)=-1$）；改写为"只有 $\bar{\mathbf 5}\oplus\mathbf{10}$（$A=+1$）这一代是反常自由"。同时把 (4.3b) 的 $\big|_{\mathbf 5}$ 统一为 $\big|_{\bar{\mathbf 5}}$。
2. **Abstract / §7 口径** —— 接受。Abstract 改"eight measured numbers"为"eight numbers — seven independent measurements together with the derived ratio $m_e/m_p$"；§7 第 3 条改为"runs downward to $\sin^2\theta_W(M_Z)\approx0.23$ — the right direction and the right order of magnitude, with the scale separation fitted (§4.2)"，不再把拟合值写到 6 位小数与实验值并列。
3. **§7(i) 证伪窗口** —— 接受，并改用了更严的那个数。原文用电子 $10^{-5}$ 得 $\pm0.008$；现在给出 $\delta A^2/A^2=-\delta N/N$，用 §5.2 里最紧的 μ（$4.6\times10^{-7}$）给出 $|\delta N_{\rm cell}|\lesssim4\times10^{-4}$，并补一句：这个窗口远细于任何独立模式计数能达到的精度，所以真正能证伪的是计数的**形式**，不是它的数值。

### 6.2 两个概念攻击点

4. **$\Delta\Theta=\Lambda^2-k_0^2=5$ 的启发式** —— 接受，删掉。查了一遍：$2^2+1=5$ 与 $\Lambda^2-k_0^2=9-4=5$ 的相等**只是数值巧合**，两条路径之间没有等价性，所以"零和计数"那段确实是把 $\sqrt5$ 反推成故事。现在 §5.1 只保留可核的算术（$\sqrt{\Lambda^2-k_0^2}$、$2\Lambda$、$\sqrt{k_0}$），并明写"fixes their arithmetic, not their origin"；"为什么质量取差、磁矩取 $k_0$"移进 §6.7 记为结构指派。
5. **核锚点的 1 与 8** —— 接受，两头都补。§5.2 补来源（氘核：一个未成对同位旋槽 ⟹ 每核子 $1q_{\rm slot}$；峰值：$16/2=8$，$16$ 是元胞模式数，§2.2），并明写这两行只到百分级、比上面 $10^{-6}$ 的匹配差四个量级；新增 §6.9 声明不预测整条 $B/A$ 曲线。

### 6.3 自查另发现一处同类问题

PDF 原先的 subsection 是 **A / B / C**（revtex 默认字母），而正文全篇写的是 §2.2、§4.2、§6.7 —— 也就是说**所有节内引用在印刷版里都落空**，和之前公式号错位是同一类病。已把 `\thesection`／`\thesubsection` 改成阿拉伯十进制，现在标题印作 "4.2. The running"、"6.7. It does not derive…"，与正文引用逐一对应。这是排版改动，不动内容。

## 七、复跑

```bash
cd /Users/oygb/Downloads/Zero/papers/ew_bridge
python3 audit_table.py          # 139 项；0 失败
pdflatex ew_bridge.tex && pdflatex ew_bridge.tex
```

## 八、中文版与 Zenodo 发布（2026-12-08 晚）

**中文版**：`ew_bridge_zh.md` → `md2tex_zh.py` → `ew_bridge_zh.tex` → `xelatex`（ctex + fandol），13 页，0 overfull、0 缺字形。转换器相对 `quark_stage_zh` 的三处改动：① 表格单元里的数学不再被剥反斜杠；② 表格自动配 caption（8 张，编号与正文「表 1…」一致）；③ 带 `\tag` 的公式保留节内编号。转换中修掉两个坑：

- **强调跨数学段失配**：`**$A^2$** 是…` 先按 `$…$` 切段会把首尾两个 `**` 分到不同段，正则永不匹配、PDF 上直接露出星号。改为先做强调、再交给 LaTeX（`\textbf{…}` 里可以放数学）。
- **裸希腊字母丢字形**：正文里直接写的 `μ`、`τ`（不是 `$\mu$`）在拉丁字体里没有字形，PDF 上是空白（`Missing character` 8 处）。已全部改为数学模式。

两版的数字与英文版逐一对照，未发现偏差。

**Zenodo（两条独立记录，沿用前两篇的惯例：一篇一个 DOI）**

| 语言 | DOI | concept | 文件 |
|:--|:--|:--|:--|
| 英文 | [10.5281/zenodo.24971184](https://zenodo.org/records/24971184) | 10.5281/zenodo.24971183 | PDF（9 页）+ 源包 zip |
| 中文 | [10.5281/zenodo.24971227](https://zenodo.org/records/24971227) | 10.5281/zenodo.24971226 | PDF（13 页）+ 源包 zip |

元数据：preprint / cc-by-nc-sa-4.0 / v1 / 2026-12-08；语言字段 eng 与 zho；中文记录用 `isSupplementTo` 指向英文 DOI（Zenodo 词表里没有 `isTranslationOf`，实测 400）。上传脚本 `zenodo_tools/zenodo_upload_ew_bridge_20261208.py`（`--dry` 预演、`--draft-only` 先建草稿），DOI 落在 `zenodo_tools/paper_ew_bridge_{en,zh}_20261208.json`。

**v2（2026-12-08 晚）**：作者单位改为 `Independent researcher, Foshan, Guangdong, China`（中文版：独立研究者，广东佛山），与 CPC 投稿系统的登记一致。中英 md/tex、两份 PDF、两个源包同步重发，Zenodo 两条记录各发一版：

| 语言 | v2 DOI | concept | v1 |
|:--|:--|:--|:--|
| 英文 | [10.5281/zenodo.24973552](https://zenodo.org/records/24973552) | 10.5281/zenodo.24971183 | 10.5281/zenodo.24971184 |
| 中文 | [10.5281/zenodo.24973581](https://zenodo.org/records/24973581) | 10.5281/zenodo.24971226 | 10.5281/zenodo.24971227 |

数值与结构未变：`audit_table.py` 139 项全过，英文 9 页、中文 13 页、0 overfull。中文记录的 `isSupplementTo` 仍指向英文 v1（改字段需再发一版，不值当；概念 DOI 会解析到最新版）。
