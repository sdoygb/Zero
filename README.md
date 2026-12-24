# Zero · 合并库（Zb／Zc／Zd／Zs）

> 从基础关系结构与两条约束出发的离散推导库。当前 **381 篇**正式稿：`Zb000`–`Zb293`（理论主库，240 篇；缺 `Zb184`、`Zb186`–`Zb199`、`Zb201`–`Zb210`、`Zb244`–`Zb246`、`Zb252`–`Zb277`，下一篇 `Zb294`）、`Zc001`–`Zc078`（75 篇，缺 `Zc068`／`Zc070`／`Zc071`）、`Zd001`–`Zd055`（55 篇，无缺号）、`Zs001`–`Zs012`（11 篇，缺 `Zs007`）。
>
> **ZeroLean** 机器检查：**635 条定理，守则全过**（无 `sorryAx`；公理仅 `propext`／`Classical.choice`／`Quot.sound`）。
>
> 在线站点：**<https://sdoygb.github.io/Zero/>**——每篇一个 URL，命题/定理可直接锚点引用（如 `/Zb072/#prop-11-5`）。首页、`docs/` 由 `tools/build_site.py` 从根目录正式稿生成；当前站点覆盖 381 篇。
>
> 相关入口：**方法** <https://sdoygb.github.io/Zero/method/>；**检索 Space** <https://huggingface.co/spaces/sdoygb/zero-vault>；**Tc 评分 Space** <https://huggingface.co/spaces/sdoygb/zero-tc-bench>；**独立复现仓库** <https://github.com/sdoygb/zero-verify>。
>
> 四个前缀同住库根，共用一套检索（`tools/zfind.py` 或插件的 `zero_*` 工具）；`Zc`／`Zd`／`Zs` 的脚本与数据仍住兄弟目录。

---

## 这是什么

Zero 把「零」立成一个可算的对象：

$$
\text{零}=\ker L,\qquad
\text{场}=(\ker L)^{\perp}=\left\{x:\sum_v x_v=0\right\}.
$$

**第一层（`Zb000`／`Zb001`）**：`Zb000` 定义零、零动、物理零的测量义与方向差/空间/物质/能量的共同生成；`Zb001` 给出最底层的基础关系结构——事件集 $E$、部分复合 $\circ$、反向对合 $\dagger$，节点由定理重建，并收进两条约束：

- **$A1'$ 非自环事件存在**：至少一个事件的两端不同（$e\circ e$ 未定义）；
- **$A2b$ 有限分支置换对称**：有限非空分支上的权重在置换下不变，故均匀。

**第二层（各篇按需引入）**：物理动力学——有限舞台、能量泛函、守恒／耗散、时间参数化，由各篇以 C／I 登记；方向与零、分支集、等权已在 `Zb001`。原三条公理篇已归档（见 `_staging/归档_Zb001_20261213/`）。

「不终止」是定理，不是公理。库的工作是把这一框架下能严格推导的部分逐篇写清，并把每一笔输入按四类记账：**具名条件（C）／结构选择（I）／初值·边界／单位（锚）**。

**这不是同行评审出版物**，是一份可复算的研究记录。每篇的结论以该篇正文定理为准；结论只写「判定 ＋ 指针」，依据落到本篇的节、脚本或数字。

---

## 当前规模

| 前缀 | 篇数 | 范围 | 缺号 | 主题 |
|:--|--:|:--|:--|:--|
| `Zb` | 240 | `Zb000`–`Zb293` | `Zb184`、`Zb186`–`Zb199`、`Zb201`–`Zb210`、`Zb244`–`Zb246`、`Zb252`–`Zb277` | 理论主库 |
| `Zc` | 75 | `Zc001`–`Zc078` | `Zc068`、`Zc070`、`Zc071` | 分子·生物·经络 |
| `Zd` | 55 | `Zd001`–`Zd055` | 无 | 超导 |
| `Zs` | 11 | `Zs001`–`Zs012` | `Zs007` | 社会·政治场 |

合计 **381 篇**。每篇前言含：篇号、状态、篇性、前置、关联脚本、数据、登记日期。

**编号说明**：缺号主要来自有意归档/合并，而非丢失：激光链旧篇并入 `Zb200`–`Zb204`（旧稿在 `_staging/归档_激光链_15篇_20261210/`）；原三条公理篇在 `_staging/归档_Zb001_20261213/`；`Zb238`–`Zb242`、`Zb247`–`Zb251`、`Zb243` 为汇编篇（原稿在 `_staging/归档_合并_*`）。`Zb000` 为 2026-12 新立的基础篇（零的定义与零动）。

---

## 2026 年主要进展（读 README 先看这一段）

- **基础重置（2026-12）**：`Zb000`《零的定义与零动》新立；`Zb001` 改写为《本体与公理：最底层事物及其基本关系》（基础关系结构 $\mathcal R=(E,\circ,\dagger)$、节点重建、两条约束 $A1'$／$A2b$）；两篇已同步到根目录、GitHub 与线上站点。
- **QAOA／贫瘠高原系列（`Zb222`–`Zb251`、`Zb279`–`Zb291`）**：从标签相干/面积相位判据、2-设计参数预算、谱夹逼，到固定 $D$ 正则图的全参数 $\Omega(N^2)$ 下界、正测度 Paley–Zygmund、双拷贝通道 $T$、$C_L$ 判据与证书、$V_\infty$／临界深度、四正则环族多项式临界深度；并配套精确引擎、类型商、真实 shot、门噪声与基准脚本。
- **操作 BP 与可验证基准（2026-12）**：固定深度 DFT shot 定理、分层度数界、匹配图全 p 精确常数、C3/C4/C5/K4 精确两拷贝通道与区间证书、twin-class 膨胀/连通精确族、全成本基准（稠密 vs MPS vs 光锥 vs 对称商/因子化）与 P 墙边界；论文稿见 `papers/`，其中短篇预印本 *More Copies, Easier Gradients* 已发布 Zenodo（DOI [10.5281/zenodo.25588900](https://zenodo.org/records/25588900)）。
- **结构共扼／对偶大支（`Zb128`–`Zb155`）**：DFPT/$\alpha^2F$、结构共扼三档、补图/线图/Seidel、平面 Ising/Potts、Poincaré–Lefschetz、图 zeta、Koszul、bosonization、S-duality、mirror symmetry、量子平面与非交换 Fourier 等。
- **电子/夸克/QED/尺度（`Zb156`–`Zb166`）**：电子的质量/自旋/形状、QED 顶点与 $a_e$、$\alpha$ 跑动缺口、夸克/质子空白、空间-质量反比、格距的物理身份、因果纠缠判据、本构锚账。
- **聚变/工程接口（`Zb174`–`Zb185`、`Zb200`–`Zb214`）**：漂移波、电阻 MHD、SOL/中性粒子、快离子、中子输运/氚、辐照损伤、HTS 接口、0D 能量账；激光链（泵浦、EEDF、截面/线型、腔模、CO₂ 激光器与温度/混合比下界）。
- **记录/自我/因果与热力学工程（`Zb167`–`Zb173`、`Zb215`–`Zb221`）**：记录只增、闭合记录形态、seed 枚举、三处开放闭合、跨层接口（超导桥、GR 反解、FCI 尺度比）、FCI 大系统与舞台谱积分。
- **最新 GR 接口（`Zb292`–`Zb293`）**：静态标量扇区的 GR 接口（K4 覆盖、标量各向同性、$M,K$ 与质量源）与标量扇区源映射/张量耦合（最小应力的 TT 投影）。
- **超导三篇（`Zd053`–`Zd055`）**：净记录与环流的判读（超导电流扇区、零电阻三档、操作零上界）；形变势两通道的应变判别（$\lambda$ 的对数压强导数给 on-site 份额）；已知超导三路验证（输入 $\lambda/\omega_{\log}$、结构相身份与强耦合全谱）。
- **形式化**：`ZeroLean` 保持 635 条定理、三条基石公理、无 `sorryAx`、CI 六条守则全过；工具链与覆盖矩阵见 `ZeroLean/README.md`。

---

## 主题阅读地图（`Zb`）

| 区间 | 主题 |
|:--|:--|
| `Zb000`–`Zb005` | 零与零动、本体与公理、对象表、层与词层、守恒与流、桥与唯一锚 |
| `Zb006`–`Zb030` | 舞台/格点、连续极限、张量扇区、四维 Lorentzian、源与传播、量子基础与测量 |
| `Zb031`–`Zb066` | 中微子/味/色/强子/统一、氢原子、超导、弱混合、质量圆与 Koide、核结合能、记录层/熵/引擎、观测量与热力学、21cm |
| `Zb067`–`Zb127` | 组合结构、K4/线图/共扼、平面 Ising/Hodge、因果集合、天气/记录/光/电子、舞台对称与工程、因果网络、分子/FCI、自我与缺陷、熵/传播子、边界与输入账 |
| `Zb128`–`Zb155` | DFPT/$\alpha^2F$、非中心态、电阻缺口、结构共扼与对偶（图/复形/代数/Fourier/bosonization/S-duality/mirror/量子平面） |
| `Zb156`–`Zb173` | 电子、QED、$\alpha$ 与夸克空白、空间-质量反比、格距身份、纠缠因果、本构锚、记录/自我/闭合记录、种子与层间账 |
| `Zb174`–`Zb221`（含跳号） | 聚变/PIC 接口、HTS、集成系统、漂移波/MHD/SOL/快离子/中子/辐照、激光链（`Zb200`–`Zb214`）、模转换、开放闭合、三处跨层接口、FCI 大系统 |
| `Zb222`–`Zb293`（含跳号） | 贫瘠高原与 QAOA：标签相干、参数预算、谱夹逼、全参数下界、双拷贝通道、$C_L$/谱隙/临界深度、端到端成功率、操作 BP、基准与 P 墙；末尾 `Zb292`–`Zb293` 为 GR 接口 |

`Zc`（75 篇）为分子/生物/经络，`Zd`（55 篇）为超导，`Zs`（11 篇）为社会·政治场；各自范围与缺号见上表。

---

## 建议阅读顺序

1. **基础链**：`Zb000` → `Zb001` → `Zb002` → `Zb003` → `Zb004` → `Zb005`；
2. **理论主线**：按上面的主题地图，从舞台/量子基础进入，再按兴趣选结构共扼、味/质量/核、聚变/工程或 QAOA/贫瘠高原系列；
3. **只读一篇**：`Zb001`（基础关系结构与两条约束）；**只读两篇**：加 `Zb000`（零、零动、物理零的测量义）。

每篇的读法：先看前言（状态/前置/关联脚本/数据），再看摘要与定理，最后看自检表。前言里的状态是**登记时点**的记录；当前结论以正文定理为准。

---

## 仓库结构

| 路径 | 内容 |
|:--|:--|
| `Zb*.md`／`Zc*.md`／`Zd*.md`／`Zs*.md`（根） | 正式稿 381 篇 |
| `notes/` | 四类篇的推导笔记（`zb`／`zc`／`zd`／`zs`），进检索语料 |
| `ZeroLean/` | Lean 4 形式化：**635 条定理**，`lake build` 通过，三条基石公理，无 `sorryAx`；覆盖矩阵：`ZeroLean/scripts/coverage_matrix.py`；见 `ZeroLean/README.md` |
| `ZeroGPU/` | 各篇的关联脚本（`src/`）与结果数据（`results/`） |
| `papers/` | 对外论文稿与预印本（含 Zenodo DOI 记录、源稿/PDF/复算脚本）；索引见 `papers/README.md` |
| `docs/` | 静态站产物（GitHub Pages 源）：每篇一个 URL、搜索索引、sitemap/llms.txt；由 `tools/build_site.py` 重建 |
| `verify/` | 可复跑判定包：三件判定 + 脚本 + 数据 + 预期输出（见下节） |
| `tools/` | 检索、体检、写作检查、静态站构建与工具（`zfind.py`、`zretrieval.py`、`style_check.py`、`build_site.py`、`zero_mcp.py` 等） |
| `figures/` | 正文引用的图 |
| `visual/` | 可视化页面 |
| `LICENSE` | 论文 CC BY-NC-SA 4.0；代码 MIT |

本地工作文件（`AGENTS.md`、`_staging/`、`github_tools/`、`zenodo_tools/`、`.secrets/` 等）由 `.gitignore` 排除，不在公开仓库内。

---

## 检索与复跑

**检索.** 四个前缀一次覆盖：

```bash
python3 tools/zfind.py status                 # 库况
python3 tools/zfind.py search "关键词" --prefix Zb
python3 tools/zfind.py recall "用原话问"       # 全语料召回（含 _staging）
python3 tools/zfind.py lint Zb125_*.md        # 写作纪律
```

判定类问题走检索门：`recall`（第 0 步）→ 四族（`obj`／`syn`／`pos`／`hist`）→ 读篇 → 结论门。插件形态为 `zero_recall`／`zero_find`／`zero_read`／`zero_conclude`／`zero_lint`。

**静态站重建.** 修改根目录正式稿后运行：

```bash
python3 tools/build_site.py    # 重建 docs/
```

**可复跑判定包.** `verify/` 收三件外部可核的判定（脚本 + 数据 + 预期输出）：

| 判据 | 篇 | 预期 |
|:--|:--|:--|
| 核素表结构比例 | `Zb125` | 四参数 RMS 3.07 MeV；结构（38.7 口径）4.05／3.79 MeV |
| 超导 Tc 分组留出 | `Zb072` §11.6 | 74 条实验、按化学式 5 折 MAE 4.49 K |
| 21cm 误差预算 | `Zb066` §3 | 逐项闭合到 3.89e-5 |

```bash
bash verify/run_all.sh    # 末行 ALL PASS
```

独立的最小复现仓库：**https://github.com/sdoygb/zero-verify**。

**形式化.** `cd ZeroLean && lake build`；机器检查口径、六条守则与覆盖见 `ZeroLean/README.md`。

**预印本与论文.** `papers/` 下按方向分目录；`papers/README.md` 维护列表与 DOI 台账。已发布的 Zenodo 预印本包括电子、夸克、电弱桥与最新短篇《More Copies, Easier Gradients: Shot-Limited Gradient Estimation on Decomposable QAOA Instances》（DOI **10.5281/zenodo.25588900**）。

---

## 给 AI 客户端

`tools/zero_mcp.py` 是一个零依赖的 MCP server：挂到 Claude Desktop／Cursor 后，模型可以直接检索这 381 篇。配置与工具见 [MCP.md](MCP.md)。

## 体例

- **正文只写正面结果**：已证写定理＋证明；未完整证明写「开放（背靠 Zbxxx 定理 n）」；不写判死式断语。
- **输入必须分类**：具名条件（C）／结构选择（I）／初值·边界／单位（锚），不笼统写「输入」。
- **结论只写「判定 ＋ 指针」**：依据落到篇内节、脚本或数字，不复制推导。
- **一词一义**：同一符号或词不在两处指不同对象；与既有层名冲突时换词。
- **不写过程**：版本比较、修订记录、工作台账不进正文（内部记录放 `_staging/`）。

---

## 许可

论文正文：**CC BY-NC-SA 4.0**（署名—非商业性使用—相同方式共享）。

代码与形式化（`ZeroLean/`、`ZeroGPU/`、`tools/`、`verify/`）：**MIT**。

详见 [LICENSE](LICENSE)。
