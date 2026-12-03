# 中微子绝对质量标度：论文稿

本目录存放投稿用论文稿。**v2 为当前稿**（按审稿意见修订），v1 保留作对照。

## 文件

| 文件 | 说明 |
|:--|:--|
| `neutrino_mass_zh_v2.tex` | **当前稿**源文件（XeLaTeX + ctexart），10 页 |
| `neutrino_mass_zh_v2.pdf` | **当前稿**编译产物 |
| `neutrino_mass_zh_v2.md` | 当前稿的 Markdown 版（公式、表、图、参考文献逐项对应） |
| `neutrino_mass_zh_v1.tex` / `.pdf` / `.md` | 初版（8 页），保留作对照 |
| `neutrino_mass_en.md` | **英文版**（与 v2 中文稿逐项对应，图用英文版） |
| `figures/sigma_position.png` | 图 1（中文版用） |
| `figures/sigma_position_en.png` | 图 1（英文版用） |
| `make_figures.py` / `make_figures_en.py` | 生成图 1（中文／英文）的脚本 |
| `preview_page1.png` | 当前稿首页 |

## MPLA 压缩版与提交包

| 路径 | 说明 |
|:--|:--|
| `mpla/neutrino_mass_mpla.tex` | MPLA 版（英文，11pt Times，**6 页**，8 页上限之内） |
| `mpla/neutrino_mass_mpla.md` | **MPLA 版的 Markdown**（与 Zenodo 上 v2 的 PDF 逐项对应，290 行） |
| `mpla/neutrino_mass_mpla.pdf` | 编译产物（`pdflatex` 两遍） |
| `mpla/cover_letter_mpla.md` | 英文 cover letter（一页） |
| `zenodo/metadata_paper.json` | Zenodo 提交元数据 |
| `zenodo/deposit_paper.py` | 提交脚本（dry-run 默认；draft 与 publish 分两步） |
| `zenodo/inventory_z_articles.md` | Z 篇盘点：为什么不能整批发 |
| `zenodo/sync_z_articles.py` | Z 篇同步工具（默认只盘点，`--apply` 只建 draft） |

编译 MPLA 版：

```bash
cd mpla && pdflatex neutrino_mass_mpla.tex && pdflatex neutrino_mass_mpla.tex
```

（用 pdflatex 而非 xelatex：`mathptmx` 是 Type1 字体，XeLaTeX 下会退回 Computer Modern。）

## 编译（LaTeX 版）

```bash
cd papers/neutrino_mass
xelatex neutrino_mass_zh_v2.tex
xelatex neutrino_mass_zh_v2.tex     # 第二遍解交叉引用
```

## v2 相对 v1 的改动（对应四类审稿意见）

| 审稿意见 | v2 的处置 |
|:--|:--|
| 离散输入特设、缺物理动机 | 标题与摘要改为"零参数离散关系／唯象拟设"；新增 §2.5「本文是什么、不是什么」；新增 §7.3「审计覆盖到哪一层」，明说 $M$ 只数最后一步 |
| $A^2=v/784.5$ 的凑数嫌疑 | 公式 (14) 从正文移到**附录 C**，并补两条限定：反解不是推导；$v$ 与 $m_p$ 分处不同能标，静态代数式不含重整化群演化 |
| 与 QFT／规范对称性脱节 | 假设 2.1 加脚注：载体是**味指标的内部标签**，不是时空点，不改变洛伦兹不变性；§7.4 列出"若要成为理论还缺什么" |
| 预测系统性偏离、为何不微调 | §8 新增「为什么不微调标度」：微调可让六个 pull 同时居中，但拟设退化为三参数拟合；$1\%$ 偏移保留为可判决特征 |
| 建议"淡化或删除公式 (14)" | **不采纳删除**（删了就是把已知的反查藏起来）；改为移到附录并补 RG 限定 |

另新增：§7.1「比值的稳健性」——$m_2/m_3$ 与载体、环、步权全部无关，只依赖三个平台；
表 4「判决时间表」；§8「与离散味对称模型的关系」；参考文献增至 11 条。

## 英文版术语表（改稿时必须对齐）

英文版的用词与中文 v2 有意不同：中文的"载体／平台"直译成英文在粒子物理语境里不地道，故英文采用下表。改任何一版时，两份按此表对齐。

| 中文 v2 | 英文 | 理由 |
|:--|:--|:--|
| 载体 | internal space | 若是内部指标，标准说法是 internal space |
| 格 | site | 与格点／图论一致，避免 "cell" 的生物学与电池联想 |
| 平台 | evaluation point | platform 在英文里多指连续平台段，这里是三个离散点 |
| 反零点 | anti-node | 与 zero 对偶 |
| 质量单元 | mass scale | "unit" 会被读成 MeV/GeV 这类单位 |
| 八分圆 | multiple of $\pi/8$ | eighth-circle 不是标准术语 |
| 识别边 | the link closing the cycle | 唯象学家更习惯 link／周期边界 |
| 判决 | test | adjudicate 法律色彩过重 |
| 比值读数 | prediction | reading 指仪器读数 |
| datum（单数） | data（集合名词） | 高能物理界不用 datum |

## 内容对应

| 节 | 内容 |
|:--|:--|
| 1 | 引言：振荡确定什么、不给出什么；三类观测现状 |
| 2 | 假设 2.1–2.16；§2.5 定位表 |
| 3 | 定理 3.1（质量谱）与推论 3.2（数值） |
| 4 | 表 2：与 NuFIT 6.0 的六个 pull |
| 5 | 巧合审计 $\mathbb E[N]=M\varepsilon$；§7.3 说明其边界 |
| 6 | 图 1；表 3 推论；表 4 判决时间表 |
| 7 | 表 5 假设地位；§7.1 稳健性；§7.2 $A^2$ 的档位；§7.3 审计边界；§7.4 缺什么 |
| 8 | 与 Koide／see-saw／离散味对称的关系；为何不微调；证伪路径 |
| 附录 | A 数值；B 审计复算；C $784.5$ 的一致性核查 |

## 投稿前还需补的项

1. **作者、单位、通讯地址**（`\author{}` 为空；Markdown 版无作者行）。
2. **致谢与基金**。
3. ~~**英文版**~~ → 已出 `neutrino_mass_en.md`（Markdown）；若要英文 PDF，需另写 `article` 版 `.tex`。
4. 目标期刊格式（`ctexart` + `thebibliography` 是预印本样式）。
5. cover letter：写清"这是拟设不是推导"、$A^2$ 的档位是 C、以及判决时间表。

## 相关审计

- 数 $M$ 与 pull 的复算：`ZeroGPU/src/zb031_neutrino_submission_audit.py`、
  `ZeroGPU/results/zb031_neutrino_submission_audit.json`
- 审计稿：`_staging/推导/中微子投稿_三件事_20261128.md`
