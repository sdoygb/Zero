# ZeroLean — 一个离散物理框架的机器可检查核心

这个仓库把一套离散/格点物理框架（下称 Zero）里**能被 Lean 内核逐行检查**的那部分命题写成 Lean 4 定理。
它不是"把 96 篇都形式化"——那需要 850 条定理头的量级；它给的是**逐篇的机器验证状态**。

## 现状（2026-12-13 机器检查）

| 项 | 值 |
|:--|--:|
| `lake build` | **通过** |
| 作者定理 | **632 条**（源码声明；其中 **613 条进审计**，19 条为 `private` 或未 import） |
| 环境常量 | **1191 条**（含编译器生成的辅助定理 **578 条**） |
| 模块 | **95 个** `.lean` |
| `sorryAx` 出现次数 | **0** |
| 公理依赖 | `propext` / `Classical.choice` / `Quot.sound` 三条基石；**自定义公理 0 条** |
| 真根（依赖闭包追到底，`scripts/true_roots.py`） | 追到 Z₀ **31**｜只到框架对象层 `V4`/`K4L` **41**｜只到各篇构造 **341**｜只到 Mathlib **200** |
| 工具链 | Lean `v4.35.0` + Mathlib（`rev = "v4.35.0"`） |

**两个计数不要混**：`theorems` 数的是源码里手写的 `theorem`/`lemma`；环境里 `Zero.*` 的
thmInfo 常量还包括 `_proof_1_7`、`eq_1` 这类编译器为 `def`/`structure` 生成的辅助定理，
后者不算定理数（`R4` 保证 `Zero/` 下每个模块都被 import，否则它的定理根本不进审计环境）。

## 物理层三条约束在哪里（`Zero/Z0.lean`）

正文的物理层三条（方向·流、分支、有限与保能）**不是三个命题，而是三个对模型的约束**；在现 Zb001 里它们登记为定义与命题（方向：定义 1.2、命题 1.5；分支：定义 1.4、定义 6.3、命题 6.4），有限与保能是各篇的条件 C（Zb218 判定 1.3）。因此在 Lean 里落成"定义 ＋ 定理"，不是 `axiom : P`：

| 约束 | 载体（根常量） | 命题形式（定理） |
|:--|:--|:--|
| 方向·流 | `Z0.Sign`（`{±1}` 与无不动点的对合） | `zb001_zero_is_quotient` |
| 方向·流 | `Z0.Move`（每步进一处、出一处） | `zb001_closing_identity`、`zb004_conservation_from_word` |
| 分支 | `Z0.fullBranch`（全分支、等权） | `zb001_def63_fullbranch` |
| 分支 | `Z0.NoWeightMeasure`（置换不变、无选择规则） | `zb001_prop64_measure_unique` |
| 时间（C） | `Z0.inertialStep`（有限、保能、可逆的一步） | `zb218_thm31_no_termination` |

**零 = `ker L` 不在根上。** 零 = 核、场 = `(ker L)⊥` 是 Zb054 推论 1.3 与定理 2.1 的分解；证明只用 `L𝟏=0` 与对称半正定，约束对它不作声。它在 Lean 里是 `zb054_kernel_and_field`（K₄ 形式），按工具箱记账——把它算成"Z₀ 导出"是跨判据替换。

**"承重可达"怎么机检。** `Zero/Audit.lean` 为每个常量打印它引用了哪些 `Zero.*` 常量
（`USES` = 证明项/定义体，`USEST` = 陈述），`Zero/Z0.lean` 用 `rootConstants` 登记根；
`scripts/root_audit.py` 从根出发在反图上做 BFS，得到**可达集**。口径分两条：

- **承重可达**：证明项的引用链走到根——这是"从根推出"的强读法。
- **词汇可达**：再把陈述里的引用算进来——"用到了根的词汇"，弱读法，不能单独当导出。

两条都不经的，记作**工具箱引理**：它们与 Z₀ 无关、可独立证明（Laplacian、K₄ 谱、CHSH……），
供下游调用。这不是"断链"，是它们的性质；报告里与"Z₀ 导出"分开列。

`scripts/root-claims.txt` 登记"哪些定理声称从 Z₀ 推出"；CI 的 R5 要求**声明即可达**
（声明了却走不到 = 假根，直接失败）。

### 每条定理都有输入——问题只是"输入是谁"

**定理有输入是正常的**：`A + B = X` 里 A、B 就是输入，X 是结果。审计不是要求每条定理
"用上"根常量，而是要求**每条定理的输入都能指名**。613 条作者定理的输入，机检出来是这样
（`scripts/true_roots.py`，逐条终端在 `_staging/lean_true_roots.tsv`）：

| 输入由谁提供 | 条数 | 例子 |
|:--|--:|:--|
| 物理层三条约束的载体（Z₀） | **31** | `zb218_thm31_no_termination` 的输入是 `inertialStep` |
| 框架对象层（`V4`/`K4L` 等） | **41** | `K4L_perm` 的输入是 K₄ 的 Laplacian |
| 各篇自己的构造 | **341** | `wordStep`（55 条）、`zb048Edge`、`zb041Omega` |
| Mathlib 的抽象结构 | **200** | 矩阵、`ℂ`、Hilbert 空间 |

四类都是**正常的输入**，没有黑箱。所以不存在"大多数定理没有根"这回事——它们各有各的输入，
只是输入不是那三条约束的载体。

**真正做不到的是另一件事**：让每条定理的输入都是那三条约束的载体。这需要
① 舞台由约束生成（Zb006 明写「舞台是输入」，方向相反），或 ② 给每条定理加一个
空洞的"假设 Z₀"参数——那在逻辑上与原定理等价（`∀ M, P ⟺ P`），是包装，不是推导。

要**硬把**输入接到约束上，只有两种做法，都是**假根**：

1. **空转**：`⊢` 有单调性——不需要前提的定理从任何前提都可推，于是"全部从 Z₀ 推出"
   对**任何**前提都成立，不携带信息（与"条件对所有对象都成立就不是判据"同型）。
2. **包装**：`theorem foo : ax1 → T := fun _ => 证T`——把假设原样返回，正是 2026-10 那次
   审计里抓到的 25 条空心定理之一。

CI 的 **R5b** 专门拦第 2 种：声称 `derived` 的定理，陈述里必须真的出现 Z₀ 层的常量。

## 怎么跑

```bash
cd ZeroLean
lake build                          # 全绿 = 所有定理被内核接受
python3 scripts/check.py            # CI：build + 自动审计 + 四条守则
python3 scripts/check.py --coverage  # 逐篇覆盖
python3 scripts/coverage_matrix.py   # 重生成覆盖矩阵
```

## CI 六条守则

- **R1 禁 `sorryAx`**：证明不许有洞。
- **R2 公理白名单**：只允许 `propext` / `Classical.choice` / `Quot.sound`，以及
  `scripts/axioms-allow.txt` 里登记的具名输入；未登记的公有理 = 未登记的输入。
- **R3 定理名对篇号**：`zbNNN_*` 的 NNN 必须对应真实存在的篇；文件名同理。
- **R4 模块可达**：`Zero/` 下每个 `.lean`（`Audit.lean` 除外）必须被某个文件 import；
  没被 import 的模块不进审计环境，R1–R3 都抓不到。
- **R5 根可达**：`scripts/root-claims.txt` 里声明"从 Z₀ 推出"的定理，必须在依赖图里
  承重可达；声明了却走不到 = 假根，直接失败。根自身也必须被至少一个常量引用。
- **R6 节号对得上**：名字形如 `zbNNN_thmXY_...`（`thm`/`prop`/`cor`/`lem`/`def`）时，
  `XY` 必须拆成 `X.Y`，且该篇正文里有对应的「定理/命题/推论/引理/定义 X.Y」。R3 只查
  篇号存在，查不到节号；并篇、改名后名字最容易在这里漂移。

审计由 `Zero/Audit.lean` 遍历环境里的 `Zero.*` 常量，逐条打印依赖公理与引用常量；
`check.py` 解析这些行。**依赖清单 = 机械版的"要素来源表"**：

| 依赖清单 | 判定 |
|:--|:--|
| 只有 `propext` / `Quot.sound` / `Classical.choice`，且依赖图不经 Z₀ | **工具箱引理**：与 Z₀ 无关，可独立证明，供下游推导调用；**不等于"从公理导出"** |
| 依赖图经 `Zero.Z0` 的某个根 | **Z₀ 导出**（承重可达；距离见 `scripts/root_audit.py`） |
| 出现自定义 `axiom` / `opaque` / `constant` | 具名输入，点名列出 |
| 出现 `sorryAx` | 证明有洞（CI 禁止） |

头两行是**两种不同的判定**，以前混成一行（"只依赖基石公理＝导出"）——那会把
"用 Lean 能证"读成"从 Zero 的三条约束推出"，是判据混淆。现在分开记：一条定理要么
承重可达（Z₀ 导出），要么是工具箱引理，不能既拿工具箱的身份又宣称是推导结果。

## 文件

| 路径 | 内容 |
|:--|:--|
| `Zero.lean` | 根模块，逐一 import 已接入的 `Zero/Zb*.lean` |
| `Zero/Basic.lean` | K₄ 的核 / 零和超平面 |
| `Zero/Z0.lean` | 物理层三条约束的载体（五个根）与它们的命题形式 |
| `Zero/Audit.lean` | 遍历 `Zero.*`，打印公理依赖（`LEDGER`）与引用常量（`USES`/`USEST`）与根表（`ROOTS`） |
| `Zero/AxiomLedger.lean` | 公理账本（具名输入一览） |
| `Zero/ZbNNN_*.lean` | 逐篇定理 |
| `scripts/check.py` | CI：build + 审计 + 守则 R1–R5 |
| `scripts/root_audit.py` | 根审计：从 Z₀ 的五个载体算可达集，出 `_staging/lean_root_audit.{json,md}` |
| `scripts/rootlib.py` | 上面两个脚本共用的解析/可达计算 |
| `scripts/root-claims.txt` | 声明"从 Z₀ 推出"的定理清单（R5 的输入） |
| `scripts/axioms-allow.txt` | 允许的具名输入清单 |

## 许可

数学内容按 CC BY-NC-SA 4.0，代码按 MIT。

---

问题、纠错、以及"这条其实 Mathlib 已有"的指正都欢迎——尤其是最后一类，能直接减少重复劳动。
