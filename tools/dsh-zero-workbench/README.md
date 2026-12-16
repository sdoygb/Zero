# Zero 推导工作台

给在 Zero 库里做推导的 agent 补两件 v3/v4 没覆盖的事：

1. **结构**：`tools/zdeps.py` 把库根 311 篇的两类引用边拼成图 —— 前言声明
   （`Zb`/`Zd`/`Zs` 的 `> 前置：`、`Zc` 的 `> 依据：`）与正文引用。
   检索门回答「库里有没有做过」，本工具回答「某篇靠什么」「改它会牵动谁」。
2. **验算留痕**：`zero_run` 用固定解释器跑库内脚本或一段 Python 片段；
   片段先落盘，每次运行都写日志到 `_staging/zero_run_logs/`。

## 工具

| 工具 | 做什么 |
|:--|:--|
| `zero_deps(mode, id?, depth?, top?)` | `stats` 图规模；`upstream` 上游闭包；`downstream` 下游影响面；`audit` 全库体检 |
| `zero_run(script?/snippet?, name?, args?, timeoutSec?)` | 跑一次验算，返回退出码、解释器与 sympy 版本、输出尾部、日志路径 |

`zero_deps` 的四个模式都带结构信息：

- **Lean 覆盖**：`stats` 报 kernel 定理数／覆盖篇数；`audit` 给出「被引多但无 kernel 定理」的缺口；
  `upstream`／`downstream` 报闭包里已进 kernel 的篇数，`--detail` 时逐条标 `[kernel]`。
  只数 `ZeroLean/Zero/ZbNNN_*.lean` 里 `zbNNN_*` 命名的定理（Zc/Zd/Zs 不进 Lean）。
- **引用语义**：`upstream`／`downstream` 会把「对照/边界引用」单列（`与 X … 矛盾/相反/对照`、
  `X … 不适用`、`与 X … 不同对象`）；CLI 可用 `--edges use|contrast|contrast_only` 收窄闭包，
  `audit` 列出全部带标记的边与原文片段供核对。这是高精度、低召回的启发式：只认显式标记，
  篇内命名分支（如「反例支」）不算；当前全库只有 2 条边因此从闭包里退出。
- **状态传播**：`upstream`／`downstream` 的 `--detail` 逐条标 `[kernel]`／`[⏳]`／`[②]`／`[open]`；
  `audit` 报「前置边指向 ⏳／②」的条数、带开放节的篇、输入分类行覆盖。
- **锚点登记**：`audit` 给摘要；CLI `python3 tools/zdeps.py constants` 列出每个锚点的
  定义篇与各种数值写法（含所在篇）。只覆盖 `_staging/constants.json` 的已登记行。

`zero_run` 的 `script` 与 `snippet` 必须二选一；脚本须在库内
（`ZeroGPU/src`、`Zero261114/src`、`Zero261117/src`、`Zero261115/src`、`tools`）。
非零退出码原样返回 —— 有的脚本把「预期形态不成立」当判定，退出码本身不是质量指标。
运行结果与日志里各有一行 PASS/FAIL 计数（按输出行统计；`PASS 阈值` 这类表头会跳过，
FAIL 的语义仍由脚本口径决定，不自动判成败）。

## 变更检测与影响域（CLI）

`tools/zdeps.py` 另有三条 CLI（不占工具位）：

```bash
python3 tools/zdeps.py sync              # 比对内容哈希：公式改动 → stale，并沿反向依赖图扩散
python3 tools/zdeps.py sync --run        # 另跑「被改动篇」绑定的脚本（只报退出码，不判成败）
python3 tools/zdeps.py sync --run --run-scope stale  # 下游 stale 篇的脚本也跑（--run-max 限篇数）
python3 tools/zdeps.py status [--strict] # 看未消化的 stale/edited/new/missing；默认重算工作区哈希，--strict 有 stale 或未同步改动即 exit 1
python3 tools/zdeps.py mark Zb032 Zb033  # 审计后标记 audited
python3 tools/zdeps.py pack --id Zb032   # 生成张力审计包（diff + 下游原文 + 提示词）
```

状态存在 `_staging/zdeps_state.json`（311 篇的 `md_hash`／`eq_hash`／脚本／状态，
以及每篇按 `## ` 切分的**章节哈希**；章节 sid 用标题文本哈希，插入新节不会让后面的节全部变“改动”）。
脚本绑定取前言 `> 关联脚本：` 的反引号名，或正文 `<!-- verify: path -->`。

边界（重要）：

- `eq_hash` 是**公式文本归一化后的哈希**，只说明「公式写法变了」，不证明语义变了或没变；
  改写等价式也会触发。
- 文本改动默认只记 `edited`，**不向下游扩散**；若改的是隐含假设，用 `sync --propagate-text`。
- 影响域是**篇级**；`sync` 会报「改动发生在哪些章节」，但传播仍按篇算。
- `pack` 只生成 Markdown 包（diff、下游原文、审计提示词），**不自动调用云端模型**。
- `--run-scope stale` 把「受波及的 stale 篇」也纳入脚本回归（默认只跑改动篇），`--run-max` 默认 5 篇；只报告退出码。
- 改篇后没跑 `sync`，`status` 会报「未同步改动」并让 `--strict` 失败——避免「stale 0」被当成干净。
- 文本改动会抽出正文新出现的数值，与 `_staging/constants.json` 的锚点比对：与某个锚点「近而不等」时报**数值候选**（只报告，不判错）。
- 公式改回基线值会报「已回到基线值」；stale 仍保留，确认后 `mark`。
- `ZeroLean/Zero/*.lean` 的哈希也纳入状态：Lean 文件新增/改动/删除时，对应 `ZbNNN` 篇标 `lean_stale`（覆盖状态待复核），只报告、不并入公式 stale；`mark` 一并清掉。
- 改动章节里出现「假设／仅当／边界条件」等词时，报**假设句候选**并列出直接下游（只报告）；确认后 `mark` 清掉。
- `audited` 是人工审计标记，**不等于全库自洽**；状态为空只表示没有未处理记录。

## 配置

```yaml
- id: dsh-zero-workbench
  config:
    vault: '/Users/oygb/Downloads/Zero'   # 库根
    python: ''                            # 留空=自动探（优先带 sympy 的解释器）
    graphTtlMs: 600000                    # 提示词里图统计的缓存时长
    runTimeoutMs: 90000                   # zero_run 默认超时
```

解释器解析顺序：`config.python` → `ZERO_PYTHON` → `~/miniconda3/bin/python3` →
Homebrew / Framework / `/usr/bin` / PATH；优先选 `import sympy` 成功的那一个，
结果按进程缓存。每次 `zero_run` 都回报实际解释器与 sympy 版本。

## 边界

- 图只建在库根 `Z*.md`（正式篇）上；`notes/` 与 `_staging` 不参与。
- 「正文引用但声明行未登记」是提示，不是缺陷；声明关系里的环多为交叉引用。
- 锚点审计只覆盖已登记行；不做符号级语义比对，也不自动改正文。
- `zero_run` 的计数是行级启发式：一个脚本若把 PASS/FAIL 打成表头或说明，会被跳过并计入「跳过行数」。
- 没有 UI；只注册一个提示词段落（order 152）与两个工具。
