# Zero 可复跑判定包（verify/）

三件「可外部核对」的判定，脚本 + 数据 + 预期输出齐全。运行：

```bash
bash verify/run_all.sh
```

全部通过时最后一行是 `ALL PASS`。

## 包含什么

| 判据 | 篇 | 内容 | 预期 |
|:--|:--|:--|:--|
| 核素表结构比例 | Zb125 | AME2020 实验值偶-偶 A≥40（600 个）上，固定 $a_A=20q$、$a_S=38.7\times0.4q$、$a_C=0.710$ 只拟合 $a_V$；再放开 $a_C$ | 四参数 RMS 3.07 MeV；结构（38.7 口径）4.05／3.79 MeV；（48.75 口径）14.35／10.61 MeV；A_peak $(62,28)$、峰位式 $a_V=16.603$ MeV |
| 超导 Tc 分组留出 | Zb072 §11.6 判据 11.16 | 74 条实验 Tc（74 个不同化学式）按化学式 5 折，训练折选全局 $\mu^*$、测试折报 MAE | 测试 MAE 4.49 K（3.24–6.65）；固定 $\mu^*=0.085$ 同为 4.49 K；配对 40/74，$p\approx0.56$；中位 $\lvert\log\rvert$ 0.584 vs 0.651 |
| 21cm 误差预算 | Zb066 §3 | 从逐项替换表的差分复算 | 基准 +5.61e-5、⑤ −3.4e-6、④ −8.3e-6、⑦ −8.4e-6、③ +2.9e-6，合计 **+3.89e-5** |

## 文件

```
verify/
  run_all.sh          一键跑三件 + 对账
  summary.py          读三个输出 json，对 expected.json 逐项断言
  expected.json       预期值（容差见 summary.py）
  zb066_budget.py     21cm 预算复算（自包含）
  data/
    ame2020_mass_1.mas20.txt   AME2020 mass_1（472,648 字节）
    experimental_tc.json       74 条实验 Tc 匹配（来自 _staging/实验Tc_对表.json）
  out/                运行输出（log 与 json）
ZeroGPU/src/
  zb042_ame_structure_check.py   Zb125 脚本（支持 ZERO_AME / ZERO_AME_OUT）
  zb072_tc_exp_holdout.py        Zb072 脚本（支持 ZERO_TC_MATCH / ZERO_TC_OUT）
```

## 依赖

- Python 3（本机 3.11），`numpy`（Zb125 脚本用）；其余为标准库。
- 不需要网络：数据已随包放在 `verify/data/`。

## 数据来源

- AME2020 `mass_1.mas20`：`https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt`（访问 2026-12-04；472,648 字节，与 AMDC 清单一致）。引用请用 AME2020 原文（Chinese Phys. C 45, 030002/030003, 2021）。
- 74 条实验 Tc：由 MDR SuperCon Datasheet Ver.240322（NIMS）的 `Tc (of this sample) recommended` 与 JARVIS-SuperconDB 的化学式匹配（见 `_staging/实验Tc_匹配.py`、`_staging/实验Tc_对表.py`）。

## 边界（读预期输出前先看）

- **Zb072 的独立实验只有 74 条**。JARVIS 表里的 `Tc_db` 列是 $\mu^*=0.085$ 的 Allen–Dynes 复现（MAE 0.002 K），不是独立实验；拿它做「交叉验证」会得到虚假的 0.002 K。
- **Zb125 的样本是实验值偶-偶 A≥40**；轻核、奇-奇核与配对项不在本判据内。
- **Zb066 的预算是算术闭合**，不是对 QED 截断的独立检验；基准 5.61e-5 的来源属开放（背靠 Zb066 定理 1.3）。
- 三件都只覆盖各自篇的**一部分**命题；「篇已证」不等于「篇内所有断言都经过本包」。
