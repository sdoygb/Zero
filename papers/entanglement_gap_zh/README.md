# entanglement_gap_zh — 中文版

与 `papers/entanglement_gap/`（英文投稿稿）逐节对应的中文版本；内容、命题编号、公式标签、
参考文献编号（1–28）完全一致，引用文献保持英文原样。

**版式.** ctex + Fandol 字体（`fontset=fandol`）、article 11pt、单栏、页边距 2.5cm、XeLaTeX 编译。

**文件.**
- `entanglement_gap_zh.md` — 源文件（中文 Markdown + LaTeX 数学）。
- `entanglement_gap_zh.tex` — 由 `md2tex_zh.py` 生成，勿手改。
- `entanglement_gap_zh.pdf` — 编译产物（14 页）。

**构建.**
```
python3 md2tex_zh.py       # 生成 .tex 并用 xelatex 跑两遍
```
需要 TeX Live 中的 ctex 与 Fandol 字体；数值核对仍用英文目录下的 `verify_numbers.py`（27 项断言），中文版不附数值附录。
