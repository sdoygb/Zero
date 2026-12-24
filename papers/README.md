# papers — 投稿区

本目录存放**对外投稿**的论文，与库内 `Zb/Zc/Zd/Zs` 正式篇分开，便于统一查找与版本管理。
每篇一个子目录，内含源稿、图、编译产物与核验脚本。

## 目录

| 子目录 | 论文 | 状态 | 源稿 |
|:--|:--|:--|:--|
| `electron_geometry/` | *The electron as a stage mode: mass ratios, the fine-structure constant, and the price of not running* | **Zenodo 预印本已发布**：DOI [10.5281/zenodo.24934617](https://zenodo.org/records/24934617)（concept 10.5281/zenodo.24934616） | `electron_geometry_en.md` / `.tex` / `.pdf` |
| `quark_stage/` | *One angle behind the proton mass, its magnetic moment, and the nuclear binding-energy anchors: a phenomenological test* | **Zenodo 预印本已发布**：DOI [10.5281/zenodo.24964010](https://zenodo.org/records/24964010)（concept 10.5281/zenodo.24964009） | `quark_stage.md` / `.tex` / `.pdf` |
| `quark_stage_zh/` | 《一个角背后的质子质量、磁矩与核结合能锚点：一个唯象检验》（中文版） | **Zenodo 预印本已发布**：DOI [10.5281/zenodo.24964870](https://zenodo.org/records/24964870)（concept 10.5281/zenodo.24964869） | `quark_stage_zh.md` / `.tex` / `.pdf` |
| `ew_bridge/`（英文） | *From the electroweak scale to the lepton–proton bridge: the mass unit $A^2$, the phase offset $2/9$, and the angle $\theta_\kappa$* | **Zenodo 预印本已发布（v2, 2026-12-08）**：DOI [10.5281/zenodo.24973552](https://zenodo.org/records/24973552)（concept 10.5281/zenodo.24971183；v1 为 10.5281/zenodo.24971184） | `ew_bridge.md` / `.tex` / `.pdf` |
| `shot_gain_short/` | *More Copies, Easier Gradients: Shot-Limited Gradient Estimation on Decomposable QAOA Instances* | **Zenodo 预印本已发布（v1, 2026-12-24）**：DOI [10.5281/zenodo.25588900](https://zenodo.org/records/25588900)（concept 10.5281/zenodo.25588899） | `main.tex` / `.pdf` / `main_source.zip` |
| `barren_plateau_type_reduced_v1/` | *Exact Closed-Form Energy Landscapes of QAOA on Edge-Transitive Graphs: an O(1)-in-N Evaluation with Certified Spectra* | 稿件（2026-12-23） | `manuscript.md` / `.pdf` / `code_data/` |
| `spectral_sandwich_qaoa/` | *Spectral Sandwich and Barren-Plateau-Free Bounds for Shallow QAOA* | **修订稿（2026-12-12）**：含 Related Work、完整证明与 4 张图；待转 REVTeX、待建公共代码/Lean 仓库；目标 PRA / J. Phys. A / Quantum | `manuscript.md` / `manuscript.tex` / `manuscript.pdf` / `submission_checklist.md` |
| `ew_bridge/`（中文） | 《从电弱标度到轻子–质子之桥：质量单位 $A^2$、相位偏移 $2/9$ 与角 $\theta_\kappa$》 | **Zenodo 预印本已发布（v2, 2026-12-08）**：DOI [10.5281/zenodo.24973581](https://zenodo.org/records/24973581)（concept 10.5281/zenodo.24971226；v1 为 10.5281/zenodo.24971227）；与英文版互链 | `ew_bridge_zh.md` / `.tex` / `.pdf` |

## 期刊投稿记录

| 稿 | 期刊 | 结果 | 日期 | 读稿记录 |
|:--|:--|:--|:--|:--|
| `electron_geometry/` | *Commun. Theor. Phys.*（CTP-261523） | **退稿**（未送外审；一句"not enough important development"，无具体条目） | 2026-12-14 | `_staging/审稿_CTP拒稿_20261214.md` |
| `quark_stage/` | *Int. J. Mod. Phys. A* | **退稿**（未送外审；编辑批注指"参数空间大到什么都能凑"） | 2026-12-09 | `_staging/审稿_IJMPA拒稿_20261209.md` |
| `gr_from_zero_v1/` | *Found. Phys.* | **退稿**（未送外审；标题/摘要承诺强于正文） | 2026-12-02 | `_staging/审稿_FoP拒稿_20261202.md` |

三次均为未送外审的体裁判决（词面不同、判据同一条）；共同判据与投稿前自检见
`_staging/审稿_CTP拒稿_20261214.md` §2／§6。

## 编译

```bash
cd electron_geometry
pdflatex electron_geometry_en.tex
pdflatex electron_geometry_en.tex   # 第二遍处理引用与图号
```

## 核验

每篇的数值核验脚本放在对应的子目录（`audit_independent.py` 为独立复算），
原始数据与主脚本仍在 `ZeroGPU/src` 与 `ZeroGPU/results`。
