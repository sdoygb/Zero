/-
  Zb174（"能量约束时间的几何因子"）的机器检查版本。

  本篇 §2 把磁面嵌套写成路径图 `P_N`，用图 Laplacian 的谱隙给弛豫时间：
    `τ_E = 1/(K λ₁)`，`λ₁ N² → π²`，故 `τ_E = a²/(π² χ)`。

  这里形式化的是**谱隙论证的结构前提**（不是谱隙公式本身）：

  * `zb174_lapPath_mulVec_one`：常数向量是零模（`L *ᵥ 1 = 0`）。
  * `zb174_lapPath_psd`：Laplacian 半正定（二次型 = 邻边差平方和 / 2 ≥ 0）。
  * `zb174_lapPath_kernel`：`L x = 0 ↔ x` 为常数（零模一维），路径图连通性在此用上。

  ⚠ 审计注明：前两条与第三条分别是 Mathlib 的
  `SimpleGraph.lapMatrix_mulVec_apply'`、`SimpleGraph.lapMatrix_toLinearMap₂'`、
  `SimpleGraph.lapMatrix_mulVec_eq_zero_iff_forall_reachable` 在 `pathGraph` 记法下的复述，
  不是新数学；本文件的作用是把 Zb174 §2 的"路径图 + 谱隙"记账接到已验证的 Mathlib 引理上。

  ⚠ **未形式化**：`λ₁ N² → π²` 的谱隙公式本身（需要三对角矩阵特征值的显式解与
  `N → ∞` 的极限，ZeroLean 目前没有 Chebyshev/特征值渐近的基础设施）。
  该数值由 `ZeroGPU/src/zb174_tauE_geometry.py` 核验（N=320 时 `λ₁N² = 9.869525`）。
-/

import Mathlib

open scoped Matrix BigOperators
open SimpleGraph

namespace Zero

/-- **Zb174**：路径图 `P_N` 的 Laplacian（`SimpleGraph.lapMatrix`）。 -/
noncomputable def zb174LapPath (N : ℕ) : Matrix (Fin N) (Fin N) ℝ :=
  (SimpleGraph.pathGraph N).lapMatrix ℝ

/-- **Zb174 · 行和为零**：常数向量是零模。 -/
theorem zb174_lapPath_mulVec_one (N : ℕ) :
    zb174LapPath N *ᵥ (fun _ => (1 : ℝ)) = 0 := by
  funext v
  rw [zb174LapPath, SimpleGraph.lapMatrix_mulVec_apply']
  simp

/-- **Zb174 · 半正定**：二次型是邻边差平方和的一半，故非负。 -/
theorem zb174_lapPath_psd (N : ℕ) (x : Fin N → ℝ) :
    0 ≤ ∑ v, ∑ w ∈ (SimpleGraph.pathGraph N).neighborFinset v, (x v - x w) ^ 2 / 2 := by
  apply Finset.sum_nonneg
  intro v _
  apply Finset.sum_nonneg
  intro w _
  positivity

/-- **Zb174 · 零模唯一**：`L x = 0` 当且仅当 `x` 为常数（路径图连通）。 -/
theorem zb174_lapPath_kernel (N : ℕ) (x : Fin N → ℝ) :
    zb174LapPath N *ᵥ x = 0 ↔ ∀ i j : Fin N, x i = x j := by
  rw [zb174LapPath, SimpleGraph.lapMatrix_mulVec_eq_zero_iff_forall_reachable]
  constructor
  · intro h i j
    exact h i j (SimpleGraph.preconnected_pathGraph N i j)
  · intro h i j _
    exact h i j

end Zero
