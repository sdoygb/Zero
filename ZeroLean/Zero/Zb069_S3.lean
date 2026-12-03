/-
  Zb069 · 六项式的 S3 形状（Lean 形式化，Batch 2）

  覆盖 Zb069 定理 5.1：实对称 3×3 矩阵若在 S3 的置换矩阵下不变，
  则必为 `α I + β 1 1ᵀ` 的形状。

  输入口径：`A` 与不变性条件是显式参数；本条是条件定理（给定不变性）。
-/
import Mathlib

namespace Zero

open Matrix

/-- **Zb069 定理 5.1（S3-等变对称矩阵）.**

设 `A : Matrix (Fin 3) (Fin 3) ℝ` 对称，且对任意置换 `σ : Equiv.Perm (Fin 3)` 有
`A (σ i) (σ j) = A i j`（即 `P_σ A P_σᵀ = A`）。则存在 `α β : ℝ` 使
`A = α • 1 + β • (1 1ᵀ)`。 -/
theorem zb069_s3_equivariant_symmetric (A : Matrix (Fin 3) (Fin 3) ℝ)
    (hsym : Aᵀ = A)
    (hinv : ∀ σ : Equiv.Perm (Fin 3), A.submatrix σ σ = A) :
    ∃ α β : ℝ,
      A = α • (1 : Matrix (Fin 3) (Fin 3) ℝ) + β • (Matrix.of fun _ _ => (1 : ℝ)) := by
  -- 两条置换不变性：交换 0↔1 与 1↔2
  have hswap01 : ∀ i j : Fin 3, A (Equiv.swap 0 1 i) (Equiv.swap 0 1 j) = A i j := by
    intro i j
    have h := congrFun (congrFun (hinv (Equiv.swap 0 1)) i) j
    simpa [Matrix.submatrix_apply] using h
  have hswap12 : ∀ i j : Fin 3, A (Equiv.swap 1 2 i) (Equiv.swap 1 2 j) = A i j := by
    intro i j
    have h := congrFun (congrFun (hinv (Equiv.swap 1 2)) i) j
    simpa [Matrix.submatrix_apply] using h
  -- 对角元
  have h01 : A 1 1 = A 0 0 := by
    have h := hswap01 1 1
    simp only [Equiv.swap_apply_def] at h
    norm_num at h
    exact h.symm
  have h12 : A 2 2 = A 1 1 := by
    have h := hswap12 2 2
    simp only [Equiv.swap_apply_def] at h
    norm_num at h
    exact h.symm
  -- 非对角元
  have h02 : A 0 2 = A 0 1 := by
    have h := hswap12 0 1
    simp only [Equiv.swap_apply_def] at h
    norm_num at h
    exact h
  have h12' : A 1 2 = A 0 1 := by
    have h := hswap01 1 2
    simp only [Equiv.swap_apply_def] at h
    norm_num at h
    exact h.symm.trans h02
  have h10 : A 1 0 = A 0 1 := by
    simpa [Matrix.transpose_apply] using congrFun (congrFun hsym 0) 1
  have h20 : A 2 0 = A 0 1 := by
    have h : A 0 2 = A 2 0 := by
      simpa [Matrix.transpose_apply] using congrFun (congrFun hsym 2) 0
    exact h.symm.trans h02
  have h21 : A 2 1 = A 0 1 := by
    have h : A 1 2 = A 2 1 := by
      simpa [Matrix.transpose_apply] using congrFun (congrFun hsym 2) 1
    exact h.symm.trans h12'
  -- 所有对角元相等、所有非对角元相等
  have hdiag : ∀ i : Fin 3, A i i = A 0 0 := by
    intro i
    fin_cases i
    · rfl
    · exact h01
    · exact h12.trans h01
  have hoff : ∀ i j : Fin 3, i ≠ j → A i j = A 0 1 := by
    intro i j hij
    fin_cases i <;> fin_cases j <;> simp_all [h02, h12', h10, h20, h21]
  refine ⟨A 0 0 - A 0 1, A 0 1, ?_⟩
  ext i j
  by_cases h : i = j
  · subst h
    rw [hdiag i]
    simp [Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply]
  · rw [hoff i j h]
    simp [Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, h]

end Zero
