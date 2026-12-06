/-
  Zb131 · 结构共扼第三批：补图 Laplacian 的代数核

  对应篇：Zb131 §2（定理 2.1–2.4）。
  L = k I - A（k-正则图）；补图共扼 A^c = J - I - A，名义度 n - 1 - k。
  本文件只核验代数核心：
    · L(A^c) = n I - J - L(A)；
    · A 1 = k 1 时，L(A^c) 1 = 0；
    · L(A) v = mu v 且 sum v = 0 时，L(A^c) v = (n - mu) v。
  谱的存在性与特征值计数由数学论证给出；这里不形式化谱论。
-/

import Mathlib

namespace Zero

open Matrix

/-- 全 1 矩阵 J。 -/
def z131J (n : ℕ) : Matrix (Fin n) (Fin n) ℝ := fun _ _ => 1

/-- 名义 Laplacian L = k I - A（k-正则时就是通常的 L）。 -/
def z131L (n : ℕ) (k : ℝ) (A : Matrix (Fin n) (Fin n) ℝ) : Matrix (Fin n) (Fin n) ℝ :=
  k • (1 : Matrix (Fin n) (Fin n) ℝ) - A

/-- 补图共扼 A^c = J - I - A（Zb075 定义 3.1）。 -/
def z131Compl (n : ℕ) (A : Matrix (Fin n) (Fin n) ℝ) : Matrix (Fin n) (Fin n) ℝ :=
  z131J n - 1 - A

/-- **Zb131 定理 2.1**：补图 Laplacian 的字典 L(A^c) = n I - J - L(A)。 -/
theorem zb131_compl_lap (n : ℕ) (k : ℝ) (A : Matrix (Fin n) (Fin n) ℝ) :
    z131L n (n - 1 - k) (z131Compl n A) =
      (n : ℝ) • (1 : Matrix (Fin n) (Fin n) ℝ) - z131J n - z131L n k A := by
  ext i j
  by_cases h : i = j
  · subst j
    simp [z131L, z131Compl, z131J]
    ring
  · simp [z131L, z131Compl, z131J, h]
    ring

/-- **Zb131 定理 2.2（全 1 方向）**：A 1 = k 1 ⟹ L(A^c) 1 = 0。 -/
theorem zb131_lap_mulVec_one (n : ℕ) (k : ℝ) (A : Matrix (Fin n) (Fin n) ℝ)
    (hreg : A *ᵥ (fun _ => (1 : ℝ)) = k • (fun _ => (1 : ℝ))) :
    z131L n (n - 1 - k) (z131Compl n A) *ᵥ (fun _ => (1 : ℝ)) = 0 := by
  rw [zb131_compl_lap]
  rw [Matrix.sub_mulVec, Matrix.sub_mulVec]
  rw [Matrix.smul_mulVec, Matrix.one_mulVec]
  have hJ : z131J n *ᵥ (fun _ => (1 : ℝ)) = (n : ℝ) • (fun _ => (1 : ℝ)) := by
    ext i
    simp [z131J, Matrix.mulVec, dotProduct, Finset.sum_const, Finset.card_univ]
  rw [hJ]
  rw [z131L, Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, hreg]
  simp

/-- **Zb131 定理 2.3（1⊥ 方向）**：L(A) v = mu v、sum v = 0 ⟹ L(A^c) v = (n - mu) v。 -/
theorem zb131_lap_mulVec_eigen (n : ℕ) (k : ℝ) (A : Matrix (Fin n) (Fin n) ℝ)
    (v : Fin n → ℝ) (mu : ℝ)
    (hsum : (∑ j : Fin n, v j) = 0)
    (heig : z131L n k A *ᵥ v = mu • v) :
    z131L n (n - 1 - k) (z131Compl n A) *ᵥ v = ((n : ℝ) - mu) • v := by
  rw [zb131_compl_lap]
  rw [Matrix.sub_mulVec, Matrix.sub_mulVec]
  rw [Matrix.smul_mulVec, Matrix.one_mulVec]
  have hJ : z131J n *ᵥ v = 0 := by
    ext i
    simp [z131J, Matrix.mulVec, dotProduct, hsum]
  rw [hJ, heig]
  simp
  module

#print axioms zb131_compl_lap
#print axioms zb131_lap_mulVec_one
#print axioms zb131_lap_mulVec_eigen

end Zero
