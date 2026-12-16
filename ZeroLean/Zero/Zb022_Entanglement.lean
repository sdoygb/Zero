/-
  Zb022（Schmidt 分解）的「边界记录」应用：三方记录与秩不等式。

  · 边界记录 = ∂ ∪ {A 的边界 site, B 的边界 site}，维数 D_∂ = 4^(|∂|+2)；
  · 定理 1：Schmidt 秩 ≤ min(d_A, d_B)（Zb022 定理 1.2 的矩阵形式）；
  · 定理 2：若系数矩阵分解为 A*B（中间维数 k），则秩 ≤ k（三方记录上界）；
  · 定理 3：r ≤ D_∂ = 4^(|∂|+2)。
  · 「秩 = 约束秩」是开放命题，只以定义占位，不写成定理。
-/

import Mathlib

namespace Zero

open Matrix

/-- 边界记录维数（三方记录）：D_∂ = 4^(|∂|+2)。 -/
def zb022BoundaryDim (n : ℕ) : ℕ := 4 ^ (n + 2)

/-- **定理 1（Zb022 定理 1.2 的矩阵形式）**：Schmidt 秩 ≤ min(d_A, d_B)。 -/
theorem zb022_rank_le_min (m n : ℕ) (M : Matrix (Fin m) (Fin n) ℚ) :
    Matrix.rank M ≤ min m n := by
  refine le_min ?_ ?_
  · simpa [Fintype.card_fin] using Matrix.rank_le_card_height M
  · simpa [Fintype.card_fin] using Matrix.rank_le_card_width M

/-- **定理 2（三方记录上界）**：若系数矩阵分解为 A*B（中间维数 k），则秩 ≤ k。 -/
theorem zb022_rank_le_middle (m k n : ℕ) (A : Matrix (Fin m) (Fin k) ℚ)
    (B : Matrix (Fin k) (Fin n) ℚ) :
    Matrix.rank (A * B) ≤ k := by
  calc Matrix.rank (A * B) ≤ Matrix.rank A := Matrix.rank_mul_le_left A B
    _ ≤ k := by simpa [Fintype.card_fin] using Matrix.rank_le_card_width A

/-- **定理 3（边界秩上界）**：r ≤ 4^(|∂|+2)。 -/
theorem zb022_boundary_rank_le (m n k : ℕ) (A : Matrix (Fin m) (Fin k) ℚ)
    (B : Matrix (Fin k) (Fin n) ℚ) (h : k = zb022BoundaryDim m) :
    Matrix.rank (A * B) ≤ zb022BoundaryDim m := by
  rw [← h]
  exact zb022_rank_le_middle m k n A B

/-- **开放命题（占位，未证）**：边界记录秩 = 约束秩。 -/
def zb022_rank_eq_constraint_rank (r c : ℕ) : Prop := r = c

#print axioms zb022_rank_le_min
#print axioms zb022_rank_le_middle
#print axioms zb022_boundary_rank_le

end Zero
