/-
  Zb054 §1–2 的机器检查版本（K₄ 上的读法）：零 = 核，场 = 零和超平面。

  正文推论 1.3（零模的维数）与定理 2.1（正交分解）在 K₄ 上的两条有限维事实：
    · `K4L v = 0 ↔ v` 是常向量（核空间 = 齐平方向）；
    · `K4L v = 4 v ↔ Σ v = 0`（K₄ 的谱：L 在 H_Q 上等于 4·id；谱见 Zb006 定理 3.2）。

  证明复用 `Zero.Basic` 里已经过内核检查的同一组命题（那里用显式四元组
  `V4`，避免依赖 Mathlib 的矩阵库；本文件把名字挂到 Zb054 的篇号上）。
-/

import Zero.Basic

namespace Zero

/-- **Zb054 · 零 = 核（推论 1.3 的 K₄ 形式）**：`K4L v = 0` 当且仅当 `v` 的四个分量全相等。 -/
theorem zb054_k4_kernel_eq_const (v : V4) :
    K4L v = V4.zero ↔ (v.a = v.b ∧ v.b = v.c ∧ v.c = v.d) :=
  K4L_eq_zero_iff v

/-- **Zb054 · 场 = 零和超平面（定理 2.1 的 K₄ 形式）**：`v` 是 `K4L` 的 λ = 4 特征向量，
    当且仅当 `Σ v = 0`。 -/
theorem zb054_k4_eigen_four_iff (v : V4) :
    K4L v = V4.smul 4 v ↔ v.a + v.b + v.c + v.d = 0 :=
  K4L_eigen_four_iff v

/-- **Zb054 · 定理 2.1 的直接形式**：λ = 4 的模式一定落在零和超平面里。 -/
theorem zb054_k4_eigen_four_zero_sum (v : V4)
    (h : K4L v = V4.smul 4 v) : v.a + v.b + v.c + v.d = 0 :=
  eigen_four_zero_sum v h

#print axioms zb054_k4_kernel_eq_const
#print axioms zb054_k4_eigen_four_iff
#print axioms zb054_k4_eigen_four_zero_sum

end Zero
