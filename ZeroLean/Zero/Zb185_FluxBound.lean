import Mathlib

/-!
Zb185 的 Lean 账：漂移波通量诊断量的界。

对象：有限格点上的密度扰动 `n` 与势的 y 导数 `f = ∂_y φ`，
通量 `Γ = -∑ n_i f_i`（连续情形的离散对应）。
本文件只证**诊断量的界**（Cauchy–Schwarz），不是 HW 动力学方程的解。
-/

namespace Zero

open Finset

/-- Zb185：通量的平方满足 Cauchy–Schwarz 界。
`(∑ n_i f_i)^2 ≤ (∑ n_i^2)(∑ f_i^2)`。 -/
theorem zb185_flux_sq_bound {ι : Type*} [Fintype ι] (n f : ι → ℝ) :
    (∑ i, n i * f i) ^ 2 ≤ (∑ i, n i ^ 2) * (∑ i, f i ^ 2) :=
  Finset.sum_mul_sq_le_sq_mul_sq Finset.univ n f

/-- Zb185：通量的绝对值不超过两个 L² 范数之积（取平方根）。 -/
theorem zb185_flux_abs_bound {ι : Type*} [Fintype ι] (n f : ι → ℝ) :
    |∑ i, n i * f i| ≤ Real.sqrt (∑ i, n i ^ 2) * Real.sqrt (∑ i, f i ^ 2) := by
  have h := zb185_flux_sq_bound n f
  have hn : 0 ≤ ∑ i, n i ^ 2 := by positivity
  have hf : 0 ≤ ∑ i, f i ^ 2 := by positivity
  have hsq : (∑ i, n i * f i) ^ 2 ≤
      (Real.sqrt (∑ i, n i ^ 2) * Real.sqrt (∑ i, f i ^ 2)) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt hn, Real.sq_sqrt hf]
    exact h
  calc
    |∑ i, n i * f i| = Real.sqrt ((∑ i, n i * f i) ^ 2) := by
      rw [Real.sqrt_sq_eq_abs]
    _ ≤ Real.sqrt ((Real.sqrt (∑ i, n i ^ 2) * Real.sqrt (∑ i, f i ^ 2)) ^ 2) :=
      Real.sqrt_le_sqrt hsq
    _ = Real.sqrt (∑ i, n i ^ 2) * Real.sqrt (∑ i, f i ^ 2) := by
      rw [Real.sqrt_sq (by positivity)]

end Zero
