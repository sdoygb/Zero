/-
  Zb224（贫瘠高原）：谱夹逼的机器核验（标签相位族）。

  定理：对整数频率的相位族 C(θ) = Σ_a x_a cos(2aθ)（x_{-a}=x_a, x_0=0），
    (1/2π)∫ C²   = Σ_a x_a²                 （谱功率）
    (1/2π)∫ (C')² = 4 Σ_a a² x_a²            （导数谱功率）
  故 d_lo² (1/2π)∫C² ≤ (1/2π)∫(C')² ≤ d_hi² (1/2π)∫C²（频率在 [d_lo,d_hi] 内）。

  用途：把「BP ⟺ 代价对参数指数平坦」与「频率因子」分开，是浅层 QAOA 无 BP 的精确框架。
-/
import Mathlib
import Zero.Zb222_Variance

namespace Zero

open Real

/-- cos 的积化和差。 -/
theorem zb224_cos_mul_cos (A B : ℝ) :
    Real.cos A * Real.cos B = (Real.cos (A - B) + Real.cos (A + B)) / 2 := by
  have h1 := Real.cos_sub A B
  have h2 := Real.cos_add A B
  linarith

/-- cos 的正交性：`∫_0^{2π} cos 2aθ cos 2bθ = π(δ_ab + δ_{a,-b})`。 -/
theorem zb224_orthogonal_cos (a b : ℤ) :
    ∫ θ in (0:ℝ)..(2*Real.pi), Real.cos (2*(a:ℝ)*θ) * Real.cos (2*(b:ℝ)*θ)
      = Real.pi * ((if a = b then (1:ℝ) else 0) + (if a = -b then 1 else 0)) := by
  have hpt : ∀ θ : ℝ, Real.cos (2*(a:ℝ)*θ) * Real.cos (2*(b:ℝ)*θ)
      = (Real.cos (2*((a-b:ℤ):ℝ)*θ) + Real.cos (2*((a+b:ℤ):ℝ)*θ)) / 2 := by
    intro θ
    rw [zb224_cos_mul_cos]
    have e1 : 2*(a:ℝ)*θ - 2*(b:ℝ)*θ = 2*((a-b:ℤ):ℝ)*θ := by push_cast; ring
    have e2 : 2*(a:ℝ)*θ + 2*(b:ℝ)*θ = 2*((a+b:ℤ):ℝ)*θ := by push_cast; ring
    rw [e1, e2]
  simp_rw [hpt]
  rw [intervalIntegral.integral_div]
  rw [intervalIntegral.integral_add
    (Continuous.intervalIntegrable (by fun_prop) 0 (2*Real.pi))
    (Continuous.intervalIntegrable (by fun_prop) 0 (2*Real.pi))]
  rw [zb222_integral_cos_period (a - b), zb222_integral_cos_period (a + b)]
  have h1 : a - b = 0 ↔ a = b := by omega
  have h2 : a + b = 0 ↔ a = -b := by omega
  simp only [h1, h2]
  split_ifs <;> ring

/-- 余弦族的平均平方：`(1/2π)∫ (Σ x_a cos 2aθ)² = (1/2)(Σ x_a² + Σ x_a x_{-a})`。 -/
theorem zb224_avg_cos_sq (S : Finset ℤ) (x : ℤ → ℝ) (hS : ∀ a ∈ S, -a ∈ S) :
    (1/(2*Real.pi)) * ∫ θ in (0:ℝ)..(2*Real.pi),
        (∑ a ∈ S, x a * Real.cos (2*(a:ℝ)*θ))^2
      = (1/2) * ((∑ a ∈ S, (x a)^2) + ∑ a ∈ S, x a * x (-a)) := by
  have hexp : ∀ θ : ℝ, (∑ a ∈ S, x a * Real.cos (2*(a:ℝ)*θ))^2
      = ∑ a ∈ S, ∑ b ∈ S, (x a * Real.cos (2*(a:ℝ)*θ)) * (x b * Real.cos (2*(b:ℝ)*θ)) := by
    intro θ; rw [sq, Finset.sum_mul_sum]
  simp_rw [hexp]
  have hterm : ∀ a ∈ S,
      ∫ θ in (0:ℝ)..(2*Real.pi), ∑ b ∈ S, (x a * Real.cos (2*(a:ℝ)*θ)) * (x b * Real.cos (2*(b:ℝ)*θ))
      = ∑ b ∈ S, (x a * x b) * (Real.pi * ((if a = b then (1:ℝ) else 0) + (if a = -b then 1 else 0))) := by
    intro a ha
    rw [intervalIntegral.integral_finsetSum]
    · apply Finset.sum_congr rfl
      intro b hb
      have hfr : ∀ θ : ℝ, (x a * Real.cos (2*(a:ℝ)*θ)) * (x b * Real.cos (2*(b:ℝ)*θ))
          = (x a * x b) * (Real.cos (2*(a:ℝ)*θ) * Real.cos (2*(b:ℝ)*θ)) := by
        intro θ; ring
      simp_rw [hfr]
      rw [intervalIntegral.integral_const_mul, zb224_orthogonal_cos a b]
    · intro b hb; exact Continuous.intervalIntegrable (by fun_prop) 0 (2*Real.pi)
  rw [intervalIntegral.integral_finsetSum]
  swap
  · intro a ha; exact Continuous.intervalIntegrable (by fun_prop) 0 (2*Real.pi)
  rw [Finset.sum_congr rfl hterm]
  have hX : ∀ a ∈ S, ∑ b ∈ S, (x a * x b) * (if a = b then (1:ℝ) else 0) = (x a)^2 := by
    intro a ha
    rw [Finset.sum_eq_single a]
    · simp
      ring
    · intro b hb hne
      have hab : a ≠ b := fun h => hne h.symm
      simp [hab]
    · intro h; exact absurd ha h
  have hY : ∀ a ∈ S, ∑ b ∈ S, (x a * x b) * (if a = -b then (1:ℝ) else 0) = x a * x (-a) := by
    intro a ha
    rw [Finset.sum_eq_single (-a)]
    · simp
    · intro b hb hne
      have h : a ≠ -b := by omega
      simp [h]
    · intro h; exact absurd (hS a ha) h
  have hkey : ∑ a ∈ S, ∑ b ∈ S,
        (x a * x b) * (Real.pi * ((if a = b then (1:ℝ) else 0) + (if a = -b then 1 else 0)))
      = Real.pi * ((∑ a ∈ S, (x a)^2) + ∑ a ∈ S, x a * x (-a)) := by
    have e : ∀ a b : ℤ,
        (x a * x b) * (Real.pi * ((if a = b then (1:ℝ) else 0) + (if a = -b then 1 else 0)))
        = Real.pi * ((x a * x b) * (if a = b then (1:ℝ) else 0))
          + Real.pi * ((x a * x b) * (if a = -b then (1:ℝ) else 0)) := by
      intro a b; ring
    simp_rw [e]
    simp_rw [Finset.sum_add_distrib]
    simp_rw [← Finset.mul_sum]
    rw [← mul_add, Finset.sum_congr rfl hX, Finset.sum_congr rfl hY]
  rw [hkey]
  field_simp

/-- 导数族的平均平方（sin 版）：`(1/2π)∫ (Σ -2a x_a sin 2aθ)² = 4 Σ a² x_a²`。 -/
theorem zb224_deriv_var (S : Finset ℤ) (x : ℤ → ℝ) (hS : ∀ a ∈ S, -a ∈ S)
    (hsym : ∀ a ∈ S, x (-a) = x a) :
    (1/(2*Real.pi)) * ∫ θ in (0:ℝ)..(2*Real.pi),
        (∑ a ∈ S, (-2*(a:ℝ)*x a) * Real.sin (2*(a:ℝ)*θ))^2
      = 4 * ∑ a ∈ S, (a:ℝ)^2 * (x a)^2 := by
  have h := zb222_avg_sin_sq S (fun a => -2*(a:ℝ)*x a) hS
  rw [h]
  have e1 : (∑ a ∈ S, ((-2*(a:ℝ)*x a))^2) = 4 * ∑ a ∈ S, (a:ℝ)^2 * (x a)^2 := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro a ha; ring
  have e2 : (∑ a ∈ S, (-2*(a:ℝ)*x a) * (-2*((-a:ℤ):ℝ)*x (-a)))
      = -(4 * ∑ a ∈ S, (a:ℝ)^2 * (x a)^2) := by
    rw [Finset.mul_sum]
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro a ha
    rw [hsym a ha]
    have hcast : ((-a:ℤ):ℝ) = -(a:ℝ) := by push_cast; ring
    rw [hcast]
    ring
  rw [e1, e2]
  ring

/-- 谱夹逼（系数形式）：频率在 `[dlo,dhi]` 内的实谱，`dlo² ≤ Σa²x²/Σx² ≤ dhi²`
（等价地 `4dlo² Var[C] ≤ Var[C'] ≤ 4dhi² Var[C]`）。 -/
theorem zb224_spectral_sandwich_coeff (S : Finset ℤ) (x : ℤ → ℝ)
    {dlo dhi : ℕ} (hlo : ∀ a ∈ S, (dlo : ℤ) ≤ |a|) (hhi : ∀ a ∈ S, |a| ≤ (dhi : ℤ)) :
    ((dlo : ℝ)^2) * (∑ a ∈ S, (x a)^2) ≤ ∑ a ∈ S, (a : ℝ)^2 * (x a)^2
      ∧ ∑ a ∈ S, (a : ℝ)^2 * (x a)^2 ≤ ((dhi : ℝ)^2) * (∑ a ∈ S, (x a)^2) := by
  have hlo' : ∀ a ∈ S, (dlo:ℝ)^2 ≤ (a:ℝ)^2 := by
    intro a ha
    rw [sq_le_sq]
    have h1 : ((dlo:ℤ):ℝ) ≤ |(a:ℝ)| := by exact_mod_cast hlo a ha
    rw [abs_of_nonneg (show (0:ℝ) ≤ (dlo:ℝ) by positivity)]
    exact h1
  have hhi' : ∀ a ∈ S, (a:ℝ)^2 ≤ (dhi:ℝ)^2 := by
    intro a ha
    rw [sq_le_sq]
    have h1 : |(a:ℝ)| ≤ ((dhi:ℤ):ℝ) := by exact_mod_cast hhi a ha
    rw [abs_of_nonneg (show (0:ℝ) ≤ (dhi:ℝ) by positivity)]
    exact h1
  have hterm1 : ∀ a ∈ S, (dlo:ℝ)^2 * (x a)^2 ≤ (a:ℝ)^2 * (x a)^2 := by
    intro a ha
    exact mul_le_mul_of_nonneg_right (hlo' a ha) (sq_nonneg _)
  have hterm2 : ∀ a ∈ S, (a:ℝ)^2 * (x a)^2 ≤ (dhi:ℝ)^2 * (x a)^2 := by
    intro a ha
    exact mul_le_mul_of_nonneg_right (hhi' a ha) (sq_nonneg _)
  constructor
  · rw [Finset.mul_sum]
    exact Finset.sum_le_sum hterm1
  · rw [Finset.mul_sum]
    exact Finset.sum_le_sum hterm2

/-- 谱夹逼（积分形式）：把 `zb224_avg_cos_sq` 与 `zb224_deriv_var` 代入系数夹逼。
`4 dlo² Var[C] ≤ Var[C'] ≤ 4 dhi² Var[C]`（`Var[C]=(1/2π)∫C²`，`Var[C']=(1/2π)∫(C')²`）。 -/
theorem zb224_spectral_sandwich (S : Finset ℤ) (x : ℤ → ℝ) (hS : ∀ a ∈ S, -a ∈ S)
    (hsym : ∀ a ∈ S, x (-a) = x a) {dlo dhi : ℕ}
    (hlo : ∀ a ∈ S, (dlo : ℤ) ≤ |a|) (hhi : ∀ a ∈ S, |a| ≤ (dhi : ℤ)) :
    4 * ((dlo : ℝ)^2) * ((1/(2*Real.pi)) * ∫ θ in (0:ℝ)..(2*Real.pi),
        (∑ a ∈ S, x a * Real.cos (2*(a:ℝ)*θ))^2)
      ≤ (1/(2*Real.pi)) * ∫ θ in (0:ℝ)..(2*Real.pi),
        (∑ a ∈ S, (-2*(a:ℝ)*x a) * Real.sin (2*(a:ℝ)*θ))^2
    ∧ (1/(2*Real.pi)) * ∫ θ in (0:ℝ)..(2*Real.pi),
        (∑ a ∈ S, (-2*(a:ℝ)*x a) * Real.sin (2*(a:ℝ)*θ))^2
      ≤ 4 * ((dhi : ℝ)^2) * ((1/(2*Real.pi)) * ∫ θ in (0:ℝ)..(2*Real.pi),
        (∑ a ∈ S, x a * Real.cos (2*(a:ℝ)*θ))^2) := by
  have hC := zb224_avg_cos_sq S x hS
  have hD := zb224_deriv_var S x hS hsym
  rw [hC, hD]
  have hs : (∑ a ∈ S, x a * x (-a)) = ∑ a ∈ S, (x a)^2 := by
    apply Finset.sum_congr rfl
    intro a ha
    rw [hsym a ha]
    ring
  rw [hs]
  have e : (1/2) * ((∑ a ∈ S, (x a)^2) + ∑ a ∈ S, (x a)^2) = ∑ a ∈ S, (x a)^2 := by ring
  rw [e]
  constructor
  · nlinarith [(zb224_spectral_sandwich_coeff S x hlo hhi).1]
  · nlinarith [(zb224_spectral_sandwich_coeff S x hlo hhi).2]

end Zero
