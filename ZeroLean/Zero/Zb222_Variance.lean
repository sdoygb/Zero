import Mathlib

namespace Zero

open Real

theorem zb222_integral_cos_period (k : ℤ) :
    ∫ θ in (0:ℝ)..(2*Real.pi), Real.cos (2*(k:ℝ)*θ) = if k = 0 then 2*Real.pi else 0 := by
  by_cases hk : k = 0
  · subst hk; simp
  · have hkR : (2*(k:ℝ)) ≠ 0 := by
      have : (k:ℝ) ≠ 0 := by exact_mod_cast hk
      positivity
    rw [intervalIntegral.integral_comp_mul_left (f := Real.cos) hkR]
    have h0 : (2*(k:ℝ)) * 0 = 0 := by ring
    rw [h0, integral_cos]
    have hsin : Real.sin ((2*(k:ℝ)) * (2*Real.pi)) = 0 := by
      have h : (2*(k:ℝ)) * (2*Real.pi) = ((4*k : ℤ) : ℝ) * Real.pi := by push_cast; ring
      rw [h, Real.sin_int_mul_pi]
    simp [hsin, hk]

theorem zb222_sin_mul_sin (A B : ℝ) :
    Real.sin A * Real.sin B = (Real.cos (A - B) - Real.cos (A + B)) / 2 := by
  have h := Real.cos_sub_cos (A - B) (A + B)
  rw [show (A - B + (A + B)) / 2 = A by ring,
      show (A - B - (A + B)) / 2 = -B by ring, Real.sin_neg] at h
  linarith

theorem zb222_orthogonal_sin (a b : ℤ) :
    ∫ θ in (0:ℝ)..(2*Real.pi), Real.sin (2*(a:ℝ)*θ) * Real.sin (2*(b:ℝ)*θ)
      = Real.pi * ((if a = b then (1:ℝ) else 0) - (if a = -b then 1 else 0)) := by
  have hpt : ∀ θ : ℝ, Real.sin (2*(a:ℝ)*θ) * Real.sin (2*(b:ℝ)*θ)
      = (Real.cos (2*((a-b:ℤ):ℝ)*θ) - Real.cos (2*((a+b:ℤ):ℝ)*θ)) / 2 := by
    intro θ
    rw [zb222_sin_mul_sin]
    have e1 : 2*(a:ℝ)*θ - 2*(b:ℝ)*θ = 2*((a-b:ℤ):ℝ)*θ := by push_cast; ring
    have e2 : 2*(a:ℝ)*θ + 2*(b:ℝ)*θ = 2*((a+b:ℤ):ℝ)*θ := by push_cast; ring
    rw [e1, e2]
  simp_rw [hpt]
  rw [intervalIntegral.integral_div]
  rw [intervalIntegral.integral_sub
    (Continuous.intervalIntegrable (by fun_prop) 0 (2*Real.pi))
    (Continuous.intervalIntegrable (by fun_prop) 0 (2*Real.pi))]
  rw [zb222_integral_cos_period (a - b), zb222_integral_cos_period (a + b)]
  have h1 : a - b = 0 ↔ a = b := by omega
  have h2 : a + b = 0 ↔ a = -b := by omega
  simp only [h1, h2]
  split_ifs <;> ring

/-- 平均二层矩：`(1/2π)∫_0^{2π} (Σ c_a sin 2aθ)² = (1/2)(Σ c_a² − Σ c_a c_{-a})`。 -/
theorem zb222_avg_sin_sq (S : Finset ℤ) (c : ℤ → ℝ) (hS : ∀ a ∈ S, -a ∈ S) :
    (1/(2*Real.pi)) * ∫ θ in (0:ℝ)..(2*Real.pi),
        (∑ a ∈ S, c a * Real.sin (2*(a:ℝ)*θ))^2
      = (1/2) * ((∑ a ∈ S, (c a)^2) - ∑ a ∈ S, c a * c (-a)) := by
  have hexp : ∀ θ : ℝ, (∑ a ∈ S, c a * Real.sin (2*(a:ℝ)*θ))^2
      = ∑ a ∈ S, ∑ b ∈ S, (c a * Real.sin (2*(a:ℝ)*θ)) * (c b * Real.sin (2*(b:ℝ)*θ)) := by
    intro θ; rw [sq, Finset.sum_mul_sum]
  simp_rw [hexp]
  -- 逐项积分
  have hterm : ∀ a ∈ S,
      ∫ θ in (0:ℝ)..(2*Real.pi), ∑ b ∈ S, (c a * Real.sin (2*(a:ℝ)*θ)) * (c b * Real.sin (2*(b:ℝ)*θ))
      = ∑ b ∈ S, (c a * c b) * (Real.pi * ((if a = b then (1:ℝ) else 0) - (if a = -b then 1 else 0))) := by
    intro a ha
    rw [intervalIntegral.integral_finsetSum]
    · apply Finset.sum_congr rfl
      intro b hb
      have hfr : ∀ θ : ℝ, (c a * Real.sin (2*(a:ℝ)*θ)) * (c b * Real.sin (2*(b:ℝ)*θ))
          = (c a * c b) * (Real.sin (2*(a:ℝ)*θ) * Real.sin (2*(b:ℝ)*θ)) := by
        intro θ; ring
      simp_rw [hfr]
      rw [intervalIntegral.integral_const_mul, zb222_orthogonal_sin a b]
    · intro b hb; exact Continuous.intervalIntegrable (by fun_prop) 0 (2*Real.pi)
  rw [intervalIntegral.integral_finsetSum]
  swap
  · intro a ha; exact Continuous.intervalIntegrable (by fun_prop) 0 (2*Real.pi)
  rw [Finset.sum_congr rfl hterm]
  -- 代数化简
  have hX : ∀ a ∈ S, ∑ b ∈ S, (c a * c b) * (if a = b then (1:ℝ) else 0) = (c a)^2 := by
    intro a ha
    rw [Finset.sum_eq_single a]
    · simp
      ring
    · intro b hb hne
      have hab : a ≠ b := fun h => hne h.symm
      simp [hab]
    · intro h; exact absurd ha h
  have hY : ∀ a ∈ S, ∑ b ∈ S, (c a * c b) * (if a = -b then (1:ℝ) else 0) = c a * c (-a) := by
    intro a ha
    rw [Finset.sum_eq_single (-a)]
    · simp
    · intro b hb hne
      have h : a ≠ -b := by omega
      simp [h]
    · intro h; exact absurd (hS a ha) h
  have hkey : ∑ a ∈ S, ∑ b ∈ S,
        (c a * c b) * (Real.pi * ((if a = b then (1:ℝ) else 0) - (if a = -b then 1 else 0)))
      = Real.pi * ((∑ a ∈ S, (c a)^2) - ∑ a ∈ S, c a * c (-a)) := by
    have e : ∀ a b : ℤ,
        (c a * c b) * (Real.pi * ((if a = b then (1:ℝ) else 0) - (if a = -b then 1 else 0)))
        = Real.pi * ((c a * c b) * (if a = b then (1:ℝ) else 0))
          - Real.pi * ((c a * c b) * (if a = -b then (1:ℝ) else 0)) := by
      intro a b; ring
    simp_rw [e]
    simp_rw [Finset.sum_sub_distrib]
    simp_rw [← Finset.mul_sum]
    rw [← mul_sub, Finset.sum_congr rfl hX, Finset.sum_congr rfl hY]
  rw [hkey]
  field_simp

/-- **Zb222 · 方差等式**：`(1/2π)∫ (∂C)² = 4Σ a² x_a²`（`x` 在 `S` 上、`S` 对取反对称、`x` 偶）。 -/
theorem zb222_variance_identity (S : Finset ℤ) (x : ℤ → ℝ)
    (hS : ∀ a ∈ S, -a ∈ S) (hsym : ∀ a ∈ S, x (-a) = x a) :
    (1/(2*Real.pi)) * ∫ θ in (0:ℝ)..(2*Real.pi),
        (∑ a ∈ S, (2*(a:ℝ)) * x a * Real.sin (2*(a:ℝ)*θ))^2
      = 4 * ∑ a ∈ S, (a:ℝ)^2 * (x a)^2 := by
  have h := zb222_avg_sin_sq S (fun a => (2*(a:ℝ)) * x a) hS
  rw [h]
  have hanti : ∀ a ∈ S, ((2*(a:ℝ)) * x a) * ((2*((-a:ℤ):ℝ)) * x (-a))
      = - ((2*(a:ℝ)) * x a)^2 := by
    intro a ha
    rw [hsym a ha]
    have hcast : ((-a:ℤ):ℝ) = -(a:ℝ) := by push_cast; ring
    rw [hcast]
    ring
  have hsum : ∑ a ∈ S, ((2*(a:ℝ)) * x a) * ((2*((-a:ℤ):ℝ)) * x (-a))
      = - ∑ a ∈ S, ((2*(a:ℝ)) * x a)^2 := by
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl hanti
  rw [hsum]
  have hsq : ∑ a ∈ S, ((2*(a:ℝ)) * x a)^2 = 4 * ∑ a ∈ S, (a:ℝ)^2 * (x a)^2 := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro a ha
    ring
  rw [hsq]
  ring


end Zero
