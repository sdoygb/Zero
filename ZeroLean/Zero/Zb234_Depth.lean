/-
  Zb234（深度反例）：单边递推的机器核验。

  m_{t+1} = 1/2 + (1/4) m_t,  m_0 = 1
  ⟹ m_t = 2/3 + (1/3)(1/4)^t
  ⟹ 单边末层方差 = (1/4) m_{p-1} ≥ 1/6.
-/
import Mathlib

namespace Zero

open Real

/-- Zb234 引理 2.3 的递推显式解。 -/
theorem zb234_recurrence_solution (m : ℕ → ℝ)
    (h0 : m 0 = 1)
    (hstep : ∀ t : ℕ, m (t + 1) = 1 / 2 + (1 / 4) * m t) :
    ∀ t : ℕ, m t = 2 / 3 + (1 / 3) * (1 / 4 : ℝ) ^ t := by
  intro t
  induction t with
  | zero =>
      simp [h0]
      norm_num
  | succ t ih =>
      rw [hstep, ih, pow_succ]
      ring

/-- Zb234 推论 2.4 的标量下界：单边末层方差 ≥ 1/6（任意 p ≥ 1）。 -/
theorem zb234_single_edge_floor (p : ℕ) (hp : 1 ≤ p) :
    (1 / 6 : ℝ) + (1 / 12) * (1 / 4 : ℝ) ^ (p - 1) ≥ 1 / 6 := by
  have hterm : 0 ≤ (1 / 12 : ℝ) * (1 / 4 : ℝ) ^ (p - 1) := by positivity
  linarith

end Zero
