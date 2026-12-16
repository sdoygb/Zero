/-
  Zb236（PL 失效）：一维逻辑核验。

  若 PL 不等式 (f')² ≥ 2μ(f* − f) 对所有 x 成立，且存在驻点 x0
  （f'(x0)=0）满足 f(x0) < f*，则矛盾。
-/
import Mathlib

namespace Zero

open Real

/-- Zb236 引理 1.1 的一维标量版本。 -/
theorem zb236_pl_fail_1d (f : ℝ → ℝ) (fstar μ x0 : ℝ) (hμ : 0 < μ)
    (hPL : ∀ x : ℝ, (deriv f x) ^ 2 ≥ 2 * μ * (fstar - f x))
    (hcrit : deriv f x0 = 0) (hsub : f x0 < fstar) : False := by
  have h := hPL x0
  rw [hcrit] at h
  have hpos : 0 < 2 * μ * (fstar - f x0) := by nlinarith
  norm_num at h
  linarith

end Zero
