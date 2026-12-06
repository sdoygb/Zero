import Mathlib

namespace Zero.Zb129

/-- 有限维 Parseval：桥公式 ∫S_A = ⟨A²⟩ 的第零层。

对任意正交归一基 b 与向量 v，各基分量内积模方之和等于 ‖v‖²。
取 b 为 A 的本征基、v = A|0⟩，即得 Σ_n |⟨n|A|0⟩|² = ⟨0|A†A|0⟩。 -/
theorem zb129_sum_sq_inner_eq_norm_sq
    {ι 𝕜 E : Type*} [RCLike 𝕜] [NormedAddCommGroup E] [InnerProductSpace 𝕜 E]
    [Fintype ι] (b : OrthonormalBasis ι 𝕜 E) (v : E) :
    ∑ i, ‖inner 𝕜 (b i) v‖ ^ 2 = ‖v‖ ^ 2 :=
  b.sum_sq_norm_inner_right v

end Zero.Zb129
