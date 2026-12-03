/-
  Zb045 · 层间闭环：弱闭环与第一同构定理（Lean 形式化，Batch 1）

  本条覆盖 Zb045 的：
    · 命题 1.3（弱闭环 ⟹ 单射）；
    · 定理 2.1（第一同构定理：A/ker φ ≅ ran φ）。
  定理 1.2（严格闭环 ⟺ 同构）待补。

  输入口径：φ、ψ 是**显式参数**（不是 axiom）；本篇的「闭环形式」是结构选择（I），
  给定形式后两条都是定理。
-/
import Mathlib

namespace Zero

variable {K A B : Type*} [Field K] [AddCommGroup A] [AddCommGroup B]
  [Module K A] [Module K B]

/-- **Zb045 命题 1.3（弱闭环 ⟹ 单射）.**

若只有 `ψ ∘ φ = id`（没有 `φ ∘ ψ = id`），则 `φ` 必为单射。
证明：`φ x = φ y ⟹ ψ (φ x) = ψ (φ y) ⟹ x = y`。 -/
theorem zb045_weak_closure_injective (φ : A →ₗ[K] B) (ψ : B →ₗ[K] A)
    (h : ψ.comp φ = LinearMap.id) : Function.Injective φ := by
  intro x y hxy
  have hx : ψ (φ x) = x := by
    simpa [LinearMap.comp_apply] using congrArg (fun f => f x) h
  have hy : ψ (φ y) = y := by
    simpa [LinearMap.comp_apply] using congrArg (fun f => f y) h
  have h' : ψ (φ x) = ψ (φ y) := congrArg ψ hxy
  rw [hx, hy] at h'
  exact h'

/-- **Zb045 定理 2.1（第一同构定理）**，以 `def` 形式重导出 Mathlib 的
`LinearMap.quotKerEquivRange`：`(A ⧸ ker φ) ≃ₗ[K] ran φ`。

注意：这是**定义**（data），不是命题，因此不计入定理数；本条不重复证明第一同构定理，
只把该篇的陈述固定成可引用的名字。 -/
noncomputable def zb045_quotKerEquivRange (φ : A →ₗ[K] B) :
    (A ⧸ LinearMap.ker φ) ≃ₗ[K] LinearMap.range φ :=
  LinearMap.quotKerEquivRange φ

end Zero
