/-
  Zb098 · 记录驱动不增加容量（Lean 形式化，Batch 2）

  覆盖 Zb098：
    · 定理 2.1（记录驱动不增加容量）：|(g∘f)(X)| ≤ |Y| ≤ |X|；
    · 定理 4.1（迭代封顶）：|(g∘f)^n(X)| ≤ |Y|（n ≥ 1）。

  输入口径：`f : X → Y` 与截面 `g : Y → X`（`f ∘ g = id`）是显式参数；
  容量上界不依赖 `g` 是否依赖记录 `R`。
-/
import Mathlib

namespace Zero

open Function

/-- **Zb098 定理 2.1（记录驱动不增加容量）.**

对任意 `f : X → Y` 与截面 `g`（`f ∘ g = id`），有
`|(g∘f)(X)| ≤ |Y| ≤ |X|`（有限类型，用 `Finset.image` 的基数）。 -/
theorem zb098_record_capacity {X Y : Type*} [Fintype X] [Fintype Y] [DecidableEq X] [DecidableEq Y]
    (f : X → Y) (g : Y → X) (hg : Function.RightInverse g f) :
    (Finset.univ.image (g ∘ f)).card ≤ Fintype.card Y ∧
      Fintype.card Y ≤ Fintype.card X := by
  constructor
  · calc (Finset.univ.image (g ∘ f)).card
        ≤ (Finset.univ.image g).card := by
          apply Finset.card_le_card
          intro x hx
          simp only [Finset.mem_image, Finset.mem_univ, true_and] at hx ⊢
          obtain ⟨a, rfl⟩ := hx
          exact ⟨f a, rfl⟩
      _ ≤ Fintype.card Y := Finset.card_image_le
  · exact Fintype.card_le_of_surjective f (fun y => ⟨g y, hg y⟩)

/-- **Zb098 定理 4.1（迭代封顶）.**

连做 `n+1` 轮 `g∘f`，像集仍在 `g(Y)` 内，故 `|(g∘f)^{n+1}(X)| ≤ |Y|`。 -/
theorem zb098_iterated_capacity {X Y : Type*} [Fintype X] [Fintype Y]
    [DecidableEq X] [DecidableEq Y] (f : X → Y) (g : Y → X) (n : ℕ) :
    (Finset.univ.image ((g ∘ f)^[n + 1])).card ≤ Fintype.card Y := by
  have hmem : ∀ n : ℕ, ∀ x : X, (g ∘ f)^[n + 1] x ∈ Set.range g := by
    intro n x
    induction n with
    | zero => exact ⟨f x, rfl⟩
    | succ k ih =>
        rw [Function.iterate_succ_apply']
        exact ⟨f ((g ∘ f)^[k + 1] x), rfl⟩
  calc (Finset.univ.image ((g ∘ f)^[n + 1])).card
      ≤ (Finset.univ.image g).card := by
        apply Finset.card_le_card
        intro x hx
        simp only [Finset.mem_image, Finset.mem_univ, true_and] at hx ⊢
        obtain ⟨a, rfl⟩ := hx
        exact hmem n a
    _ ≤ Fintype.card Y := Finset.card_image_le

end Zero
