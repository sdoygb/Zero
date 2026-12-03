/-
  Zb081 · 链序的理想 = 初始段（Lean 形式化，Batch 2）

  覆盖 Zb081 定理 2.1 的一半：链（有限线性序）上的**下集**恰是初始段 `Iio a` 或全集。
  上集（滤子）由补集对偶得到（对偶部分见 Zb077 定理 1.4 的形式化）。
-/
import Mathlib

namespace Zero

/-- **Zb081 定理 2.1（链序的下集 = 初始段）.**

设 `P` 是有限线性序。`s : Set P` 是下集，当且仅当它是某个初始段 `Set.Iio a` 或全集。
证明：若 `s` 不是全集，取补集的最小元 `a`；下集性给出 `s = Iio a`。 -/
theorem zb081_chain_lowerSet_iff {P : Type*} [Fintype P] [LinearOrder P]
    (s : Set P) :
    IsLowerSet s ↔ s = Set.univ ∨ ∃ a : P, s = Set.Iio a := by
  constructor
  · intro hs
    by_cases huniv : s = Set.univ
    · exact Or.inl huniv
    · classical
      have hne : ∃ x, x ∉ s := by
        by_contra h
        apply huniv
        rw [Set.eq_univ_iff_forall]
        intro x
        by_contra hx
        exact h ⟨x, hx⟩
      let t : Finset P := Finset.univ.filter (fun x => x ∉ s)
      have ht : t.Nonempty := by
        obtain ⟨x, hx⟩ := hne
        exact ⟨x, by simp [t, hx]⟩
      let a : P := t.min' ht
      have ha_mem : a ∉ s := by
        have h : a ∈ t := Finset.min'_mem t ht
        simpa [t] using h
      have ha_min : ∀ x, x ∉ s → a ≤ x := by
        intro x hx
        have hx' : x ∈ t := by simp [t, hx]
        exact Finset.min'_le t x hx'
      refine Or.inr ⟨a, ?_⟩
      ext x
      constructor
      · intro hx
        have hxa : x ≠ a := by
          intro h
          exact ha_mem (h ▸ hx)
        have hle : x ≤ a := by
          by_contra hlt
          have hax : a < x := lt_of_not_ge hlt
          exact ha_mem (hs hax.le hx)
        exact lt_of_le_of_ne hle hxa
      · intro hx
        by_contra hxs
        exact (not_lt_of_ge (ha_min x hxs)) hx
  · rintro (huniv | ⟨a, hIio⟩)
    · subst huniv
      intro x y _ _
      simp
    · subst hIio
      intro x y hxy hx
      exact lt_of_le_of_lt hxy hx

end Zero
