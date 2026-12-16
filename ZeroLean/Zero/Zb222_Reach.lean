import Mathlib
import Zero.Zb076_Conj
import Zero.Zb222_Area

namespace Zero

def zb222SwapPM (u v : List ℤ) : Prop :=
  (∃ p q : List ℤ, u = p ++ (1:ℤ) :: (-1) :: q ∧ v = p ++ (-1) :: (1:ℤ) :: q) ∨
  (∃ p q : List ℤ, u = p ++ (-1) :: (1:ℤ) :: q ∧ v = p ++ (1:ℤ) :: (-1) :: q)

theorem zb222SwapPM_symm {u v : List ℤ} (h : zb222SwapPM u v) : zb222SwapPM v u := by
  rcases h with ⟨p, q, hu, hv⟩ | ⟨p, q, hu, hv⟩
  · exact Or.inr ⟨p, q, hv, hu⟩
  · exact Or.inl ⟨p, q, hv, hu⟩

theorem zb222SwapPM_cons (x : ℤ) {u v : List ℤ} (h : zb222SwapPM u v) :
    zb222SwapPM (x :: u) (x :: v) := by
  rcases h with ⟨p, q, hu, hv⟩ | ⟨p, q, hu, hv⟩
  · left; exact ⟨x :: p, q, by simp [hu], by simp [hv]⟩
  · right; exact ⟨x :: p, q, by simp [hu], by simp [hv]⟩

theorem zb222_swapPM_area {u v : List ℤ} (h : zb222SwapPM u v) :
    zb076Area v = zb076Area u + 2 ∨ zb076Area v = zb076Area u - 2 := by
  rcases h with ⟨p, q, hu, hv⟩ | ⟨p, q, hu, hv⟩
  · rw [hu, hv]
    have h2 := zb222_area_swap_pm p q
    right; linarith
  · rw [hu, hv]
    have h2 := zb222_area_swap_pm p q
    left; linarith

inductive zb222Reach : List ℤ → List ℤ → Prop
  | refl (u : List ℤ) : zb222Reach u u
  | step {u v w : List ℤ} : zb222Reach u v → zb222SwapPM v w → zb222Reach u w

theorem zb222Reach_trans {u v w : List ℤ} (h1 : zb222Reach u v) (h2 : zb222Reach v w) :
    zb222Reach u w := by
  induction h2 with
  | refl => exact h1
  | step hreach hstep ih =>
      rename_i mid w'
      exact zb222Reach.step ih hstep

theorem zb222Reach_cons (x : ℤ) {u v : List ℤ} (h : zb222Reach u v) :
    zb222Reach (x :: u) (x :: v) := by
  induction h with
  | refl => exact zb222Reach.refl _
  | step hreach hstep ih =>
      rename_i mid w
      exact zb222Reach.step ih (zb222SwapPM_cons x hstep)

theorem zb222Reach_symm {u v : List ℤ} (h : zb222Reach u v) : zb222Reach v u := by
  induction h with
  | refl => exact zb222Reach.refl _
  | step hreach hstep ih =>
      rename_i mid w
      exact zb222Reach_trans (zb222Reach.step (zb222Reach.refl w) (zb222SwapPM_symm hstep)) ih

/-- 把开头的 `−1` 移过 `a` 个 `+1`。 -/
theorem zb222Reach_move_neg (a : ℕ) (rest : List ℤ) :
    zb222Reach ((-1:ℤ) :: List.replicate a (1:ℤ) ++ rest)
              (List.replicate a (1:ℤ) ++ (-1:ℤ) :: rest) := by
  induction a with
  | zero => simpa using zb222Reach.refl ((-1:ℤ) :: rest)
  | succ k ih =>
      have hstep : zb222SwapPM ((-1:ℤ) :: (1:ℤ) :: (List.replicate k (1:ℤ) ++ rest))
          ((1:ℤ) :: (-1:ℤ) :: (List.replicate k (1:ℤ) ++ rest)) := by
        right
        exact ⟨[], List.replicate k (1:ℤ) ++ rest, rfl, rfl⟩
      have h1 : zb222Reach ((-1:ℤ) :: (1:ℤ) :: (List.replicate k (1:ℤ) ++ rest))
          ((1:ℤ) :: (-1:ℤ) :: (List.replicate k (1:ℤ) ++ rest)) :=
        zb222Reach.step (zb222Reach.refl _) hstep
      have h2 := zb222Reach_cons (1:ℤ) ih
      have h3 := zb222Reach_trans h1 h2
      -- 端点改写
      simpa [List.replicate_succ, List.cons_append] using h3

theorem zb222_reach_parity {u v : List ℤ} (h : zb222Reach u v) :
    ∃ k : ℤ, zb076Area v = zb076Area u + 2*k := by
  induction h with
  | refl => exact ⟨0, by ring⟩
  | step hreach hstep ih =>
      rename_i mid w
      obtain ⟨k, hk⟩ := ih
      rcases zb222_swapPM_area hstep with h2 | h2
      · exact ⟨k+1, by linarith⟩
      · exact ⟨k-1, by linarith⟩

theorem zb222_coverage_of_reach {u v : List ℤ} (h : zb222Reach u v) :
    ∀ lam : ℤ, (∃ k : ℤ, lam = zb076Area u + 2*k) →
      min (zb076Area u) (zb076Area v) ≤ lam → lam ≤ max (zb076Area u) (zb076Area v) →
      ∃ w, zb222Reach u w ∧ zb076Area w = lam := by
  induction h with
  | refl =>
      intro lam hpar hlo hhi
      exact ⟨u, zb222Reach.refl u, by omega⟩
  | step hreach hstep ih =>
      rename_i mid w
      intro lam hpar hlo hhi
      obtain ⟨k, hk⟩ := hpar
      obtain ⟨j, hj⟩ := zb222_reach_parity hreach
      rcases zb222_swapPM_area hstep with h2 | h2
      · by_cases hup : lam ≤ max (zb076Area u) (zb076Area mid)
        · have hlo' : min (zb076Area u) (zb076Area mid) ≤ lam := by omega
          exact ih lam ⟨k, hk⟩ hlo' hup
        · have hup' : max (zb076Area u) (zb076Area mid) < lam := not_le.mp hup
          exact ⟨w, zb222Reach.step hreach hstep, by omega⟩
      · by_cases hdown : min (zb076Area u) (zb076Area mid) ≤ lam
        · have hhi' : lam ≤ max (zb076Area u) (zb076Area mid) := by omega
          exact ih lam ⟨k, hk⟩ hdown hhi'
        · have hdown' : lam < min (zb076Area u) (zb076Area mid) := not_le.mp hdown
          exact ⟨w, zb222Reach.step hreach hstep, by omega⟩
