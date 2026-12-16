import Mathlib
import Zero.Zb076_Conj
import Zero.Zb222_Area
import Zero.Zb222_Reach

namespace Zero

/-- 任意 ±1 词可达其排序形（`+1` 全在前）。 -/
theorem zb222Reach_sort (w : List ℤ) (hpm : ∀ x ∈ w, x = 1 ∨ x = -1) :
    zb222Reach w (List.replicate (w.count (1:ℤ)) (1:ℤ) ++ List.replicate (w.count (-1:ℤ)) (-1:ℤ)) := by
  induction w with
  | nil => simpa using zb222Reach.refl ([] : List ℤ)
  | cons x xs ih =>
      have hpm' : ∀ y ∈ xs, y = 1 ∨ y = -1 := fun y hy => hpm y (List.mem_cons_of_mem x hy)
      have hcons := zb222Reach_cons x (ih hpm')
      rcases hpm x List.mem_cons_self with hx | hx
      · subst hx
        simpa [List.count_cons_self, List.count_cons_of_ne (by norm_num : (1:ℤ) ≠ -1),
          List.replicate_succ] using hcons
      · subst hx
        have hmove : zb222Reach ((-1:ℤ) :: List.replicate (xs.count (1:ℤ)) (1:ℤ) ++ List.replicate (xs.count (-1:ℤ)) (-1:ℤ))
            (List.replicate (xs.count (1:ℤ)) (1:ℤ) ++ (-1:ℤ) :: List.replicate (xs.count (-1:ℤ)) (-1:ℤ)) :=
          zb222Reach_move_neg (xs.count (1:ℤ)) (List.replicate (xs.count (-1:ℤ)) (-1:ℤ))
        have hcomb : zb222Reach ((-1:ℤ) :: xs)
            (List.replicate (xs.count (1:ℤ)) (1:ℤ) ++ (-1:ℤ) :: List.replicate (xs.count (-1:ℤ)) (-1:ℤ)) :=
          zb222Reach_trans hcons hmove
        simpa [List.count_cons_of_ne (by norm_num : (-1:ℤ) ≠ 1), List.count_cons_self,
          List.replicate_succ] using hcomb

/-- 排序形的计数：块词。 -/
theorem zb222Reach_block (w : List ℤ) (n : ℕ) (hpm : ∀ x ∈ w, x = 1 ∨ x = -1)
    (h1 : w.count (1:ℤ) = n) (hm : w.count (-1:ℤ) = n) :
    zb222Reach w (List.replicate n (1:ℤ) ++ List.replicate n (-1:ℤ)) := by
  have h := zb222Reach_sort w hpm
  rwa [h1, hm] at h

/-- 反块词的面积是 `−n²`。 -/
theorem zb222_area_antiBlock (n : ℕ) :
    zb076Area (List.replicate n (-1:ℤ) ++ List.replicate n (1:ℤ)) = -(n:ℤ)^2 := by
  have h : (List.replicate n (1:ℤ) ++ List.replicate n (-1:ℤ)).map (fun x => -x)
      = List.replicate n (-1:ℤ) ++ List.replicate n (1:ℤ) := by simp
  rw [← h, zb076_area_neg, zb222_area_block]

/-- 重复词的计数（自身）。 -/
theorem zb222_count_replicate_self (n : ℕ) (a : ℤ) :
    (List.replicate n a).count a = n := by
  induction n with
  | zero => simp
  | succ k ih => rw [List.replicate_succ, List.count_cons_self, ih]

/-- 重复词的计数（异元素）。 -/
theorem zb222_count_replicate_ne {a b : ℤ} (h : a ≠ b) (n : ℕ) :
    (List.replicate n a).count b = 0 := by
  induction n with
  | zero => simp
  | succ k ih => rw [List.replicate_succ, List.count_cons_of_ne h, ih]

/-- 块词可达反块词。 -/
theorem zb222Reach_block_anti (n : ℕ) :
    zb222Reach (List.replicate n (1:ℤ) ++ List.replicate n (-1:ℤ))
      (List.replicate n (-1:ℤ) ++ List.replicate n (1:ℤ)) := by
  have hpm : ∀ x ∈ List.replicate n (-1:ℤ) ++ List.replicate n (1:ℤ), x = 1 ∨ x = -1 := by
    intro x hx
    rcases List.mem_append.mp hx with h | h
    · right; simpa using List.eq_of_mem_replicate h
    · left; simpa using List.eq_of_mem_replicate h
  have hsort := zb222Reach_sort _ hpm
  have hc1 : (List.replicate n (-1:ℤ) ++ List.replicate n (1:ℤ)).count (1:ℤ) = n := by
    rw [List.count_append, zb222_count_replicate_ne (by norm_num : (-1:ℤ) ≠ 1),
      zb222_count_replicate_self, Nat.zero_add]
  have hcm : (List.replicate n (-1:ℤ) ++ List.replicate n (1:ℤ)).count (-1:ℤ) = n := by
    rw [List.count_append, zb222_count_replicate_self,
      zb222_count_replicate_ne (by norm_num : (1:ℤ) ≠ -1), Nat.add_zero]
  rw [hc1, hcm] at hsort
  exact zb222Reach_symm hsort

/-- **Zb222 · 面积取遍（块词版）**：块词沿 ±2 链取遍 `[−n², n²]` 中的同奇偶值。 -/
theorem zb222_area_coverage (n : ℕ) (lam : ℤ)
    (hpar : ∃ k : ℤ, lam = (n:ℤ)^2 + 2*k)
    (hlo : -(n:ℤ)^2 ≤ lam) (hhi : lam ≤ (n:ℤ)^2) :
    ∃ w, zb222Reach (List.replicate n (1:ℤ) ++ List.replicate n (-1:ℤ)) w ∧ zb076Area w = lam := by
  have hreach := zb222Reach_block_anti n
  refine zb222_coverage_of_reach hreach lam ?_ ?_ ?_
  · obtain ⟨k, hk⟩ := hpar
    exact ⟨k, by rw [zb222_area_block]; exact hk⟩
  · rw [zb222_area_block, zb222_area_antiBlock]
    omega
  · rw [zb222_area_block, zb222_area_antiBlock]
    omega
