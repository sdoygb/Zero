/-
  Zb001 · 整数链：边界算子、望远镜定理与守恒（机器核验）

  一步 (u,v) 的边界是 e_v − e_u；词的边界逐步相加。
  对可复合词：边界＝终点减起点；总量守恒；闭合 ⟺ 首尾同点。
-/
import Zero.Z0

open scoped BigOperators

namespace Zero
namespace Z0

universe u
variable {V : Type u} [Fintype V] [DecidableEq V]

/-- 一步的边界：`(u,v) ↦ e_v − e_u`。 -/
def stepB (e : Move V) : V → ℤ :=
  fun x => (if x = e.2 then (1 : ℤ) else 0) - (if x = e.1 then (1 : ℤ) else 0)

/-- 列表的边界：逐步求和。 -/
def bdry : List (Move V) → V → ℤ
  | [], _ => 0
  | e :: r, x => stepB e x + bdry r x

/-- 可复合：相邻步的终点＝下一步的起点。 -/
def Comp : List (Move V) → Prop
  | [] => True
  | [_] => True
  | e :: f :: r => e.2 = f.1 ∧ Comp (f :: r)

/-- 词的起点。 -/
def firstSrc : List (Move V) → Option V
  | [] => none
  | (u, _) :: _ => some u

/-- 累加器版的终点。 -/
def lastTgtAux : Option V → List (Move V) → Option V
  | acc, [] => acc
  | _, (_, v) :: r => lastTgtAux (some v) r

/-- 词的终点。 -/
def lastTgt (w : List (Move V)) : Option V := lastTgtAux none w

lemma lastTgt_cons_cons (e f : Move V) (r : List (Move V)) :
    lastTgt (e :: f :: r) = lastTgt (f :: r) := rfl

/-- 非空列表的终点是某个顶点。 -/
lemma lastTgt_isSome : ∀ w : List (Move V), w ≠ [] → ∃ v, lastTgt w = some v
  | [], h => (h rfl).elim
  | [_], _ => ⟨_, rfl⟩
  | e :: f :: r, _ => by
      rw [lastTgt_cons_cons]
      exact lastTgt_isSome (f :: r) (by simp)

/-- **望远镜定理（逐点）**：可复合词的边界＝终点减起点。 -/
theorem zb001_chain_telescope : ∀ (w : List (Move V)), Comp w → ∀ x : V,
    bdry w x = (if some x = lastTgt w then (1 : ℤ) else 0)
      - (if some x = firstSrc w then (1 : ℤ) else 0)
  | [], _, x => by simp [bdry, firstSrc, lastTgt, lastTgtAux]
  | [_], _, x => by simp [bdry, stepB, firstSrc, lastTgt, lastTgtAux]
  | e :: f :: r, h, x => by
      obtain ⟨hef, hcomp⟩ := h
      have hih := zb001_chain_telescope (f :: r) hcomp x
      change (if x = e.2 then (1 : ℤ) else 0) - (if x = e.1 then (1 : ℤ) else 0)
        + bdry (f :: r) x = _
      rw [hih]
      rw [hef]
      rw [lastTgt_cons_cons]
      simp only [firstSrc, Option.some.injEq]
      ring

/-- **守恒**：任何链的边界总量为零。 -/
theorem zb001_chain_conservation (w : List (Move V)) :
    (∑ x : V, bdry w x) = 0 := by
  induction w with
  | nil => simp [bdry]
  | cons e r ih =>
      simp only [bdry, stepB]
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ih]
      simp

/-- **闭合 ⟺ 边界为零**：可复合词的边界恒为零当且仅当首尾同点。 -/
theorem zb001_chain_closed_iff (w : List (Move V)) (h : Comp w) (u v : V)
    (hu : firstSrc w = some u) (hv : lastTgt w = some v) :
    bdry w = 0 ↔ u = v := by
  constructor
  · intro h0
    have hpt : bdry w v = 0 := by rw [h0]; rfl
    rw [zb001_chain_telescope w h v, hu, hv] at hpt
    simp at hpt
    by_cases hc : v = u
    · exact hc.symm
    · rw [if_neg hc] at hpt
      omega
  · intro huv
    funext x
    rw [zb001_chain_telescope w h x, hu, hv, huv]
    simp

end Z0
end Zero
