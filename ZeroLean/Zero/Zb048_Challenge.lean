/-
  Zb048「陈述钉住」试点的证明侧。

  本文件只做一件事：给出 `Zero.Challenge.Claim_three_perfect_matchings` 的项。
  陈述内容由 `Zero/Challenge/Zb048.lean` 定死（只 import Mathlib、不含证明），
  本文件没有可改的定义 —— 只能提供项，改不了意思。

  证明结构（与 Zb048 正文的枚举降维同一手法）：
    · 完美匹配的每条边都是二元子集，故整个匹配落在 6 条边里；
    · 于是 65536 个候选降到 6 条边的 64 个子集；
    · 最后一步 `decide` 在 64 个候选上枚举。
-/

import Zero.Challenge.Zb048

namespace Zero

open Zero.Challenge

/-- K₄ 的 6 条边，显式列出。 -/
def zb048Edges6 : Finset (Finset (Fin 4)) :=
  {Edge4 0 1, Edge4 0 2, Edge4 0 3, Edge4 1 2, Edge4 1 3, Edge4 2 3}

/-- 二元子集恰好是这 6 条边。 -/
theorem zb048_all_edges_eq :
    (Finset.univ.filter (fun e : Finset (Fin 4) => e.card = 2)) = zb048Edges6 := by
  decide

/-- 完美匹配的每条边都是这 6 条边之一。 -/
theorem zb048_perfect_subset_edges6 {M : Finset (Finset (Fin 4))}
    (hM : IsPerfectMatching4 M) : M ⊆ zb048Edges6 := by
  intro e he
  have hedge : e.card = 2 := hM.2.1 e he
  have hmem : e ∈ Finset.univ.filter (fun e : Finset (Fin 4) => e.card = 2) := by
    simp [hedge]
  rwa [zb048_all_edges_eq] at hmem

/-- 候选可以从全体降到 6 条边的幂集。 -/
theorem zb048_candidates_eq :
    (Finset.univ.filter IsPerfectMatching4)
      = (zb048Edges6.powerset.filter IsPerfectMatching4) := by
  ext M
  simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_powerset]
  constructor
  · intro hM
    exact ⟨zb048_perfect_subset_edges6 hM, hM⟩
  · intro h
    exact h.2

/-- **Zb048 · 恰有三个完美匹配（陈述钉住版）**：恰有 `M1, M2, M3`。 -/
theorem zb048_three_perfect_matchings_pinned :
    Claim_three_perfect_matchings := by
  unfold Claim_three_perfect_matchings
  rw [zb048_candidates_eq]
  unfold IsPerfectMatching4 M1 M2 M3 Edge4 zb048Edges6
  decide

#print axioms zb048_three_perfect_matchings_pinned

end Zero
