/-
  Zb048「陈述钉住」试点的 Challenge 侧。

  本文件**只 import Mathlib**，不含任何证明。定义与陈述按 Zb048 正文写出；
  证明文件 `Zero/Zb048_Challenge.lean` 只能给出 `Claim_three_perfect_matchings`
  这一 `Prop` 的项 —— 它改不了这里的定义，于是改不了定理的意思。

  动机：`scripts/check.py` 的三条守则（R1 禁 sorryAx / R2 公理白名单 /
  R3 定理名对篇号）**结构上不检查「陈述是否就是正文那句话」**。把定义放宽
  （例如 `IsPerfectMatching4 := True`），证明照样通过 R1–R3 且依赖清单最干净。
  把陈述钉在一个不含证明的文件里，是补这条的口径。
-/

import Mathlib

namespace Zero.Challenge

/-- K₄ 的一条边：二元子集。 -/
def Edge4 (a b : Fin 4) : Finset (Fin 4) := {a, b}

/-- 完美匹配：两条互不相交、覆盖全部四点的边。 -/
def IsPerfectMatching4 (M : Finset (Finset (Fin 4))) : Prop :=
  M.card = 2 ∧
    (∀ e ∈ M, e.card = 2) ∧
    (∀ e1 ∈ M, ∀ e2 ∈ M, e1 ≠ e2 → Disjoint e1 e2) ∧
    (∀ v : Fin 4, ∃ e ∈ M, v ∈ e)

instance decIsPerfectMatching4 (M : Finset (Finset (Fin 4))) :
    Decidable (IsPerfectMatching4 M) := by
  unfold IsPerfectMatching4
  infer_instance

/-- 三个候选匹配。 -/
def M1 : Finset (Finset (Fin 4)) := {Edge4 0 1, Edge4 2 3}
def M2 : Finset (Finset (Fin 4)) := {Edge4 0 2, Edge4 1 3}
def M3 : Finset (Finset (Fin 4)) := {Edge4 0 3, Edge4 1 2}

/-- **被钉住的陈述**：K₄ 恰有三个完美匹配，且就是 `M1, M2, M3`。 -/
def Claim_three_perfect_matchings : Prop :=
  (Finset.univ.filter IsPerfectMatching4) =
    ({M1, M2, M3} : Finset (Finset (Finset (Fin 4))))

end Zero.Challenge
