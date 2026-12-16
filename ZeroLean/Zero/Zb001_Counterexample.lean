/-
  Zb001 · 实验 A 的四元素反例（Lean 形式化）

  显式模型：E = {e0,e1,e2,e3}，†：e0↔e1、e2↔e3；
  部分复合取路径值，定义域为 8 对（见 `comp`）。
  验证：A2（对合、无不动点）、A5（e∘e† 有定义）、A4（反变相容）、
  A3（结合律，按路径延拓）全部成立；但 ∼s 非传递。
  故「端点关系是等价关系」中的传递性不能由其余结构条件推出。
-/
import Zero.Z0

namespace Zero
namespace Z0

/-- 四元素事件类型。 -/
inductive Ev where
  | e0 | e1 | e2 | e3
  deriving DecidableEq, Repr

/-- 手工 `Fintype`（deriving 的 `enumList` 在本版 Mathlib 下类型不匹配）。 -/
instance : Fintype Ev :=
  Fintype.ofList [Ev.e0, Ev.e1, Ev.e2, Ev.e3] (by
    intro x
    cases x <;> simp)

/-- 反向对合：e0↔e1、e2↔e3。 -/
def dag : Ev → Ev
  | .e0 => .e1
  | .e1 => .e0
  | .e2 => .e3
  | .e3 => .e2

/-- 部分复合，取路径值；未列出的对为未定义。 -/
def comp : Ev → Ev → Option (List Ev)
  | .e0, .e1 => some [.e0, .e1]
  | .e1, .e0 => some [.e1, .e0]
  | .e2, .e3 => some [.e2, .e3]
  | .e3, .e2 => some [.e3, .e2]
  | .e0, .e3 => some [.e0, .e3]
  | .e2, .e1 => some [.e2, .e1]
  | .e2, .e0 => some [.e2, .e0]
  | .e1, .e3 => some [.e1, .e3]
  | _, _ => none

/-- 路径在右侧接一个事件：`(w)∘g`。 -/
def compWord (comp : Ev → Ev → Option (List Ev)) : List Ev → Ev → Option (List Ev)
  | [], _ => none
  | [e], g => comp e g
  | e :: rest, g => (compWord comp rest g).map (fun w => e :: w)

/-- 事件在左侧接一条路径：`e∘(w)`。 -/
def compEvent (comp : Ev → Ev → Option (List Ev)) (e : Ev) : List Ev → Option (List Ev)
  | [] => none
  | f :: rest => (comp e f).map (fun w => w ++ rest)

/-- 其余结构条件：对合、无不动点、A5、反变相容、结合律（路径延拓）。 -/
def OtherAxioms (dag : Ev → Ev) (comp : Ev → Ev → Option (List Ev)) : Prop :=
  (∀ e, dag (dag e) = e) ∧
  (∀ e, dag e ≠ e) ∧
  (∀ e, (comp e (dag e)).isSome) ∧
  (∀ e f, comp (dag f) (dag e) = (comp e f).map (fun w => (w.map dag).reverse)) ∧
  (∀ e f g, (comp e f).bind (fun w => compWord comp w g)
            = (comp f g).bind (fun w => compEvent comp e w))

/-- 端点关系：`e ∼s f ⟺ e∘f† 有定义`。 -/
def simS (dag : Ev → Ev) (comp : Ev → Ev → Option (List Ev)) (e f : Ev) : Prop :=
  (comp e (dag f)).isSome

/-- 模型满足其余全部结构条件（逐条枚举）。 -/
theorem zb001_counterexample_other_axioms : OtherAxioms dag comp := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro e; cases e <;> rfl
  · intro e; cases e <;> decide
  · intro e; cases e <;> rfl
  · intro e f; cases e <;> cases f <;> rfl
  · intro e f g; cases e <;> cases f <;> cases g <;> rfl

/-- 非传递见证：e0 ∼s e2、e2 ∼s e1，但 e0 ≁s e1。 -/
theorem zb001_counterexample_witness :
    simS dag comp .e0 .e2 ∧ simS dag comp .e2 .e1 ∧ ¬ simS dag comp .e0 .e1 := by
  simp [simS, dag, comp]

/-- **独立性**：不存在从其余结构条件推出 ∼s 传递性的推导。
    反例：上述四元素模型。 -/
theorem zb001_counterexample_transitivity_not_derivable :
    ¬ (∀ (dag : Ev → Ev) (comp : Ev → Ev → Option (List Ev)),
        OtherAxioms dag comp →
        ∀ e f g, simS dag comp e f → simS dag comp f g → simS dag comp e g) := by
  intro h
  have hw := zb001_counterexample_witness
  exact hw.2.2 (h dag comp zb001_counterexample_other_axioms .e0 .e2 .e1 hw.1 hw.2.1)

end Z0
end Zero
