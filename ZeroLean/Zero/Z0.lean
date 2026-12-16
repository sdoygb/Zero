/-
  Z₀ —— 物理层三条约束的算学载体（方向·流、分支、有限与保能）

  现 Zb001 里这三条不是公理：方向与补偿是定义 1.2 与命题 1.5，分支集与等权是
  定义 1.4、定义 6.3 与命题 6.4，有限与保能是各篇的具名条件（C，见 Zb008、Zb054、
  Zb218）。本文件把这五件载体写成 Lean 里的**五个根**，并把由它们推出的定理证出来。

  ## 三条约束在 Lean 里登记成什么

  | 约束 | 正文位置 | Lean 里的根 | 命题形式（定理） |
  |:--|:--|:--|:--|
  | 方向·流 | Zb001 定义 1.2、命题 1.5 | `Zero.Z0.Sign`、`Zero.Z0.Move` | `zb001_zero_is_quotient`、`zb001_closing_identity` |
  | 分支 | Zb001 定义 1.4、定义 6.3、命题 6.4 | `Zero.Z0.fullBranch`、`Zero.Z0.NoWeightMeasure` | `zb001_def63_fullbranch`、`zb001_prop64_measure_unique` |
  | 时间（有限与保能，C） | Zb218 定理 3.1；Zb008 的能量 | `Zero.Z0.inertialStep` | `zb218_thm31_no_termination` |

  **为什么是"定义 + 定理"而不是 `axiom`。** 三条写的是对模型的约束
  （"方向成对、逐步闭合"、"全分支、等权"、"有限且保能"），不是命题；把它们写成
  `axiom : P` 需要先编出一个命题，那个命题反而会成为新的具名输入。写成定义/结构
  后，方向与分支的约束是 D/T（Zb001 定义 1.2、命题 1.5、定义 6.3、命题 6.4），
  有限与保能是各篇的条件 C（Zb218 判定 1.3）。于是 CI 的公理白名单不必多出名字。

  ## 依赖图怎么读

  `scripts/root_audit.py` 用证明项里的常量引用建图，从本文件的五个根出发算可达集：
  一条定理"从 Z₀ 推导出来"当且仅当它在可达集里。`Zero/Audit.lean` 输出 `ROOTS|` 行，
  根的名字只在本文件登记一次。
-/

import Zero.Basic
import Mathlib

namespace Zero
namespace Z0

/-! ## A1 · 方向·流：符号结构与闭合约束（Zb001 定义 1.1、定理 1.3）

"运动的两个方向给出 {±1}，零不是静止的点，而是两支配对的商。" -/

/-- 运动的两个方向。 -/
inductive Sign : Type where
  | plus : Sign
  | minus : Sign
  deriving DecidableEq, Repr

namespace Sign

/-- 对合 `ι`：把方向翻过来。`ι² = id`、`ι x ≠ x`（Zb001 (1.2)）。 -/
def iota : Sign → Sign
  | plus => minus
  | minus => plus

@[simp] theorem iota_plus : iota plus = minus := rfl
@[simp] theorem iota_minus : iota minus = plus := rfl

theorem iota_involutive (s : Sign) : iota (iota s) = s := by
  cases s <;> rfl

theorem iota_ne (s : Sign) : iota s ≠ s := by
  cases s <;> simp

end Sign

/-- 零的等价关系：`x ~ y` 当「两个方向」被同一点认出来（`y = x` 或 `y = ι x`）。 -/
def signRel (a b : Sign) : Prop := b = a ∨ b = Sign.iota a

theorem signRel_refl (a : Sign) : signRel a a := Or.inl rfl

theorem signRel_symm {a b : Sign} (h : signRel a b) : signRel b a := by
  rcases h with h | h
  · exact Or.inl h.symm
  · right
    rw [h, Sign.iota_involutive]

theorem signRel_trans {a b c : Sign} (hab : signRel a b) (hbc : signRel b c) :
    signRel a c := by
  cases a <;> cases b <;> cases c <;> simp_all [signRel]

/-- **零 = {±1}/ι**（Zb001 (1.2)）：两个方向被同一点认出来。 -/
abbrev ZeroQ : Type := Quot signRel

/-- **Zb001 · 零只有一个**：商 `{±1}/ι` 恰好是一个点——「零」因此不是两个东西。 -/
theorem zeroQ_subsingleton : Subsingleton ZeroQ := by
  constructor
  intro x y
  refine Quot.inductionOn x ?_
  intro a
  refine Quot.inductionOn y ?_
  intro b
  exact Quot.sound (show signRel a b from by cases a <;> cases b <;> simp [signRel])

/-! ### 闭合约束：每一步同时进入一处、离开一处（Zb001 (1.3)） -/

universe u

section Words

variable {V : Type u} [Fintype V] [DecidableEq V]

/-- **一步**：出点与进点。每一步同时离开一处、进入一处——这就是 A1 的
    符号结构 `{±1}` 在顶点的读法（两个方向配成一对）。 -/
abbrev Move (V : Type u) : Type u := V × V

/-- 进入 `v` 的步数。 -/
def inCount {m : ℕ} (w : Fin m → Move V) (v : V) : ℕ :=
  (Finset.univ.filter (fun j => (w j).2 = v)).card

/-- 离开 `v` 的步数。 -/
def outCount {m : ℕ} (w : Fin m → Move V) (v : V) : ℕ :=
  (Finset.univ.filter (fun j => (w j).1 = v)).card

/-- 散度 `d_w(v) = 进入 − 离开`（Zb001 (1.3)）。 -/
def divergence {m : ℕ} (w : Fin m → Move V) (v : V) : ℤ :=
  (inCount w v : ℤ) - (outCount w v : ℤ)

theorem sum_cell {m : ℕ} (f : Fin m → V) :
    (∑ v : V, ∑ j : Fin m, (if f j = v then (1 : ℤ) else 0)) = (m : ℤ) := by
  have hinner : ∀ j : Fin m, (∑ v : V, (if f j = v then (1 : ℤ) else 0)) = (1 : ℤ) := by
    intro j
    rw [Finset.sum_ite_eq]
    simp
  calc (∑ v : V, ∑ j : Fin m, (if f j = v then (1 : ℤ) else 0))
      = ∑ j : Fin m, ∑ v : V, (if f j = v then (1 : ℤ) else 0) := Finset.sum_comm
    _ = ∑ j : Fin m, (1 : ℤ) := Finset.sum_congr rfl (fun j _ => hinner j)
    _ = (m : ℤ) := by simp

theorem sum_inCount {m : ℕ} (w : Fin m → Move V) : (∑ v : V, inCount w v) = m := by
  have h : ∀ v : V, (inCount w v : ℤ) =
      ∑ j : Fin m, (if (w j).2 = v then (1 : ℤ) else 0) := by
    intro v
    have hnat : inCount w v = ∑ j : Fin m, (if (w j).2 = v then 1 else 0) := by
      rw [inCount, Finset.card_eq_sum_ones, Finset.sum_filter]
    have := congrArg (fun n : ℕ => (n : ℤ)) hnat
    simpa using this
  have := sum_cell (m := m) (fun j => (w j).2)
  have hsum : (∑ v : V, (inCount w v : ℤ)) = (m : ℤ) := by
    calc (∑ v : V, (inCount w v : ℤ))
        = ∑ v : V, ∑ j : Fin m, (if (w j).2 = v then (1 : ℤ) else 0) := by
          exact Finset.sum_congr rfl (fun v _ => h v)
      _ = (m : ℤ) := this
  exact_mod_cast hsum

theorem sum_outCount {m : ℕ} (w : Fin m → Move V) : (∑ v : V, outCount w v) = m := by
  have h : ∀ v : V, (outCount w v : ℤ) =
      ∑ j : Fin m, (if (w j).1 = v then (1 : ℤ) else 0) := by
    intro v
    have hnat : outCount w v = ∑ j : Fin m, (if (w j).1 = v then 1 else 0) := by
      rw [outCount, Finset.card_eq_sum_ones, Finset.sum_filter]
    have := congrArg (fun n : ℕ => (n : ℤ)) hnat
    simpa using this
  have := sum_cell (m := m) (fun j => (w j).1)
  have hsum : (∑ v : V, (outCount w v : ℤ)) = (m : ℤ) := by
    calc (∑ v : V, (outCount w v : ℤ))
        = ∑ v : V, ∑ j : Fin m, (if (w j).1 = v then (1 : ℤ) else 0) := by
          exact Finset.sum_congr rfl (fun v _ => h v)
      _ = (m : ℤ) := this
  exact_mod_cast hsum

/-- **Zb001 · 闭合约束（1.3）**：任何词都满足 `∑_v d_w(v) = 0`。
    这一步的实质是「每一步同时进入一处、离开一处」——公理 A1 的静态式。 -/
theorem divergence_sum_zero {m : ℕ} (w : Fin m → Move V) :
    (∑ v : V, divergence w v) = 0 := by
  have hin : (∑ v : V, (inCount w v : ℤ)) = (m : ℤ) := by
    exact_mod_cast sum_inCount w
  have hout : (∑ v : V, (outCount w v : ℤ)) = (m : ℤ) := by
    exact_mod_cast sum_outCount w
  simp only [divergence, Finset.sum_sub_distrib, hin, hout]
  ring

end Words

/-! ## A3 · 时间：动力学的二阶（惯性）读法（Zb001 定理 3.1）

"平衡态不是静止态，它持续运动。"正文 §3 把它读成二阶惯性系统：状态带速度，
一步是 `x ↦ x + v`、`v ↦ v − c² L x`。这是**结构选择（I）**；
它的可检验内容是 `z0_1_no_termination`。 -/

/-- `V4` 的逐点加法。 -/
def V4.add (x y : V4) : V4 := ⟨x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d⟩

/-- `V4` 的逐点减法。 -/
def V4.sub (x y : V4) : V4 := ⟨x.a - y.a, x.b - y.b, x.c - y.c, x.d - y.d⟩

/-- 状态：位置 ＋ 速度（二阶读法的全部内容）。 -/
structure State where
  /-- 位置 -/ x : V4
  /-- 速度 -/ v : V4

/-- 零态。 -/
def zeroState : State := ⟨V4.zero, V4.zero⟩

/-- **A3 的算学形式**：一步惯性演化 `(x, v) ↦ (x + v, v − c² L x)`。
    无耗散写在"没有阻尼项"上（改这个定义就是换模型）。 -/
def inertialStep (c : Int) (s : State) : State :=
  ⟨V4.add s.x s.v, V4.sub s.v (V4.smul (c * c) (K4L s.x))⟩

/-- 轨迹。 -/
def traj (c : Int) (s0 : State) : ℕ → State
  | 0 => s0
  | n + 1 => inertialStep c (traj c s0 n)

@[simp] theorem traj_zero (c : Int) (s0 : State) : traj c s0 0 = s0 := rfl

@[simp] theorem traj_succ (c : Int) (s0 : State) (n : ℕ) :
    traj c s0 (n + 1) = inertialStep c (traj c s0 n) := rfl

/-- 技术引理：`(I + c²L) v = 0 ⟹ v = 0`（`c ≠ 0`）。K₄ 的谱是 `{0,4}`，
    故 `I + c²L` 的特征值是 `1` 与 `1 + 4c²`，都非零。 -/
theorem K4L_add_smul_eq_zero (c : Int) (hc : c ≠ 0) (v : V4)
    (h : V4.add v (V4.smul (c * c) (K4L v)) = V4.zero) : v = V4.zero := by
  have ha := congrArg V4.a h
  have hb := congrArg V4.b h
  have hc₁ := congrArg V4.c h
  have hd := congrArg V4.d h
  simp only [V4.add, V4.smul, V4.zero, K4L] at ha hb hc₁ hd
  -- 分量和：`Σ v = 0`
  have hsum : v.a + v.b + v.c + v.d = 0 := by
    have ha' : (1 + 4 * (c * c)) * v.a - (c * c) * (v.a + v.b + v.c + v.d) = 0 := by
      linear_combination ha
    have hb' : (1 + 4 * (c * c)) * v.b - (c * c) * (v.a + v.b + v.c + v.d) = 0 := by
      linear_combination hb
    have hc' : (1 + 4 * (c * c)) * v.c - (c * c) * (v.a + v.b + v.c + v.d) = 0 := by
      linear_combination hc₁
    have hd' : (1 + 4 * (c * c)) * v.d - (c * c) * (v.a + v.b + v.c + v.d) = 0 := by
      linear_combination hd
    linear_combination ha' + hb' + hc' + hd'
  -- 零和 ⟹ `L v = 4 v`
  have hL : K4L v = V4.smul 4 v := (K4L_eigen_four_iff v).mpr hsum
  rw [hL] at h
  simp only [V4.add, V4.smul, V4.zero, V4.mk.injEq] at h
  obtain ⟨h1, h2, h3, h4⟩ := h
  have hcpos : (0 : ℤ) < c * c := by
    have h : (0 : ℤ) < c ^ 2 := sq_pos_of_ne_zero hc
    simpa [pow_two] using h
  have hne : (1 + 4 * (c * c) : ℤ) ≠ 0 := by
    have : (0 : ℤ) < 1 + 4 * (c * c) := by nlinarith
    exact ne_of_gt this
  have key : ∀ x : ℤ, x + c * c * (4 * x) = 0 → x = 0 := by
    intro x hx
    have hx' : (1 + 4 * (c * c)) * x = 0 := by linear_combination hx
    rcases mul_eq_zero.mp hx' with h0 | h0
    · exact absurd h0 hne
    · exact h0
  have hva : v.a = 0 := key _ h1
  have hvb : v.b = 0 := key _ h2
  have hvc : v.c = 0 := key _ h3
  have hvd : v.d = 0 := key _ h4
  cases v with
  | mk a b c' d => simp_all [V4.zero]

/-- 技术引理：`V4.add V4.zero y = 0 ⟹ y = 0`。 -/
theorem V4_add_zero_left {y : V4} (h : V4.add V4.zero y = V4.zero) : y = V4.zero := by
  have ha := congrArg V4.a h
  have hb := congrArg V4.b h
  have hc := congrArg V4.c h
  have hd := congrArg V4.d h
  simp only [V4.add, V4.zero] at ha hb hc hd
  cases y with
  | mk a b c' d => simp_all [V4.zero]

/-- 技术引理：`V4.sub V4.zero y = 0 ⟹ y = 0`。 -/
theorem V4_sub_zero_left {y : V4} (h : V4.sub V4.zero y = V4.zero) : y = V4.zero := by
  have ha := congrArg V4.a h
  have hb := congrArg V4.b h
  have hc := congrArg V4.c h
  have hd := congrArg V4.d h
  simp only [V4.sub, V4.zero] at ha hb hc hd
  cases y with
  | mk a b c' d => simp_all [V4.zero]

/-- **一步可逆**：零态的原像只有零态（`c ≠ 0`）。这正是"不停留"要的那条结构：
    一步是可逆的，所以轨迹要么一开始就在零态，要么永远不落到零态。 -/
theorem inertialStep_eq_zero_iff (c : Int) (hc : c ≠ 0) (s : State) :
    inertialStep c s = zeroState ↔ s = zeroState := by
  constructor
  · intro h
    have hx : V4.add s.x s.v = V4.zero := by
      have := congrArg State.x h
      simpa [inertialStep, zeroState] using this
    have hv : V4.sub s.v (V4.smul (c * c) (K4L s.x)) = V4.zero := by
      have := congrArg State.v h
      simpa [inertialStep, zeroState] using this
    -- 由 `x + v = 0` 与 `v − c²Lx = 0` 得 `x + c²Lx = 0`
    have hkey : V4.add s.x (V4.smul (c * c) (K4L s.x)) = V4.zero := by
      have hxa := congrArg V4.a hx
      have hxb := congrArg V4.b hx
      have hxc := congrArg V4.c hx
      have hxd := congrArg V4.d hx
      have hva := congrArg V4.a hv
      have hvb := congrArg V4.b hv
      have hvc := congrArg V4.c hv
      have hvd := congrArg V4.d hv
      simp only [V4.add, V4.sub, V4.smul, V4.zero, K4L, V4.mk.injEq] at hxa hxb hxc hxd hva hvb hvc hvd ⊢
      refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith
    have hx0 : s.x = V4.zero := K4L_add_smul_eq_zero c hc s.x hkey
    have hv0 : s.v = V4.zero := by
      rw [hx0] at hx
      exact V4_add_zero_left hx
    cases s with
    | mk x v => simp_all [zeroState]
  · intro h
    rw [h]
    simp [inertialStep, zeroState, V4.add, V4.sub, V4.smul, V4.zero, K4L]

/-- **Zb218 · 定理 3.1（不终止，离散读法）**：无耗散、初值非零 ⟹ 该轨迹在任何
    时刻之后都不会恒为零。证明只用到"一步可逆"：轨迹若在某个尾巴上恒为零，
    则由可逆性一路倒退到初值也是零。

    边界（与正文一致）：`c ≠ 0` 是这条读法的前提（`c` 是每步位移，单位锚）；
    初值非零是初值类输入。 -/
theorem no_termination (c : Int) (hc : c ≠ 0) (s0 : State)
    (h0 : s0.x ≠ V4.zero) :
    ∀ N : ℕ, ∃ n : ℕ, N ≤ n ∧ (traj c s0 n).x ≠ V4.zero := by
  intro N
  by_contra hcon
  push Not at hcon
  -- `hx`：尾巴上位置恒零
  have hx : ∀ n : ℕ, N ≤ n → (traj c s0 n).x = V4.zero := hcon
  -- `hv`：尾巴上速度恒零（由 `x_{n+1} = x_n + v_n`）
  have hv : ∀ n : ℕ, N ≤ n → (traj c s0 n).v = V4.zero := by
    intro n hn
    have hnx : (traj c s0 n).x = V4.zero := hx n hn
    have hnx1 : (traj c s0 (n + 1)).x = V4.zero := hx (n + 1) (by omega)
    have hstep : (traj c s0 (n + 1)).x = V4.add (traj c s0 n).x (traj c s0 n).v := rfl
    rw [hstep, hnx] at hnx1
    exact V4_add_zero_left hnx1
  -- 反向归纳：从尾巴倒推回初值
  have hback : ∀ k : ℕ, k ≤ N → traj c s0 (N - k) = zeroState := by
    intro k
    induction k with
    | zero =>
      intro _
      simp only [Nat.sub_zero]
      have hxN : (traj c s0 N).x = V4.zero := hx N (le_refl N)
      have hvN : (traj c s0 N).v = V4.zero := hv N (le_refl N)
      cases h : traj c s0 N with
      | mk x v =>
        rw [h] at hxN hvN
        simp only [zeroState]
        cases x with
        | mk a b c' d =>
          cases v with
          | mk a' b' c'' d' =>
            simp_all [V4.zero]
    | succ k ih =>
      intro hk
      have hkN : k ≤ N := by omega
      have hstep : traj c s0 (N - (k + 1) + 1) = zeroState := by
        have : N - (k + 1) + 1 = N - k := by omega
        rw [this]
        exact ih hkN
      have hstep' : inertialStep c (traj c s0 (N - (k + 1))) = zeroState := by
        rw [← traj_succ]
        exact hstep
      exact (inertialStep_eq_zero_iff c hc _).mp hstep'
  have h0z : s0 = zeroState := by
    have := hback N (le_refl N)
    simpa using this
  have : s0.x = V4.zero := by rw [h0z]; rfl
  exact h0 this

/-! ## A2 · 分支：等权 ⟹ 测度（Zb001 定义 6.3、命题 6.4）

"体系不含权重数据，故可用的测度只有均匀计数。"把这句话写成结构：可用的测度
是**在顶点置换下不变**的有限可加概率测度；命题 6.4 说这样的测度只有一个。 -/

/-- **A2 的算学形式（等权部分）**：无选择规则 ⟹ 测度在置换下不变（不偏向任何一处）。 -/
structure NoWeightMeasure (α : Type*) [Fintype α] [DecidableEq α] where
  /-- 子集上给的概率 -/ μ : Finset α → ℝ
  /-- 空集给零 -/ μ_empty : μ ∅ = 0
  /-- 有限可加 -/ μ_union : ∀ s t : Finset α, Disjoint s t → μ (s ∪ t) = μ s + μ t
  /-- 归一 -/ μ_univ : μ Finset.univ = 1
  /-- 不含选择规则：任一置换都不改变权重 -/
  no_weight : ∀ (σ : Equiv.Perm α) (s : Finset α), μ (s.map σ.toEmbedding) = μ s

/-- **Zb001 · 命题 6.4（测度唯一）**：置换不变 ＋ 归一 ⟹ 均匀计数测度。
    这就是"不设概率"买回的那一件东西。 -/
theorem measure_unique {α : Type*} [Fintype α] [DecidableEq α] [Nonempty α]
    (m : NoWeightMeasure α) (s : Finset α) :
    m.μ s = (s.card : ℝ) / (Fintype.card α : ℝ) := by
  -- 单点同权
  have hsingle : ∀ a b : α, m.μ {a} = m.μ {b} := by
    intro a b
    have h := m.no_weight (Equiv.swap a b) ({a} : Finset α)
    have hmap : ({a} : Finset α).map (Equiv.swap a b).toEmbedding = {b} := by
      rw [Finset.map_singleton]
      simp
    rw [hmap] at h
    exact h.symm
  -- 可加性 ⟹ 逐点求和
  have hsum : ∀ s : Finset α, m.μ s = ∑ a ∈ s, m.μ {a} := by
    intro s
    induction s using Finset.induction_on with
    | empty => simp [m.μ_empty]
    | insert a t ha ih =>
      have h1 : m.μ (insert a t) = m.μ {a} + m.μ t := by
        rw [show (insert a t : Finset α) = {a} ∪ t from Finset.insert_eq a t]
        rw [m.μ_union]
        simp [ha]
      rw [h1, ih, Finset.sum_insert ha]
  have htotal : ∑ a : α, m.μ {a} = 1 := by
    have h := hsum Finset.univ
    rw [m.μ_univ] at h
    simpa using h.symm
  have hcard : (Fintype.card α : ℝ) ≠ 0 := by
    exact_mod_cast Fintype.card_ne_zero
  have hconst : ∀ a : α, m.μ {a} = 1 / (Fintype.card α : ℝ) := by
    intro a
    have hsum_eq : (∑ b : α, m.μ {b}) = ∑ _b : α, m.μ {a} :=
      Finset.sum_congr rfl (fun b _ => hsingle b a)
    have h1 : (Fintype.card α : ℝ) * m.μ {a} = ∑ b : α, m.μ {b} := by
      rw [hsum_eq, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    have h2 : (Fintype.card α : ℝ) * m.μ {a} = 1 := by rw [h1, htotal]
    field_simp
    linarith
  rw [hsum, Finset.sum_congr rfl (fun a _ => hconst a)]
  simp only [Finset.sum_const, nsmul_eq_mul]
  rw [div_eq_mul_inv]
  ring

/-! ## A2 · 分支：全分支与等权（Zb001 定义 1.4、定义 6.3）

"每个允许的移动都被实例化、不从中选一个。"把它写成引擎：`fullBranch A u w` 是
从 `u` 一步走到 `w` 的权重；允许的移动等权，不允许的为零。命题形式是**允许集上的
总权重为 1**——这就是"全分支"买回的那一件东西。 -/

/-- **A2 的算学形式**：全分支引擎——`u` 的所有允许移动 `A u` 等权实例化。 -/
noncomputable def fullBranch {α : Type*} [DecidableEq α] (A : α → Finset α)
    (u w : α) : ℝ :=
  if w ∈ A u then (1 : ℝ) / ((A u).card : ℝ) else 0

/-- **A2 · 定义 6.3（行随机）**：全分支引擎在允许集上的总权重为 1。 -/
theorem fullBranch_sum_allow {α : Type*} [DecidableEq α] (A : α → Finset α)
    (hA : ∀ u, (A u).Nonempty) (u : α) :
    (∑ w ∈ A u, fullBranch A u w) = 1 := by
  classical
  have hcard : ((A u).card : ℝ) ≠ 0 := by
    exact_mod_cast Finset.card_ne_zero.mpr (hA u)
  have hconst : ∀ w ∈ A u, fullBranch A u w = (1 : ℝ) / ((A u).card : ℝ) := by
    intro w hw
    simp [fullBranch, hw]
  rw [Finset.sum_congr rfl hconst, Finset.sum_const, nsmul_eq_mul]
  rw [mul_one_div, div_self hcard]

/-- **Zb001 · 定义 6.3 的全分支部分**：全分支引擎的行随机性。 -/
theorem zb001_def63_fullbranch {α : Type*} [DecidableEq α] (A : α → Finset α)
    (hA : ∀ u, (A u).Nonempty) (u : α) :
    (∑ w ∈ A u, fullBranch A u w) = 1 :=
  fullBranch_sum_allow A hA u

/-! ## 名字对到篇上

上面已经把这几件事证完了；下面这组定理只是把名字对齐到篇号，让
`root_audit` 能按篇读出"哪一条正文结论走到了 Z₀ 的根上"。 -/

/-- **Zb001 · (1.2)**：零 = `{±1}/ι`，是一个点。 -/
theorem zb001_zero_is_quotient : Subsingleton ZeroQ := zeroQ_subsingleton

/-- **Zb001 · (1.3)**：闭合约束 `∑_v d_w(v) = 0`。 -/
theorem zb001_closing_identity {V : Type*} [Fintype V] [DecidableEq V] {m : ℕ}
    (w : Fin m → Move V) : (∑ v : V, divergence w v) = 0 :=
  divergence_sum_zero w

/-- **Zb001 · 命题 6.4**：测度唯一（均匀计数）。 -/
theorem zb001_prop64_measure_unique {α : Type*} [Fintype α] [DecidableEq α] [Nonempty α]
    (m : NoWeightMeasure α) (s : Finset α) :
    m.μ s = (s.card : ℝ) / (Fintype.card α : ℝ) :=
  measure_unique m s

/-- **Zb218 · 定理 3.1**：不终止（无耗散 ＋ 初值非零）。 -/
theorem zb218_thm31_no_termination (c : Int) (hc : c ≠ 0) (s0 : State)
    (h0 : s0.x ≠ V4.zero) :
    ∀ N : ℕ, ∃ n : ℕ, N ≤ n ∧ (traj c s0 n).x ≠ V4.zero :=
  no_termination c hc s0 h0

/-- **Zb054 · 定理 2.1 与推论 1.3 的读法**：核方向就是整片齐平（零），λ = 4 的本征空间就是
    零和超平面（场）。这条**不经过**约束——它是定义 ＋ 线代（见 `Zero.Basic`），
    这里只把它挂到篇号上，好让审计把"用到了"与"从公理推出"分开记。 -/
theorem zb054_kernel_and_field (v : V4) :
    (K4L v = V4.zero ↔ v.a = v.b ∧ v.b = v.c ∧ v.c = v.d) ∧
      (K4L v = V4.smul 4 v ↔ v.a + v.b + v.c + v.d = 0) :=
  ⟨K4L_eq_zero_iff v, K4L_eigen_four_iff v⟩


/-! ## 公理的实现（模型见证）

三条约束不是空洞的：分支在 `Fin n` 上有均匀计数测度这个实现；方向与时间有自己的具体轨迹。
**有实现 ⟹ 公理不自相矛盾 ⟹ 任何数学定理都与它们相容**——数学定理在任何结构里都真，
这里只要给出一个结构就够。`zb022_chsh_classical_bound` 那种一字不碰 Z₀ 的定理，
因此不是"与公理冲突"，而是"本来就用不着它们"。 -/

/-- A2 的一个实现：`Fin n`（`n ≥ 1`）上的均匀计数测度。 -/
noncomputable def countingMeasure (n : ℕ) [NeZero n] : NoWeightMeasure (Fin n) where
  μ s := (s.card : ℝ) / n
  μ_empty := by simp
  μ_union := by
    intro s t h
    have hc : ((s ∪ t).card : ℝ) = (s.card : ℝ) + (t.card : ℝ) := by
      rw [Finset.card_union_of_disjoint h]
      push_cast
      ring
    rw [hc]
    ring
  μ_univ := by
    have hn : (n : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne n
    rw [Finset.card_univ, Fintype.card_fin]
    exact div_self hn
  no_weight := by
    intro σ s
    simp [Finset.card_map]

/-- A1／A3 的一个实现：从 `x₀ = (1,0,0,0)`、零速度出发的轨迹。 -/
def modelStart : State := ⟨⟨1, 0, 0, 0⟩, V4.zero⟩

theorem modelStart_not_zero : modelStart.x ≠ V4.zero := by
  intro h
  have h1 := congrArg V4.a h
  simp [modelStart, V4.zero] at h1

/-- 该实现满足"不终止"：任何时刻之后都还能找到非零位置。 -/
theorem model_axiom1 (N : ℕ) :
    ∃ n : ℕ, N ≤ n ∧ (traj 1 modelStart n).x ≠ V4.zero :=
  no_termination 1 (by norm_num) modelStart modelStart_not_zero N

/-- **相容性（机检）**：三条约束各有实现。于是任何不依赖它们的数学定理都不可能与它们
    冲突——不是"没冲突"，是"不可能冲突"。 -/
theorem axioms_have_models :
    (Nonempty (NoWeightMeasure (Fin 2))) ∧ (∃ s : State, s.x ≠ V4.zero) :=
  ⟨⟨countingMeasure 2⟩, ⟨modelStart, modelStart_not_zero⟩⟩

#print axioms countingMeasure
#print axioms axioms_have_models

/-! ## 根的登记

`Zero/Audit.lean` 把这张表打印成 `ROOTS|` 行，`scripts/root_audit.py` 以它为起点
算可达集。新增根必须登记在这里——否则依赖图里没有入口，CI 的 R5 会报"根不可达"。 -/

/-- 物理层三条约束在 Lean 里的根常量（五个载体）：

    | 约束 | 载体 | 买回什么 |
    |:--|:--|:--|
    | 方向·流 | `Sign` | 两个方向：`ι² = id`、`ι x ≠ x` |
    | 方向·流 | `Move` | 闭合约束：每步进一处、出一处 |
    | 分支 | `fullBranch` | 全分支：允许的移动等权，总权重 1 |
    | 分支 | `NoWeightMeasure` | 无选择规则：置换不变的测度 |
    | 时间（C） | `inertialStep` | 有限、保能（二阶可逆的一步） |

    `root_audit.py` 从这五个名字出发算可达集；一条定理"从 Z₀ 推出"当且仅当可达。 -/
def rootConstants : List Lean.Name :=
  [`Zero.Z0.Sign, `Zero.Z0.Move,
   `Zero.Z0.fullBranch, `Zero.Z0.NoWeightMeasure,
   `Zero.Z0.inertialStep]

end Z0
end Zero
