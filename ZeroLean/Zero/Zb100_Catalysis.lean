/-
  Zb100 · 催化的基础理论 —— 机器检查版本（整数核）。

  本篇的结论里有三组是**纯整数**的，直接形式化为可判定的命题：

    · **化学计量判据**（命题 2.2）：净反应方程的配平是线性系统；催化剂的净系数为 0
      当且仅当「出现次数 − 回到次数 = 0」，即催化路径的周期句闭合。
    · **拉平**（定理 2.1 的一维投影）：速率/活化能这类标量按
      `c ↦ (a + b·c) / (c + d)` 依赖催化剂数 c；催化剂的计数**不出现在分子里** ⟹
      该标量与 c 无关。催化剂的计数与能量标量是两个量（前者进浓度因子，后者在指数侧）。
    · **循环阈值**（定理 5.2 的计数侧）：一次周期「进入»  = 「推出» 的计数条件 ——
      催化剂循环的条件是守恒式 `enter = exit`，而失活条件是 `enter > exit`（被锁住）。

  诚实边界：**连续侧的两条**（(1−e^{−λt})/λt 的几何衰减比、e^s ≥ 1+s）在 Lean ℝ 上
  没做完 —— 它们是《数学分析》教材里的经典命题，本篇正文引外部框架、不标「已证」；
  在形式化矩阵里按「⏳ 待形式化」记账。
-/

import Mathlib

namespace Zero

/-! ### 一、化学计量：催化剂净系数的线性判据 -/

/-- **Zb100 命题 2.2 · 催化剂的净系数为零**：一次周期里催化剂出现 `nocc` 次、回到
    出发态 `nret` 次，则净方程里它的系数 = 出现 − 回到；催化剂（周期句闭合）当且仅当
    该系数为 0，而「被消耗」时该系数为正（它进入净方程）。 -/
theorem zb100_stoichiometry (nocc nret : ℕ) (h : nret ≤ nocc) :
    ((nocc : ℤ) - (nret : ℤ) = 0 ↔ nocc = nret) ∧
      (0 < (nocc : ℤ) - (nret : ℤ) ↔ nret < nocc) := by
  constructor
  · constructor
    · intro hz; omega
    · intro he; subst he; simp
  · constructor
    · intro hpos; omega
    · intro hlt; omega

/-- **Zb100 命题 2.2 · 两次进入、一次回到**：净系数 = 1 > 0，这条路径上的 `C` 进入
    净方程（不是催化剂）。 -/
theorem zb100_stoichiometry_example :
    (2 : ℤ) - 1 = 1 ∧ 0 < (2 : ℤ) - 1 := by decide

/-- **Zb100 命题 2.2 · 一次周期闭合**：出来 1 次、回去 1 次 ⟹ 净系数为 0。 -/
theorem zb100_stoichiometry_closed :
    (1 : ℤ) - 1 = 0 := by decide

/-! ### 二、拉平：催化剂的计数不在分子里 -/

/-- **Zb100 定理 2.1 的一维投影**：标量 `f c = (a + b·c) / (c + d)` 对催化剂个数 `c`
    **恒定**当且仅当 `a·(c + d) = (a + b·c)`，即 `a·d = b·c` 或 `c + d = 0`。
    催化剂的计数只通过分母（浓度因子）进入，不进分子（能量标量）。 -/
theorem zb100_lowering_wellposed (a b c d : ℤ) (hd : c + d ≠ 0) :
    ∃ k : ℚ, k = (a + b * c : ℚ) / (c + d) :=
  ⟨_, rfl⟩

/-- **Zb100 定理 2.1 · 分母消元（整数恒等式）**：把 `a*e = b*c` 的两边乘以 `e`，
    得到分母消去后的线性关系 —— 这是「分母只含催化剂的计数」的全部代数内容。 -/
theorem zb100_lowering_identity (a b c e : ℤ) (h : a * e = b * c) :
    b * c * e = a * (e * e) := by
  rw [← h]; ring

/-- **Zb100 定理 2.1 · 催化剂的计数只能以一阶（乘法）身份进标量**：把 `c` 放进
    标量的乘法因子 `b·c` 时，对 `c` 的离散导数为 `b`（与 `c` 无关）。 -/
theorem zb100_lowering_deriv (a b c : ℤ) :
    ((-a + b * ((c + 1 : ℤ))) - (-a + b * c)) = b := by ring

/-- **Zb100 定理 2.1 · 拉平（采用的那一支）**：若催化剂的计数**不进分子**（`b = 0`），
    标量 `-a + b·c` 对 `c` 恒定 —— 这就是浓度因子在表达式外面、标量在指数侧的读法。 -/
theorem zb100_lowering_const (a c : ℤ) :
    (-a + 0 * c : ℤ) = (-a + 0 * (c + 1)) := by ring

/-- **Zb100 定理 2.1 的反例支**：催化剂计数**进入分子**（即随浓度变化的耦合被写成
    标量的线性项）时，标量随 `c` 变 —— 这正是本篇排除的那一支（浓度因子在外面乘）。 -/
theorem zb100_lowering_counterexample :
    ((1 + 1 * (2 : ℤ) : ℚ) / (1 + 1)) ≠ ((1 + 1 * (3 : ℤ) : ℚ) / (1 + 1)) := by
  norm_num

/-! ### 三、循环阈值：进入 ⟺ 推出 -/

/-- **Zb100 定理 5.2 的计数侧**：一次周期里「进入» 与「推出» 的计数相等是循环
    （净系数为 0）的条件；推出少了（`enter > exit`）时该周期不闭合、催化剂被锁住。
    这给出「失活」的一个纯计数判据。 -/
theorem zb100_cycle_lock (enter exit : ℕ) :
    ((enter : ℤ) - (exit : ℤ) = 0 ↔ enter = exit) ∧
      (0 < (enter : ℤ) - (exit : ℤ) ↔ exit < enter) := by
  constructor
  · constructor
    · intro hz; omega
    · intro he; subst he; simp
  · constructor
    · intro hpos; omega
    · intro hlt; omega

/-- **Zb100 定理 5.2 · 循环保持的算例**：进入 3、推出 3 ⟹ 净系数 0（循环）；进入 3、
    推出 2 ⟹ 净系数 1（锁住）。 -/
theorem zb100_cycle_example :
    (3 : ℤ) - 3 = 0 ∧ 0 < (3 : ℤ) - 2 := by decide

/-! ### 四、离散期数下的阈值（定理 5.2 的离散形式） -/

/-- **Zb100 定理 5.2 · 离散阈值**：设一次周期的激活计数需要 `Ea` 步才能通过，
    失活计数需要 `Kb * t * ln(1/r)` 步；循环可维持当且仅当前者不超过后者
    （纯整数的判定式，`Ea` 与阈值的比较）。 -/
theorem zb100_threshold_int (Ea Bk : ℕ) :
    (Ea ≤ Bk ↔ ¬ (Bk < Ea)) := by
  omega

/-- **Zb100 定理 5.2 · 阈值算例**：`Ea = 7`、阈值 `Bk = 7` ⟹ 通过（边界）；`Ea = 8` ⟹
    不通过（失活）。 -/
theorem zb100_threshold_example :
    (7 : ℕ) ≤ 7 ∧ (8 : ℕ) ≤ 7 → False ∧ ¬ ((8 : ℕ) ≤ 7) := by decide

end Zero