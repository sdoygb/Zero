/-
  Zb004（离散连续性方程 ⟹ 总荷守恒）的机器检查版本。

  审计修订（2026-10-14）：原版**从未编译通过**（求和交换的证明留下未解决目标）。
  这里重写：先把 `Σ_i Σ_j` 交换成 `Σ_j Σ_i`，再用"每列和为 0"把每一项归零。
-/

import Mathlib
import Zero.Z0

namespace Zero

open Finset

/-- **Zb004 · 总荷守恒**：若关联矩阵 `B` 的**每列和为 0**（离散连续性方程），
    则总荷 `Σ_i Σ_j B(i,j) f(j) = 0` —— 即荷的净产生量为零。
    证明只用求和交换与列和为零，不需要作用量或 Noether 定理。 -/
theorem zb004_charge_conservation {n m : ℕ} (B : Fin n → Fin m → ℤ) (f : Fin m → ℤ)
    (hcol : ∀ j : Fin m, ∑ i : Fin n, B i j = 0) :
    ∑ i : Fin n, ∑ j : Fin m, B i j * f j = 0 := by
  rw [Finset.sum_comm]
  refine Finset.sum_eq_zero fun j _ => ?_
  rw [← Finset.sum_mul, hcol j, zero_mul]

#print axioms zb004_charge_conservation

/-- **Zb004 · 闭合约束的荷形式**：关联矩阵取「出点记 −1、进点记 +1」时，列和为零
    不是假设而是**构造**——每一步同时离开一处、进入一处，这就是 A1 的闭合约束。
    于是总荷守恒不需要额外前提（`zb004_charge_conservation` 的 `hcol` 在这里由
    `Move` 的定义给出）。 -/
theorem zb004_conservation_from_word {n m : ℕ} (w : Fin m → Z0.Move (Fin n)) (f : Fin m → ℤ) :
    ∑ i : Fin n, ∑ j : Fin m,
      ((if (w j).2 = i then (1 : ℤ) else 0) - (if (w j).1 = i then (1 : ℤ) else 0)) * f j = 0 := by
  refine zb004_charge_conservation
    (fun i j => (if (w j).2 = i then (1 : ℤ) else 0) - (if (w j).1 = i then (1 : ℤ) else 0)) f ?_
  intro j
  rw [Finset.sum_sub_distrib, Finset.sum_ite_eq, Finset.sum_ite_eq]
  simp

#print axioms zb004_conservation_from_word

end Zero
