/-
  Zb222（贫瘠高原的判据）§3 引理 3.2 的机器检查版本：
  面积的**拼接公式**、**相邻交换差**与**块词面积**。

  这三条是「面积取遍同奇偶全部值」的承重步（Zb222 引理 3.2）：

  · 拼接：`a(p ++ l) = a(p) + |l|·Σp + a(l)`（对任意 p、l）；
    —— 它把「两段词」的面积拆成两段的面积＋连接项。
  · 交换：`a(p ++ [x,y] ++ q) = a(p ++ [y,x] ++ q) + (x − y)`
    —— x = +1、y = −1 时，交换后的词面积比原来少 2，这是「相邻交换走 ±2」的全部内容。
  · 块词：`(+)^n (−)^n` 的面积 = n²（L = 2n 时即 L²/4），是上界的取到点。

  词用 `List ℤ`；面积用 Zb076 的 `zb076Area`（= 前缀和之和）。
  全部 kernel，无 sorry、无枚举。
-/

import Mathlib
import Zero.Zb076_Conj

namespace Zero

/-! ### 1. 面积拼接 -/

/-- **Zb222 · 面积拼接**：`a(p ++ l) = a(p) + |l|·Σp + a(l)`。 -/
theorem zb222_area_append (p l : List ℤ) :
    zb076Area (p ++ l) = zb076Area p + (l.length : ℤ) * p.sum + zb076Area l := by
  induction p with
  | nil => simp [zb076Area, zb076Scan]
  | cons x xs ih =>
      rw [List.cons_append, zb076Area_cons, ih, zb076Area_cons]
      simp only [List.length_append, List.sum_cons]
      push_cast
      ring

/-! ### 2. 相邻交换 -/

/-- **Zb222 · 相邻交换差**：交换相邻两步 `x,y` 使面积改变 `x − y`。 -/
theorem zb222_area_adjacent_swap (p q : List ℤ) (x y : ℤ) :
    zb076Area (p ++ x :: y :: q) = zb076Area (p ++ y :: x :: q) + (x - y) := by
  rw [zb222_area_append, zb222_area_append]
  rw [zb076Area_cons x (y :: q), zb076Area_cons y q,
    zb076Area_cons y (x :: q), zb076Area_cons x q]
  simp only [List.length_cons]
  push_cast
  ring

/-- **Zb222 · 交换 `+1,−1` 减 2**：把相邻的 `+1,−1` 换成 `−1,+1`，面积减 2。 -/
theorem zb222_area_swap_pm (p q : List ℤ) :
    zb076Area (p ++ (1 : ℤ) :: (-1) :: q) =
      zb076Area (p ++ (-1) :: (1 : ℤ) :: q) + 2 := by
  have h := zb222_area_adjacent_swap p q (1 : ℤ) (-1)
  norm_num at h
  linarith

/-! ### 3. 块词面积 -/

/-- **Zb222 · 块词面积**：`(+)^n (−)^n` 的面积是 `n²`（L = 2n 时的 `L²/4`）。 -/
theorem zb222_area_block (n : ℕ) :
    zb076Area (List.replicate n (1 : ℤ) ++ List.replicate n (-1)) = (n : ℤ) ^ 2 := by
  have hneg : zb076Area (List.replicate n (-1)) = -zb076Area (List.replicate n (1 : ℤ)) := by
    have h := zb076_area_neg (List.replicate n (1 : ℤ))
    simpa using h
  rw [zb222_area_append, hneg]
  simp only [List.length_replicate]
  rw [List.sum_replicate]
  ring

end Zero
