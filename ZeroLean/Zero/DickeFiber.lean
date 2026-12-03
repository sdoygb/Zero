import Mathlib

/-!
# Dicke 纤维的 Sz 扇区计数

记录–纤维分解（Zc067 定义 1.1/1.2）把纤维写成固定总 `S_z = 0` 的自旋空间。
把单占点分成 A、B 两侧；Dicke 态按 `S_z(A) = k` 分块，允许的 `k` 是
`-m, …, m`（`m = min(s_A, s_B) / 2`），共 `2m + 1` 块。

本文件只机器检查这个组合核；Schmidt 秩的线性代数部分在推导稿 §8。
-/

namespace Zero

/-- Dicke 分解的 Sz 扇区数：较小一侧有 `2m` 个单占点时，`k = -m..m` 共 `2m+1` 个。 -/
theorem dickeBlockCount (m : ℕ) :
    (Finset.Icc (-(m : ℤ)) (m : ℤ)).card = 2 * m + 1 := by
  rw [Int.card_Icc]
  have h : (m : ℤ) + 1 - (-(m : ℤ)) = 2 * m + 1 := by ring
  rw [h]
  exact Int.toNat_natCast (2 * m + 1)

/-- 扇区归一（Vandermonde 的 Dicke 读法）：两侧扇区维数按总 up 数配对求和 = 总纤维维数。 -/
theorem dickeSectorNormalization (m n : ℕ) :
    (m + n).choose ((m + n) / 2) =
      (Finset.HasAntidiagonal.antidiagonal ((m + n) / 2)).sum
        (fun ij : ℕ × ℕ => m.choose ij.1 * n.choose ij.2) := by
  simpa using Nat.add_choose_eq m n ((m + n) / 2)

/-- 纤维维数：`s` 个单占点、`S_z = 0` 的配置数为 `C(s, s/2)`。 -/
theorem fiberDim (s : ℕ) :
    (Finset.powersetCard (s / 2) (Finset.range s)).card = Nat.choose s (s / 2) := by
  rw [Finset.card_powersetCard]
  simp

end Zero
