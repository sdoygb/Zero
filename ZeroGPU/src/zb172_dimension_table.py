#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb172 判据表复算：交集、冗余度、承重格。

表 4.1 的机器可查版本。四件事：
  1. 交集 —— 五行判据同时满足的维数集合；
  2. 冗余 —— 任意 k 行删去后交集是否不变；
  3. 承重 —— 哪些格翻转会改变交集；
  4. 纪律 —— 承重格必须全部是定理（Zb172 §1.2 R2）。

口径：1 = 满足，0 = 不满足；n 为空间维数。
本脚本只复算表 4.1 的逻辑，不复算每格的物理内容（那些在 Zb172 §二、§三）。
"""

from itertools import combinations

DIMS = [1, 2, 3, 4, 5]
CRITERIA = ["R1", "R2", "R3", "R4", "R5"]

# 表 4.1
TABLE = {
    "R1": {1: 0, 2: 0, 3: 1, 4: 0, 5: 0},
    "R2": {1: 0, 2: 0, 3: 1, 4: 0, 5: 0},
    "R3": {1: 0, 2: 1, 3: 1, 4: 0, 5: 0},
    "R4": {1: 0, 2: 0, 3: 1, 4: 0, 5: 0},
    "R5": {1: 1, 2: 0, 3: 1, 4: 1, 5: 1},
}

# 每格的依据档位（定理 / C）与出处
EVID = {
    ("R1", 1): ("定理", "3.3"), ("R1", 2): ("定理", "3.4"), ("R1", 3): ("定理", "2.1"),
    ("R1", 4): ("定理", "2.1"), ("R1", 5): ("定理", "2.1"),
    ("R2", 1): ("C", "C3"), ("R2", 2): ("C", "C2"), ("R2", 3): ("定理", "2.2"),
    ("R2", 4): ("定理", "3.1"), ("R2", 5): ("定理", "3.1"),
    ("R3", 1): ("定理", "3.2"), ("R3", 2): ("C", "—"), ("R3", 3): ("定理", "2.3"),
    ("R3", 4): ("定理", "3.2"), ("R3", 5): ("定理", "3.2"),
    ("R4", 1): ("C", "C1"), ("R4", 2): ("C", "C1"), ("R4", 3): ("定理", "2.4"),
    ("R4", 4): ("C", "C1"), ("R4", 5): ("C", "C1"),
    ("R5", 1): ("定理", "2.5"), ("R5", 2): ("定理", "3.5"), ("R5", 3): ("定理", "2.5"),
    ("R5", 4): ("定理", "3.5"), ("R5", 5): ("定理", "3.5"),
}

PASS = 0
FAIL = 0


def ok(name, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"PASS  {name:34s} {detail}")
    else:
        FAIL += 1
        print(f"FAIL  {name:34s} {detail}")


def survivors(rows):
    """只保留 rows 中的判据后，仍全满足的维数。"""
    return [n for n in DIMS if all(TABLE[r][n] for r in rows)]


def missing(n, rows):
    """该维数在 rows 中有几行不满足。"""
    return sum(1 for r in rows if not TABLE[r][n])


def main():
    print("== 表 4.1 ==")
    print("        " + "".join(f"n={n}  " for n in DIMS))
    for r in CRITERIA:
        cells = []
        for n in DIMS:
            tier, src = EVID[(r, n)]
            cells.append(("✓" if TABLE[r][n] else "✗") + ("" if tier == "定理" else "*"))
        print(f"  {r}    " + "  ".join(cells))
    print("  （* 为具名条件；其余为定理）")
    print()

    # 1. 交集
    inter = survivors(CRITERIA)
    ok("交集唯一", inter == [3], f"存活维数 {inter}")

    # 2. 上界：每个替代维数至少四行不满足
    alt = [n for n in DIMS if n != 3]
    worst = min(missing(n, CRITERIA) for n in alt)
    ok("替代维数至少四行不满足", worst >= 4, f"最少 {worst} 行")

    # 3. 冗余：任意三行可删
    bad = []
    for k in (1, 2, 3):
        for rows in combinations(CRITERIA, len(CRITERIA) - k):
            if survivors(list(rows)) != [3]:
                bad.append((k, rows))
    ok("任意一至三行可删", not bad, f"反例 {bad[:3]}" if bad else "全部 25 个子集通过")

    # 4. 四行可删的组合：结论改变
    changed = []
    for rows in combinations(CRITERIA, 1):
        s = survivors(list(rows))
        if s != [3]:
            changed.append((rows, s))
    ok("删四行可改变结论", bool(changed),
       f"{len(changed)} 个单行子集给出非唯一结果，例 {changed[:2]}")

    # 5. 承重格
    load = []
    for r in CRITERIA:
        for n in DIMS:
            T = {kk: dict(vv) for kk, vv in TABLE.items()}
            T[r][n] = 1 - T[r][n]
            s = [m for m in DIMS if all(T[kk][m] for kk in CRITERIA)]
            if s != inter:
                load.append((r, n))
    ok("承重格恰为 n=3 一列", sorted(load) == sorted([(r, 3) for r in CRITERIA]),
       f"{len(load)} 格：{load}")

    # 6. 纪律：承重格必须是定理
    not_thm = [(r, n) for (r, n) in load if EVID[(r, n)][0] != "定理"]
    ok("承重格全部是定理", not not_thm, f"{not_thm}" if not_thm else "五格全为定理")

    # 7. 纪律：每格都有出处
    no_src = [(r, n) for (r, n) in EVID if not EVID[(r, n)][1]]
    ok("每格都有出处", not no_src, f"{no_src}" if no_src else "25 格全有指针")

    print()
    print(f"合计：PASS {PASS} ｜ FAIL {FAIL}")
    return 0 if FAIL == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
