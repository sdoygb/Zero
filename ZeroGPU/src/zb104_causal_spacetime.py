#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zb104 · 最简时空的因果骨架：1+1 维锥序、物质世界线与共形几何。

十组判据（对应正文 §2–§6，汇总在 §6）：
  A 偏序      有限窗内 ≺ 非自反、反对称、传递（穷举三元组）。
  B 零坐标    (p,q)=(t+x,t-x) 下 ≺ 就是积序：p≤p'、q≤q'、且不是同一点。
  C 直接后继  内点恰有 3 个覆盖后继：{(x-1,t+1),(x,t+1),(x+1,t+1)}；边界更少。
  D 区间      开区间非空 ⇔ 时间间隔 ≥2；间隔 =1 的因果对没有中间事件。
  E 世界线    随机走步（步长 -1/0/1）的像全序；类时步与零步分别计数。
  F 生成      每个因果对都有一条见证世界线；反过来世界线的两端必可比。
  G 物质并    两族世界线的并仍是偏序；跨体存在类空对；
              且环境锥序 ≠ 物质链的传递闭包（显式反例）。
  H 对称      平移（偶平移）与交换 (p,q)→(q,p) 保序；物理 3×3 方格的序自同构只有 2 个。
  I 尺度      整体放大 (x,t)→(kx,kt) 保序；非均匀放大 (x,t)→(2x,t) 破序。
  J 零线      3×3 物理方格里枚举极大链与零线，零线恰为两条对角坐标线。

运行：python3 ZeroGPU/src/zb104_causal_spacetime.py
输出：ZeroGPU/results/zb104_causal_spacetime.json
"""
from __future__ import annotations

import itertools
import json
import random
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "results" / "zb104_causal_spacetime.json"
rng = random.Random(20261123)

L = 5
T = 7
EVENTS = [(x, t) for t in range(T + 1) for x in range(-L, L + 1)]


# ───────────────────────────── 基本关系 ─────────────────────────────
def cone(e, f):
    """(x,t) ≺ (y,s) ⟺ s>t 且 |y-x| ≤ s-t。"""
    (x, t), (y, s) = e, f
    return s > t and abs(y - x) <= s - t


def null(e):
    """零坐标 (p,q)=(t+x,t-x)。"""
    x, t = e
    return (t + x, t - x)


def box_cone(a, b):
    """(p,q) 上的积序（严格版）。"""
    return a[0] <= b[0] and a[1] <= b[1] and a != b


def worldline(path):
    """相邻两步的空间位移 ≤1。"""
    return all(abs(path[i + 1][0] - path[i][0]) <= 1 for i in range(len(path) - 1))


def witness(e, f):
    """从 e 到 f 的一条见证世界线：先朝目标走 |dx| 步，再停住。"""
    (x, t), (y, s) = e, f
    dt, dx = s - t, y - x
    step = 0 if dx == 0 else (1 if dx > 0 else -1)
    return [(x + step * min(k, abs(dx)), t + k) for k in range(dt + 1)]


def is_chain(path):
    return all(cone(path[i], path[j]) for i in range(len(path)) for j in range(i + 1, len(path)))


def closure(rel):
    """有限关系上的传递闭包。"""
    rel = set(rel)
    changed = True
    while changed:
        changed = False
        for a, b in list(rel):
            for c, d in list(rel):
                if b == c and (a, d) not in rel:
                    rel.add((a, d))
                    changed = True
    return rel


# ───────────────────────────── A 偏序 ─────────────────────────────
def check_a():
    irreflexive = all(not cone(e, e) for e in EVENTS)
    antisymmetric = all(not (cone(e, f) and cone(f, e)) for e in EVENTS for f in EVENTS)
    transitive = True
    bad = None
    for e in EVENTS:
        for f in EVENTS:
            if not cone(e, f):
                continue
            for g in EVENTS:
                if cone(f, g) and not cone(e, g):
                    transitive, bad = False, (e, f, g)
                    break
            if not transitive:
                break
        if not transitive:
            break
    return {
        "events": len(EVENTS),
        "irreflexive": irreflexive,
        "antisymmetric": antisymmetric,
        "transitive": transitive,
        "triples_checked": len(EVENTS) ** 3,
        "counterexample": bad,
    }


# ───────────────────────────── B 零坐标 ─────────────────────────────
def check_b():
    agree = 0
    total = 0
    bad = None
    for e in EVENTS:
        for f in EVENTS:
            total += 1
            lhs = cone(e, f)
            rhs = box_cone(null(e), null(f))
            if lhs == rhs:
                agree += 1
            elif bad is None:
                bad = (e, f, lhs, rhs)
    return {"pairs": total, "agree": agree, "all": agree == total, "first_disagreement": bad}


# ───────────────────────────── C 直接后继 ─────────────────────────────
def check_c():
    interior = [(x, t) for t in range(T) for x in range(-L + 1, L)]
    ok = 0
    bad = None
    for e in interior:
        x, t = e
        succ = {(x + dx, t + 1) for dx in (-1, 0, 1)}
        covers = {f for f in EVENTS if cone(e, f)} - {
            f for f in EVENTS if any(cone(e, g) and cone(g, f) for g in EVENTS if g != e and g != f)
        }
        if covers == succ:
            ok += 1
        elif bad is None:
            bad = (e, sorted(covers), sorted(succ))
    # 边界：未来后继数 ≤3
    boundary_ok = all(
        len([f for f in EVENTS if cone(e, f) and f[1] == e[1] + 1 and abs(f[0] - e[0]) <= 1]) <= 3
        for e in EVENTS
    )
    return {
        "interior_events": len(interior),
        "exactly_three": ok,
        "all": ok == len(interior) and boundary_ok,
        "counterexample": bad,
        "boundary_at_most_three": boundary_ok,
    }


# ───────────────────────────── D 区间 ─────────────────────────────
def check_d():
    causal = [(e, f) for e in EVENTS for f in EVENTS if cone(e, f)]
    dt_ge_2 = [(e, f) for e, f in causal if f[1] - e[1] >= 2]
    dt_eq_1 = [(e, f) for e, f in causal if f[1] - e[1] == 1]
    witness_ok = 0
    scan_ok = 0
    for e, f in dt_ge_2:
        # 见证一：直接由 witness 的第二个点给出
        g = witness(e, f)[1]
        if cone(e, g) and cone(g, f):
            witness_ok += 1
        # 见证二：在窗内穷举所有事件
        if any(cone(e, g) and cone(g, f) for g in EVENTS):
            scan_ok += 1
    empty_at_1 = all(not any(cone(e, g) and cone(g, f) for g in EVENTS) for e, f in dt_eq_1)
    return {
        "causal_pairs": len(causal),
        "dt_ge_2": len(dt_ge_2),
        "witness_ok": witness_ok,
        "scan_ok": scan_ok,
        "all": witness_ok == len(dt_ge_2) and scan_ok == len(dt_ge_2) and empty_at_1,
        "dt_eq_1_empty": empty_at_1,
        "dt_eq_1_pairs": len(dt_eq_1),
    }


# ───────────────────────────── E 世界线 ─────────────────────────────
def check_e():
    walks = 2000
    ok = 0
    timelike = nullish = 0
    for _ in range(walks):
        x = 0
        path = [(x, 0)]
        for t in range(1, T + 1):
            dx = rng.choice((-1, 0, 1))
            if dx == 0:
                timelike += 1
            else:
                nullish += 1
            x += dx
            path.append((x, t))
        if worldline(path) and is_chain(path):
            ok += 1
    return {
        "walks": walks,
        "all_chains": ok == walks,
        "ok": ok,
        "timelike_steps": timelike,
        "null_steps": nullish,
    }


# ───────────────────────────── F 生成 ─────────────────────────────
def check_f():
    causal = [(e, f) for e in EVENTS for f in EVENTS if cone(e, f)]
    ok = 0
    bad = None
    for e, f in causal:
        path = witness(e, f)
        inside = all(-L <= x <= L and 0 <= t <= T for x, t in path)
        if worldline(path) and inside and path[0] == e and path[-1] == f and is_chain(path):
            ok += 1
        elif bad is None:
            bad = (e, f, path)
    # 反向：随机世界线的任意两端都可比
    reverse = True
    for _ in range(500):
        x = 0
        path = [(x, 0)]
        for t in range(1, T + 1):
            x += rng.choice((-1, 0, 1))
            path.append((x, t))
        if not all(cone(path[i], path[j]) for i in range(len(path)) for j in range(i + 1, len(path))):
            reverse = False
            break
    return {
        "causal_pairs": len(causal),
        "witness_ok": ok,
        "all": ok == len(causal) and reverse,
        "reverse_worldline_ok": reverse,
        "counterexample": bad,
    }


# ───────────────────────────── G 物质并 ─────────────────────────────
def check_g():
    # 两条静止世界线：x=0 与 x=2
    A = [(0, t) for t in range(T + 1)]
    B = [(2, t) for t in range(T + 1)]
    E = sorted(set(A) | set(B))

    # 并上的诱导序仍是严格偏序
    poset = True
    for e in E:
        for f in E:
            if cone(e, f) and cone(f, e):
                poset = False
            for g in E:
                if cone(e, f) and cone(f, g) and not cone(e, g):
                    poset = False

    # 跨体类空对：(0,0) 与 (2,0)
    spacelike = (not cone((0, 0), (2, 0))) and (not cone((2, 0), (0, 0)))

    # 环境锥序 ≠ 物质链的传递闭包
    chain_A = {(A[i], A[j]) for i in range(len(A)) for j in range(i + 1, len(A))}
    chain_B = {(B[i], B[j]) for i in range(len(B)) for j in range(i + 1, len(B))}
    material_closure = closure(chain_A | chain_B)
    e, f = (0, 0), (2, 2)
    ambient = cone(e, f)
    in_material = (e, f) in material_closure

    # 并上全部事件数、不可比对
    incomparable = sum(
        1 for i, e in enumerate(E) for f in E[i + 1:] if not cone(e, f) and not cone(f, e)
    )
    return {
        "bodies": {"A": "x=0", "B": "x=2", "events": len(E)},
        "induced_poset": poset,
        "spacelike_pair": [(0, 0), (2, 0)],
        "spacelike": spacelike,
        "counterexample": {
            "e": e,
            "f": f,
            "ambient_e_prec_f": ambient,
            "in_material_closure": in_material,
            "verdict": "环境锥序给出 e≺f，物质链的传递闭包不给",
        },
        "incomparable_pairs": incomparable,
    }


# ───────────────────────────── H 对称 ─────────────────────────────
def check_h():
    # 平移：(p,q) 上偶平移，保持物理子格 p≡q (mod 2)
    a, b = 2, -2
    trans_ok = all(
        box_cone(u, v) == box_cone((u[0] + a, u[1] + b), (v[0] + a, v[1] + b))
        for u in itertools.product(range(-6, 7), repeat=2)
        for v in itertools.product(range(-6, 7), repeat=2)
    )
    # 交换 (p,q) -> (q,p)（对应 x -> -x，保持物理子格）
    swap_ok = all(
        box_cone(u, v) == box_cone((u[1], u[0]), (v[1], v[0]))
        for u in itertools.product(range(-4, 5), repeat=2)
        for v in itertools.product(range(-4, 5), repeat=2)
    )
    # 3×3 物理方格（(x,t) 的 9 个事件）上的序自同构（穷举 9!）
    grid = [(x, t) for t in range(3) for x in (-1, 0, 1)]
    automorphisms = 0
    for perm in itertools.permutations(grid):
        m = dict(zip(grid, perm))
        if all(cone(e, f) == cone(m[e], m[f]) for e in grid for f in grid):
            automorphisms += 1
    return {
        "translation_preserves": trans_ok,
        "swap_preserves": swap_ok,
        "finite_3x3_automorphisms": automorphisms,
        "expected_two": automorphisms == 2,
    }


# ───────────────────────────── I 尺度 ─────────────────────────────
def check_i():
    # 整体放大 k：保序
    def scaled(e, k):
        return (k * e[0], k * e[1])

    uniform = {
        k: all(cone(e, f) == cone(scaled(e, k), scaled(f, k)) for e in EVENTS for f in EVENTS)
        for k in (2, 3)
    }
    # 非均匀放大 (x,t)->(2x,t)：破序
    def nonuniform(e):
        return (2 * e[0], e[1])

    e, f = (0, 0), (1, 1)  # 零间隔
    broken = cone(e, f) and not cone(nonuniform(e), nonuniform(f))
    return {
        "uniform_scaling_preserves": uniform,
        "nonuniform_counterexample": {
            "e": e,
            "f": f,
            "before": cone(e, f),
            "after": cone(nonuniform(e), nonuniform(f)),
            "verdict": "非均匀放大把零间隔对推到锥外",
        },
        "broken": broken,
    }


def check_j():
    """3×3 物理方格里枚举极大链与零线（对应命题 4.1 的有限版）。"""
    grid = [(x, t) for t in range(3) for x in (-1, 0, 1)]

    def le(e, f):
        return e == f or cone(e, f)

    def chain(S):
        S = list(S)
        return all(
            le(S[i], S[j]) or le(S[j], S[i])
            for i in range(len(S))
            for j in range(i + 1, len(S))
        )

    maximal = []
    for r in range(1, len(grid) + 1):
        for S in itertools.combinations(grid, r):
            if not chain(S):
                continue
            if any(chain(set(S) | {g}) for g in grid if g not in S):
                continue
            maximal.append(set(S))

    zero = []
    for S in maximal:
        ok = True
        for u in S:
            for v in S:
                if le(u, v):
                    if not chain({g for g in grid if le(u, g) and le(g, v)}):
                        ok = False
                        break
            if not ok:
                break
        if ok:
            zero.append(S)

    expected = [
        {(-1, 0), (0, 1), (1, 2)},
        {(-1, 2), (0, 1), (1, 0)},
    ]
    return {
        "grid_events": len(grid),
        "maximal_chains": len(maximal),
        "zero_lines": len(zero),
        "expected_two": set(map(frozenset, zero)) == set(map(frozenset, expected)),
        "lines": [sorted(s) for s in zero],
    }


def main():
    res = {
        "window": {"L": L, "T": T, "events": len(EVENTS)},
        "A_poset": check_a(),
        "B_null_coordinates": check_b(),
        "C_covers": check_c(),
        "D_interval": check_d(),
        "E_worldlines": check_e(),
        "F_generation": check_f(),
        "G_matter_union": check_g(),
        "H_symmetry": check_h(),
        "I_scale": check_i(),
        "J_zero_lines": check_j(),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(res, ensure_ascii=False, indent=2))
    print(f"\n写入 {OUT}")


if __name__ == "__main__":
    main()
