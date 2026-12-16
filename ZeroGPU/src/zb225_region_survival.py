"""Zb225 · 区域与存续：接续封闭的分类（机器核验）。

口径：
  · 结构 = Zb001 定义 1.1 的有向事件图（含反向对合 †）；
  · 区域 C ⊆ E；接续封闭 = ∀e∈C, Succ(e) ⊆ C，其中 Succ(e) = {f : e∘f 有定义}；
  · 终止事件 = Succ(e) = ∅。

判据组：
  A. 结构事实：接续集 P(e)={f : e∘f 有定义} = In(s(e))（Zb001 定义 1.1 的次序是
     f 在前、e 在后）；e† ∈ P(e)；每个顶点有出事件，故 P(e) 非空。
  B. 分类（定理 1.3）：K₄ 上非空接续封闭集只有 E；不连通舞台是分支之并。
  C. 无限接续（定理 3.1）：e, e†, e, … 是无限可复合链；它按无向边计是零流（Zb071 命题 4.3）。
  D. 有限偏序（判定 3.1）：有限严格偏序里没有非空「两端封闭」集（Zb071 命题 3.2）。
  E. 非零流需要圈（判定 3.2 的指针）：树 β₁=0；K₄ β₁=3。

FAIL 不都是缺陷：D 的「无解」是它要报的判定本身。
"""
import itertools
import json

import numpy as np

OUT = {}
rows = []


def check(name, cond, detail=""):
    rows.append({"name": name, "pass": bool(cond), "detail": detail})


# ---------- A. 结构事实 ----------
V = [0, 1, 2, 3]
EV = [(u, v) for u in V for v in V if u != v]


def dag(e):
    return (e[1], e[0])


def succ(e, E):
    return [f for f in E if f[1] == e[0]]


check("A1-†对合", all(dag(dag(e)) == e for e in EV))
check("A2-†无不动点", all(dag(e) != e for e in EV))
check("A3-接续集=In(s)", all(sorted(succ(e, EV)) == sorted([f for f in EV if f[1] == e[0]]) for e in EV))
e0_ = (0, 1)
check("A3b-不是Out(t)", sorted(succ(e0_, EV)) != sorted([f for f in EV if f[0] == e0_[1]]),
      f"P(e)={sorted(succ(e0_, EV))}；Out(t(e))={sorted([f for f in EV if f[0] == e0_[1]])}")
check("A4-†是后继", all(dag(e) in succ(e, EV) for e in EV))
check("A5-每点有出事件", all(len([e for e in EV if e[0] == v]) > 0 for v in V))
check("A6-无终止事件", all(len(succ(e, EV)) > 0 for e in EV), str(sorted({len(succ(e, EV)) for e in EV})))

# ---------- B. 分类 ----------
def closed_sets(E):
    out = []
    for r in range(1, len(E) + 1):
        for C in itertools.combinations(E, r):
            S = set(C)
            if all(set(succ(e, E)) <= S for e in S):
                out.append(frozenset(S))
    return out


c4 = closed_sets(EV)
check("B1-K₄唯一封闭集", len(c4) == 1 and len(next(iter(c4))) == 12,
      f"{len(c4)} 个非空封闭集，尺寸 {sorted(len(c) for c in c4)}")

# 不连通：两个独立的分支（每条无向边两个方向）
G2 = [(0, 1), (1, 0), (2, 3), (3, 2)]
c2 = closed_sets(G2)
check("B2-不连通=分支并", sorted(len(c) for c in c2) == [2, 2, 4],
      f"封闭集尺寸 {sorted(len(c) for c in c2)}")

# 连通但非完全：环 C6（双向）
G6 = [(i, (i + 1) % 6) for i in range(6)] + [((i + 1) % 6, i) for i in range(6)]
c6 = closed_sets(G6)
check("B3-连通环唯一", len(c6) == 1 and len(next(iter(c6))) == 12,
      f"{len(c6)} 个，尺寸 {[len(c) for c in c6]}")

# 随机连通图（双向）上的分类对照
rng = np.random.default_rng(20261213)
bad = 0
for _ in range(50):
    n = 5
    # 随机生成连通无向图
    edges = set()
    for v in range(1, n):
        u = int(rng.integers(0, v))
        edges.add((u, v))
    for u in range(n):
        for v in range(u + 1, n):
            if rng.random() < 0.4:
                edges.add((u, v))
    E = [(u, v) for (u, v) in edges] + [(v, u) for (u, v) in edges]
    cs = closed_sets(E)
    if len(cs) != 1 or len(next(iter(cs))) != len(E):
        bad += 1
check("B4-随机连通图唯一", bad == 0, f"50 个图，{bad} 个出现真子封闭集")

# ---------- C. 无限走道与零流 ----------
e0 = (0, 1)
walk = [e0]
for _ in range(11):
    walk.append(dag(walk[-1]))
check("C1-两步来回", walk[:6] == [e0, dag(e0), e0, dag(e0), e0, dag(e0)], str(walk[:6]))
# 零流：沿无向边统计正反向净次数
flow = {}
for a, b in walk:
    key = (min(a, b), max(a, b))
    flow[key] = flow.get(key, 0) + (1 if a < b else -1)
check("C2-零流", all(v == 0 for v in flow.values()), str(flow))

# ---------- D. 有限严格偏序的端点 ----------
n = 5
subs = [s for r in range(1, n + 1) for s in itertools.combinations(range(n), r)]
chain_hits = [S for S in subs
              if all(any(x < y for y in S) for x in S) and all(any(y < x for y in S) for x in S)]
check("D1-链上无解", len(chain_hits) == 0, f"{len(subs)} 个子集，{len(chain_hits)} 个两端封闭")

hits = 0
for _ in range(200):
    perm = rng.permutation(n)
    pairs = {(int(perm[i]), int(perm[j])) for i in range(n) for j in range(i + 1, n)
             if rng.random() < 0.4}
    lt = lambda a, b: (a, b) in pairs
    for S in subs:
        if all(any(lt(x, y) for y in S) for x in S) and all(any(lt(y, x) for y in S) for x in S):
            hits += 1
check("D2-随机偏序无解", hits == 0, f"200 个偏序 × {len(subs)} 个子集，命中 {hits}")

# ---------- E. β₁ 与圈 ----------
def beta1(nv, ne):
    return ne - nv + 1  # 连通


check("E1-K₄的β₁", beta1(4, 6) == 3, f"β₁={beta1(4, 6)}")
check("E2-树的β₁", beta1(5, 4) == 0, f"β₁={beta1(5, 4)}")

OUT["checks"] = rows
OUT["n_pass"] = sum(r["pass"] for r in rows)
OUT["n_total"] = len(rows)
OUT["note"] = "D 组 0 命中是判定本身（有限严格偏序无两端封闭集），不是缺陷。"
print(json.dumps(OUT, ensure_ascii=False, indent=2))
with open("ZeroGPU/results/zb225_region_survival.json", "w", encoding="utf-8") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=2)
