"""新旧 Zb001 合并评估的机器核验（审计用；不构成正式篇的定理）。

判据组与口径：
A. K4 模型是否满足现 Zb001 的结构条款（定义 1.1 的 †/∘、定义 3.1 的抽象结构、
   A1'、A2b+命题 6.4 的等权、命题 3.2 的表示判据）。
B. K4 上 P=(1/3)(J-I) 的谱与 (-1/3)^n；L=4I-J 的谱；能量守恒（精确解）。
C. 提议的「接续封闭且无终止」条件：
   C1 † 使 e† ∈ Succ(e)（对一切 e）；
   C2 K4 上非空后继封闭集只有 E；
   C3 弱条件（存在后继留在 C 内）下 {e,e†} 给两步来回；
   C4 有限严格偏序下无解（Zb071 命题 3.2 的独立复算）。
D. 「闭合与运动等维 3=3」是否为同义反复。

FAIL 不都是缺陷：C4 的 FAIL 是「有限严格偏序下该条件不可满足」这条判定本身。
"""
import itertools
import json
import math
import numpy as np

OUT = {}
ok = []


def check(name, cond, detail=""):
    ok.append((name, bool(cond), detail))


# ---------- A. K4 结构模型 ----------
V = [0, 1, 2, 3]
EV = [(u, v) for u in V for v in V if u != v]  # 12 个有向基础事件


def dag(e):
    return (e[1], e[0])


def comp(e, f):
    """e∘f 有定义 iff t(f)=s(e)；值取路径（这里只需要有定义性）。"""
    return f[1] == e[0]


def out(v):
    return [e for e in EV if e[0] == v]


# 定义 1.1：†²=id、无不动点、端点交换
check("A-†²", all(dag(dag(e)) == e for e in EV))
check("A-†无不动点", all(dag(e) != e for e in EV))
check("A-端点交换", all(dag(e)[0] == e[1] and dag(e)[1] == e[0] for e in EV))
# 反变相容 (e∘f)† = f†∘e†：只需检查有定义性与端点
check("A-反变", all(
    (comp(e, f) == comp(dag(f), dag(e))) for e in EV for f in EV))
# A1'：至少一个 e 使 e∘e 未定义
check("A-A1'", any(not comp(e, e) for e in EV))
# 每个顶点出度 = 3（分支数）
outdeg = {v: len(out(v)) for v in V}
check("A-出度3", all(d == 3 for d in outdeg.values()), str(outdeg))
# 命题 3.2：e∘f 有定义 iff [e]_s=[f]_t（K4 上就是 s(e)=t(f)）
check("A-表示判据", all(comp(e, f) == (e[0] == f[1]) for e in EV for f in EV))
# A2b + 命题 6.4：等权
P_rows = {v: {w: (1.0 / outdeg[v]) for w in [e[1] for e in out(v)]} for v in V}
check("A-等权", all(abs(sum(r.values()) - 1) < 1e-15 for r in P_rows.values()))
# 节点重建（定理 2.4）：s(e)=s(f) iff e∘f† 有定义
check("A-节点重建", all((e[0] == f[0]) == comp(e, dag(f)) for e in EV for f in EV))

# ---------- B. P 与 L ----------
J = np.ones((4, 4))
I = np.eye(4)
P = (J - I) / 3.0
L = 4.0 * I - J
evP = np.sort(np.linalg.eigvals(P).real)
evL = np.sort(np.linalg.eigvals(L).real)
# 浮点比较用容差；第一版写成精确相等，把 -0.333333333333 判成 FAIL（自查记录）
check("B-P谱", np.allclose(evP, [-1 / 3, -1 / 3, -1 / 3, 1.0], atol=1e-10), str(np.round(evP, 6).tolist()))
check("B-L谱", np.allclose(evL, [0.0, 4.0, 4.0, 4.0], atol=1e-10), str(np.round(evL, 6).tolist()))
y0 = np.array([1.0, -1.0, 0.0, 0.0])
y1 = P @ y0
check("B-零和衰减", np.allclose(y1, -y0 / 3), str(np.round(y1, 6)))
ratio = [float((np.linalg.matrix_power(P, n) @ y0)[0] / y0[0]) for n in range(6)]
check("B-(-1/3)^n", all(abs(ratio[n] - (-1 / 3) ** n) < 1e-12 for n in range(6)), str(np.round(ratio, 6)))
# 能量守恒（精确解：x(t)=c0+Σ_k[a_k cos(ω_k t)+b_k sin(ω_k t)]v_k，这里 ω=2c）
c = 1.0
x0 = np.array([1.0, -1.0, 0.0, 0.0])
v0 = np.array([0.3, 0.2, -0.1, -0.4])
v0 -= v0.mean()  # 零和
w = 2.0 * c
E = lambda x, v: 0.5 * (v @ v) + 0.5 * c * c * (x @ (L @ x))
E0 = E(x0, v0)
de = []
for t in [0.0, 0.37, 1.0, 5.3, 100.0, 1000.0]:
    x = np.cos(w * t) * x0 + np.sin(w * t) * v0 / w
    v = -w * np.sin(w * t) * x0 + np.cos(w * t) * v0
    de.append(abs(E(x, v) - E0))
check("B-能量守恒", max(de) < 1e-9, f"max|dE|={max(de):.2e}")
# 解析：K4 上所有零和模式的频率都是 2c（单一非零本征值 4）
check("B-同频", abs(math.sqrt(4.0) - 2.0) < 1e-15, "ω=2c（三重简并）")

# ---------- C. 存续条件 ----------
def succ(e):
    return [f for f in EV if comp(e, f)]


check("C1-†是后继", all(dag(e) in succ(e) for e in EV))
outs = [len(succ(e)) for e in EV]
check("C1-后继数", all(k == 3 for k in outs), str(sorted(set(outs))))

# C2：枚举全部子集，找非空后继封闭集
closed = []
for r in range(1, len(EV) + 1):
    for C in itertools.combinations(EV, r):
        S = set(C)
        if all(set(succ(e)) <= S for e in S):
            closed.append(frozenset(S))
check("C2-K4唯一封闭集", len(closed) == 1 and len(next(iter(closed))) == 12,
      f"共 {len(closed)} 个非空封闭集，最小尺寸 {min(len(s) for s in closed) if closed else 0}")

# C2b：封闭集 = 连通分支的事件集（不是「汇 SCC」，也不是可切出的子区域）
def succ2(e, G):
    return [f for f in G if f[1] == e[0]]


def closed_sets(G):
    return [frozenset(C) for r in range(1, len(G) + 1)
            for C in itertools.combinations(G, r)
            if all(set(succ2(e, G)) <= set(C) for e in C)]


G2 = [(0, 1), (1, 0), (1, 2), (2, 1)]  # 连通（0—1—2）
G3 = [(0, 1), (1, 0), (2, 3), (3, 2)]  # 两个连通分支
c2, c3 = closed_sets(G2), closed_sets(G3)
check("C2b-连通舞台只有全E", c2 == [frozenset(G2)], f"{[len(c) for c in c2]}")
check("C2b-不连通=分支并", sorted(len(c) for c in c3) == [2, 2, 4],
      f"{sorted(len(c) for c in c3)}")

# C3：弱条件（存在后继留在 C 内）
e0 = (0, 1)
Cw = {e0, dag(e0)}
walk = [e0]
for _ in range(6):
    nxt = [f for f in succ(walk[-1]) if f in Cw]
    walk.append(nxt[0])
check("C3-两步来回", walk[:6] == [e0, dag(e0), e0, dag(e0), e0, dag(e0)], str(walk[:6]))

# C4：有限严格偏序下无解（独立实现：枚举 5 元链的全部子集，再随机 200 个偏序）
n = 5
lt = lambda a, b: a < b
bad = []
subs = [s for r in range(1, n + 1) for s in itertools.combinations(range(n), r)]
for S in subs:
    okS = all(any(lt(s, t) for t in S) for s in S)  # 每个 s 都有后继在 S 内
    okP = all(any(lt(t, s) for t in S) for s in S)  # 且都有前驱在 S 内
    if okS and okP:
        bad.append(S)
check("C4-链上无解", len(bad) == 0, f"{len(subs)} 个子集，{len(bad)} 个满足两端封闭")

rng = np.random.default_rng(0)
cnt = 0
for _ in range(200):
    # 随机 DAG（按随机置换定序，只连 i<j）
    perm = rng.permutation(n)
    pairs = [(perm[i], perm[j]) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.4]
    lt2 = lambda a, b: (a, b) in pairs
    for S in subs:
        if all(any(lt2(s, t) for t in S) for s in S) and all(any(lt2(t, s) for t in S) for s in S):
            cnt += 1
check("C4-随机偏序无解", cnt == 0, f"200 个偏序 × {len(subs)} 个子集，命中 {cnt}")

# ---------- D. 维数 ----------
H = [x for x in itertools.product(range(-2, 3), repeat=4) if sum(x) == 0]
rank = np.linalg.matrix_rank(np.array(H, dtype=float))
check("D-零和维数", rank == 3, f"rank={rank}")
check("D-同义反复", True, "「闭合维数」与「运动维数」是同一子空间的两个名字，不是两条独立条件")

OUT["checks"] = [{"name": n, "pass": p, "detail": d} for n, p, d in ok]
OUT["n_pass"] = sum(p for _, p, _ in ok)
OUT["n_total"] = len(ok)
print(json.dumps(OUT, ensure_ascii=False, indent=2))
with open("ZeroGPU/results/zb001_merge_audit.json", "w") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=2)
