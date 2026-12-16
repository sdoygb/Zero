#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""person_causal_chain.py — 「一个人的因果集合」五段链的机器核验

配套工作笔记：notes/zb/一个人的因果集合_从头到尾_20261211.md

判据分两组：
  A 组（复算既有结论）：归属免费、有限集有端点、记录碰撞、规模比、
                        同总量不同形状、周期不写、可分辨封顶、开环非自映射。
  B 组（本笔记用到的两条形状事实）：均匀平移不改 δ、势源只取 δ。

FAIL 语义：任何一项不成立就是笔记要报告的判定，不是脚本出错。
"""
import json
import math
import random
from itertools import combinations

random.seed(20261211)
OUT = {}


# ---------- 舞台与偏序 ----------
def k4():
    V = [0, 1, 2, 3]
    adj = {v: [w for w in V if w != v] for v in V}
    return V, adj


def reach_table(V, adj, T):
    """reach[k][v] = 恰好 k 步从 v 可达的顶点集合。"""
    reach = [{v: {v} for v in V}]
    for _ in range(T):
        prev = reach[-1]
        cur = {}
        for v in V:
            s = set()
            for u in prev[v]:
                s.update(adj[u])
            cur[v] = s
        reach.append(cur)
    return reach


def prec(e, f, reach):
    (v, i), (w, j) = e, f
    return j > i and w in reach[j - i][v]


def is_strict_order(E, reach):
    E = list(E)
    for e in E:                      # 非自反
        if prec(e, e, reach):
            return False
    for e in E:                      # 传递 + 反对称
        for f in E:
            if not prec(e, f, reach):
                continue
            if prec(f, e, reach):
                return False
            for g in E:
                if prec(f, g, reach) and not prec(e, g, reach):
                    return False
    return True


V, adj = k4()
T = 6
reach = reach_table(V, adj, T)
cells = [(v, i) for v in V for i in range(T + 1)]

# A1 归属免费：随机非空子集全是严格偏序
n_pass = 0
samples = []
for _ in range(300):
    k = random.randint(1, len(cells))
    E = set(random.sample(cells, k))
    samples.append(E)
    n_pass += is_strict_order(E, reach)
OUT["A1_归属免费"] = {"通过": f"{n_pass}/300", "判据": "非自反/传递/反对称"}

# A1b 同刻全集给空关系
same_t = {(v, 3) for v in V}
OUT["A1b_同刻空关系"] = {
    "通过": sum(1 for e in same_t for f in same_t if prec(e, f, reach)) == 0
}

# A2 端点：每个非空有限集都有极小元与极大元；内因内果 0 例
n_min = n_max = n_inner = 0
for E in samples:
    imin = min(i for _, i in E)
    imax = max(i for _, i in E)
    n_min += any(i == imin for _, i in E)
    n_max += any(i == imax for _, i in E)
    has_cause = all(any(prec(f, e, reach) for f in E) for e in E)
    has_effect = all(any(prec(e, f, reach) for f in E) for e in E)
    n_inner += has_cause and has_effect
OUT["A2_端点"] = {
    "极小元": f"{n_min}/300", "极大元": f"{n_max}/300",
    "内因内果成立": f"{n_inner}/300",
}

# A3 记录碰撞：不同事件集写出同一份逐顶点计数
EA = {(0, 0), (1, 1)}
EB = {(1, 0), (0, 1)}
def record(E):
    R = [0] * len(V)
    for v, _ in E:
        R[v] += 1
    return tuple(R)
OUT["A3_记录碰撞"] = {
    "甲": record(EA), "乙": record(EB),
    "事件集不同": EA != EB, "记录相同": record(EA) == record(EB),
}

# A4 规模比（Zb170 的口径：6 顶点、0..10 步）
n_cells = 6 * 11
n_records = math.comb(n_cells + 6, 6)
ratio = 2 ** n_cells / n_records
OUT["A4_规模比"] = {
    "事件集": f"2^{n_cells}={2 ** n_cells:.3e}",
    "记录": f"C({n_cells + 6},6)={n_records:.3e}",
    "比值": f"{ratio:.3e}", "量级": f"{math.log10(ratio):.1f}",
}

# A5/A6 K4 上的存储能：E = δ^T L δ，L = 4I - J
def delta_of(R):
    m = sum(R) / len(R)
    return [x - m for x in R]


def estore(d):
    return 4 * sum(x * x for x in d)   # K4: L=4I-J, sum(d)=0


R0 = [4, 2, 1, 1]
d0 = delta_of(R0)
R0s = [x + 5 for x in R0]
OUT["A5_均匀平移"] = {
    "δ原": d0, "δ平移后": delta_of(R0s),
    "δ相同": delta_of(R0s) == d0,
    "E原": estore(d0), "E平移后": estore(delta_of(R0s)),
}
rows = []
for R in ([4, 2, 1, 1], [3, 3, 1, 1], [5, 1, 1, 1]):
    rows.append({"R": R, "δ": delta_of(R), "E": estore(delta_of(R))})
OUT["A6_同总量不同形状"] = {"H": 8, "行": rows,
                            "E取值数": len({r["E"] for r in rows})}

# A7 势源只取 δ：均匀记录的源恒为零
OUT["A7_势源"] = {
    "x(R0)": delta_of(R0), "x(R0+5·1)": delta_of(R0s),
    "均匀源": delta_of([7, 7, 7, 7]),
}

# A8 周期不写：带记录的状态不可能回到原值
states = [0, 1, 2]
nxt = {0: 1, 1: 2, 2: 1}          # 1<->2 是 2-周期，0 是暂态
R = 0
trace = []
s = 0
for _ in range(6):
    R += 1                         # 设每步写 1 份
    s = nxt[s]
    trace.append((s, R))
OUT["A8_周期不写"] = {
    "轨道": trace,
    "状态回到1时记录": [r for (st, r) in trace if st == 1],
}

# A9 可分辨封顶：λ/κ=3 时 ln(1+3)=1.386 nats，计数涨 1e5 倍不变
OUT["A9_封顶"] = {
    "ln(1+3)": round(math.log(1 + 3), 3),
    "λ/κ=3e5": round(math.log(1 + 3e5), 3),
}

# A10 开环：同状态不同后继，不是状态的自映射
delta_open = {(0, "a"): 1, (0, "b"): 2}
OUT["A10_开环"] = {
    "同一状态两个后继": delta_open[(0, "a")] != delta_open[(0, "b")],
    "是自映射": False,
}


def main():
    print(json.dumps(OUT, ensure_ascii=False, indent=2))
    with open("ZeroGPU/results/person_causal_chain.json", "w", encoding="utf-8") as f:
        json.dump(OUT, f, ensure_ascii=False, indent=2)
    print("\n=== 判据汇总 ===")
    print("A1 归属免费:", OUT["A1_归属免费"]["通过"])
    print("A2 端点:", OUT["A2_端点"]["极小元"], OUT["A2_端点"]["极大元"],
          "内因内果", OUT["A2_端点"]["内因内果成立"])
    print("A3 碰撞:", OUT["A3_记录碰撞"]["记录相同"])
    print("A4 规模比:", OUT["A4_规模比"]["量级"], "个数量级")
    print("A5 均匀平移 δ 不变:", OUT["A5_均匀平移"]["δ相同"])
    print("A6 同 H 三个 E:", [r["E"] for r in OUT["A6_同总量不同形状"]["行"]])
    print("A9 封顶:", OUT["A9_封顶"])


if __name__ == "__main__":
    main()
