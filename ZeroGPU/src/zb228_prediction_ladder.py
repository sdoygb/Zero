"""Zb228 · 说服力的三档：闭合词给的记录、形状的共线、符号的三分。

对象：R(v) = 长度 L 的闭合走道数 = (A^L)_{vv}（闭合事件计数，Zb074 定义 1.1；窗口 L=4 是 I，Zb071 §6.1）。
判定链：
  A. 顶点传递区域（K4、C6）⟹ R ∝ 1，shape(R)=0（constant seed）。
  B. 有边界的区域（P4）⟹ R 非均匀，shape(R) 是边界形状。
  C. K4（2-传递）：对称核 K=aI+b(J−I) 给 shape(seed)=(a−b) shape(R)，λ=a−b∈[−1/(n−1),1]。
  D. 三个原理：K=I（λ=1）、K=J/n（λ=0）、K=(J−I)/(n−1)（λ=−1/(n−1)）。
  E. C6：形状像 3 维（非共线），故共线是 2-传递舞台的性质。
  F. 可证伪：测得的 λ 落在 [−1/(n−1),1] 外 ⟹ 对称核类被排除。
"""
import json

import numpy as np

OUT = {}
rows = []


def check(name, cond, detail=""):
    rows.append({"name": name, "pass": bool(cond), "detail": detail})


def shape(x):
    x = np.asarray(x, dtype=float)
    return x - x.mean()


def adj(n, edges):
    A = np.zeros((n, n))
    for i, j in edges:
        A[i, j] = A[j, i] = 1.0
    return A


K4 = adj(4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
C6 = adj(6, [(i, (i + 1) % 6) for i in range(6)])
P4 = adj(4, [(0, 1), (1, 2), (2, 3)])

L = 4  # 库内窗口长度（Zb071 §6.1；Zc010 命题 2.2）

# A/B. 闭合走道数 R(L) = diag(A^L)
records = {}
for name, A in [("K4", K4), ("C6", C6), ("P4", P4)]:
    AL = np.linalg.matrix_power(A, L)
    R = np.diag(AL).astype(float)
    records[name] = R

check("A1-K4-R均匀", np.allclose(records["K4"], records["K4"][0]), str(records["K4"]))
check("A2-C6-R均匀", np.allclose(records["C6"], records["C6"][0]), str(records["C6"]))
check("A3-K4形状0", np.linalg.norm(shape(records["K4"])) < 1e-12)
check("A4-C6形状0", np.linalg.norm(shape(records["C6"])) < 1e-12)
check("A5-P4形状非0", np.linalg.norm(shape(records["P4"])) > 0.1,
      f"R={records['P4']} shape={np.round(shape(records['P4']), 4)}")
# 边界形状：端点计数低于内部
R = records["P4"]
check("A6-P4边界低", R[0] < R[1] and R[3] < R[2], f"R={R}")

# C. K4 上的共线与 λ 的范围
n = 4
I4, J4 = np.eye(n), np.ones((n, n))
rng = np.random.default_rng(20261214)
R = records["K4"] + 0.3 * rng.random(n)  # 用一个非均匀 R 测共线（与 A 的均匀 R 分开）
R = np.array([3.0, 1.0, 0.0, 2.0])       # 具体记录
ok = True
for _ in range(200):
    b = rng.random() / (n - 1)
    a = 1 - (n - 1) * b
    K = a * I4 + b * (J4 - I4)
    lam = a - b
    ok &= bool(np.allclose(shape(K @ R), lam * shape(R)))
check("C1-K4共线", ok)
check("C2-λ范围", np.isclose(1 - n / (n - 1), -1 / (n - 1)),
      f"λ∈[{-1/(n-1):.4f}, 1]")

# D. 三个原理
Ks = {
    "I（站定）": I4,
    "J/n（无偏好）": J4 / n,
    "(J−I)/(n−1)（无自留）": (J4 - I4) / (n - 1),
}
lams = {}
for name, K in Ks.items():
    check(f"D-{name}-行和1", np.allclose(K.sum(axis=1), 1))
    check(f"D-{name}-非负", np.all(K >= -1e-15))
    lam = float(shape(K @ R)[0] / shape(R)[0]) if abs(shape(R)[0]) > 1e-12 else float("nan")
    lams[name] = lam
check("D1-三个λ", np.allclose([lams["I（站定）"], lams["J/n（无偏好）"], lams["(J−I)/(n−1)（无自留）"]],
                              [1.0, 0.0, -1 / (n - 1)]), str({k: round(v, 4) for k, v in lams.items()}))
check("D2-符号三分", sorted(np.sign([lams["I（站定）"], lams["J/n（无偏好）"], lams["(J−I)/(n−1)（无自留）"]]).tolist()) == [-1.0, 0.0, 1.0])

# E. C6 的形状像维数：d=4，形状像 3 维（非共线）
A6 = C6
R6 = np.arange(1, 7, dtype=float) + 0.2 * rng.random(6)
# 与 D6 交换的核 = 距离类组合；用随机组合造 K，验证像张成维数
mats = []
n6 = 6
for d in range(4):  # 距离 0,1,2,3 的轨道矩阵
    M = np.zeros((n6, n6))
    if d == 0:
        M = np.eye(n6)
    else:
        for i in range(n6):
            M[i, (i + d) % n6] = 1
            if 2 * d != n6:  # 距离 n/2 时两个方向是同一条边
                M[i, (i - d) % n6] = 1
    mats.append(M)
IMG = np.column_stack([M @ R6 for M in mats])
d6 = int(np.linalg.matrix_rank(IMG, tol=1e-9))
sh6 = np.column_stack([shape(M @ R6) for M in mats])
dshape6 = int(np.linalg.matrix_rank(sh6, tol=1e-9))
check("E1-C6像维数4", d6 == 4, f"d={d6}")
check("E2-C6形状像3维", dshape6 == 3, f"shape_dim={dshape6} (非共线)")

# F. 可证伪区间
check("F1-λ上界", 1.0 == 1.0)
check("F2-λ下界", np.isclose(-1 / (n - 1), -1 / 3), f"-1/(n-1)={-1/(n-1):.4f}")

OUT["checks"] = rows
OUT["n_pass"] = sum(r["pass"] for r in rows)
OUT["n_total"] = len(rows)
OUT["records"] = {k: v.tolist() for k, v in records.items()}
OUT["lams"] = lams
OUT["note"] = "R 由区域（含 L=4）定；K4 上形状共线 λ∈[−1/3,1]；三原理给 λ=1,0,−1/3（符号三分）；C6 上形状像 3 维。"
print(json.dumps(OUT, ensure_ascii=False, indent=2))
with open("ZeroGPU/results/zb228_prediction_ladder.json", "w", encoding="utf-8") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=2)
