"""Zb226 · 区域到种子：核的两类与形状的传递（机器核验）。

对象（全部按 Zb074 的定义）：
  · 记录 R ∈ Z^4_{≥0}（闭合事件的逐顶点计数，Zb074 定义 1.1）；
  · 回写 seed = K R（K ≥ 0，Zb074 定义 2.1）；
  · 形状 s(x) := x − mean(x)·1（零和部分；Zb173 定理 3.1）。

判据组：
  A. 任意核：K ↦ K R 满射（秩一构造），故「从区域来」不携带约束。
  B. K₄ 的 S₄-交换核的交换子维数 = 2（span{I, J}）。
  C. S₄-交换核：K R = aR + bS·1，且 shape(seed) = a·shape(R)。
  D. 完美区域（R ∝ 1）：shape(seed) = 0（常数 seed，无结构）。
  E. 不可达：R=(3,0,0,0) 的像形状只有 (3,−1,−1,−1) 一条线；一般 seed (1,2,3,4) 的形状不在其上。
  F. 维数：形状空间 3 维，像的形状 0 维（一个点），余维 3。
"""
import itertools
import json

import numpy as np

OUT = {}
rows = []


def check(name, cond, detail=""):
    rows.append({"name": name, "pass": bool(cond), "detail": detail})


def shape(x):
    x = np.asarray(x, dtype=float)
    return x - x.mean()


rng = np.random.default_rng(20261214)

# ---------- A. 任意核的满射 ----------
R = np.array([3.0, 0.0, 0.0, 0.0])
s = np.array([0.7, 1.3, 2.1, 0.4])
K = np.outer(s, R) / (R @ R)
check("A1-秩一构造非负", np.all(K >= -1e-15))
check("A2-KR=目标", np.allclose(K @ R, s), str(np.round(K @ R, 6)))
# 随机一组目标做批量检查
ok = True
for _ in range(200):
    s = rng.random(4) + 1e-6
    K = np.outer(s, R) / (R @ R)
    ok &= bool(np.all(K >= -1e-12) and np.allclose(K @ R, s))
check("A3-200组满射", ok)

# ---------- B. S₄ 交换子的维数 ----------
perms = list(itertools.permutations(range(4)))


def pmat(sig):
    P = np.zeros((4, 4))
    for i, j in enumerate(sig):
        P[i, j] = 1.0
    return P


# 未知量 16 个，方程 P K − K P = 0（逐 σ）
A = []
for sig in perms:
    P = pmat(sig)
    # (P K)_{ij} = Σ_k P_ik K_kj； (K P)_{ij} = Σ_k K_ik P_kj
    for i in range(4):
        for j in range(4):
            row = np.zeros(16)
            for k in range(4):
                row[k * 4 + j] += P[i, k]
                row[i * 4 + k] -= P[k, j]
            A.append(row)
A = np.array(A)
u, sv, vt = np.linalg.svd(A)
null_dim = int(np.sum(sv < 1e-10))
check("B1-交换子维数2", null_dim == 2, f"null_dim={null_dim}")
# 基：I 与 J 都在交换子里
I4, J4 = np.eye(4), np.ones((4, 4))
check("B2-IJ在交换子", all(np.allclose(pmat(sg) @ I4, I4 @ pmat(sg)) and
                          np.allclose(pmat(sg) @ J4, J4 @ pmat(sg)) for sg in perms))

# ---------- C. 形状传递 ----------
okC = True
for _ in range(200):
    R = np.abs(rng.random(4)) * 5
    a, b = rng.random(), rng.random()
    K = a * I4 + b * J4
    S = R.sum()
    lhs = K @ R
    rhs = a * R + b * S * np.ones(4)
    okC &= bool(np.allclose(lhs, rhs))
    okC &= bool(np.allclose(shape(lhs), a * shape(R)))
check("C1-KR=aR+bS1", okC)
check("C2-形状=a×形状R", okC)

# ---------- D. 完美区域 ----------
R = np.full(4, 2.5)
a, b = 1.0, 0.3
seed = (a * I4 + b * J4) @ R
check("D1-完美区域给常数seed", np.allclose(seed, seed[0]) and np.allclose(shape(seed), 0),
      str(np.round(seed, 6)))

# ---------- E. 不可达 ----------
R = np.array([3.0, 0.0, 0.0, 0.0])
a, b = 1.0, 0.2
img = shape((a * I4 + b * J4) @ R)
line = img / np.linalg.norm(img)
target = shape(np.array([1.0, 2.0, 3.0, 4.0]))
resid = target - (target @ line) * line
check("E1-像形状方向", np.allclose(img / img[0], np.array([1.0, -1 / 3, -1 / 3, -1 / 3])),
      str(np.round(img, 6)))
check("E2-一般seed不可达", np.linalg.norm(resid) > 0.1, f"残差={np.linalg.norm(resid):.4f}")

# ---------- F. 维数 ----------
# 形状空间 = 零和子空间，维数 3
B = np.array([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1]], dtype=float)
check("F1-形状空间3维", np.linalg.matrix_rank(B) == 3)
# 像的形状：对固定 R，所有 (a,b) 给出同一个形状方向 → 0 维（一个点）
shapes = []
for a in [0.1, 1.0, 3.0]:
    for b in [0.0, 0.5, 2.0]:
        sh = shape((a * I4 + b * J4) @ np.array([3.0, 1.0, 0.0, 0.0]))
        if np.linalg.norm(sh) > 1e-12:
            shapes.append(sh / np.linalg.norm(sh))
check("F2-像形状一个点", all(np.allclose(x, shapes[0]) for x in shapes),
      f"{len(shapes)} 个样本，方向一致")

OUT["checks"] = rows
OUT["n_pass"] = sum(r["pass"] for r in rows)
OUT["n_total"] = len(rows)
OUT["note"] = "A 是「任意核 ⟹ 满射」，C/D 是「对称核 ⟹ 只传形状」；两组合起来是本文的二分。"
print(json.dumps(OUT, ensure_ascii=False, indent=2))
with open("ZeroGPU/results/zb226_region_seed_map.json", "w", encoding="utf-8") as f:
    json.dump(OUT, f, ensure_ascii=False, indent=2)
