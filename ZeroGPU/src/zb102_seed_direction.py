#!/usr/bin/env python3
"""Zb102 核验：seed 的偶极方向在各向同性/非各向同性核下的行为。

用法：python3 ZeroGPU/src/zb102_seed_direction.py
只依赖标准库（纯 Python 线性代数）。

检验两件事：
  1. 5x5x5 立方格：自指/一跳/全局/单向核作用在三种记录上的偶极角；
  2. K4：完全图（一跳）核把偶极翻转（180°，仍共线），全局核归零。
"""


def dipole(points, s):
    n = len(points)
    cx = sum(p[0] for p in points) / n
    cy = sum(p[1] for p in points) / n
    cz = sum(p[2] for p in points) / n
    dx = sum((p[0] - cx) * v for p, v in zip(points, s))
    dy = sum((p[1] - cy) * v for p, v in zip(points, s))
    dz = sum((p[2] - cz) * v for p, v in zip(points, s))
    return (dx, dy, dz)


def angle(a, b):
    na = sum(x * x for x in a) ** 0.5
    nb = sum(x * x for x in b) ** 0.5
    if na < 1e-12 or nb < 1e-12:
        return None
    c = sum(x * y for x, y in zip(a, b)) / (na * nb)
    c = max(-1.0, min(1.0, c))
    import math
    return math.degrees(math.acos(c))


def cubic_case(L=5):
    pts = [(i, j, k) for i in range(L) for j in range(L) for k in range(L)]
    n = len(pts)
    idx = {p: m for m, p in enumerate(pts)}

    # 核（作用于逐顶点向量）
    def apply(K, s):
        return [sum(K[m][q] * s[q] for q in range(n)) for m in range(n)]

    I = [[1.0 if m == q else 0.0 for q in range(n)] for m in range(n)]
    A = [[0.0] * n for _ in range(n)]
    Ax = [[0.0] * n for _ in range(n)]
    for m, (i, j, k) in enumerate(pts):
        for di, dj, dk in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
            q = (i + di, j + dj, k + dk)
            if q in idx:
                A[m][idx[q]] = 1.0
        for di in (1, -1):
            q = (i + di, j, k)
            if q in idx:
                Ax[m][idx[q]] = 1.0
    J = [[1.0 / n] * n for _ in range(n)]
    Dx = [[I[m][q] + 0.5 * Ax[m][q] for q in range(n)] for m in range(n)]

    shapes = {
        "uniform": [1.0] * n,
        "x-grad": [float(p[0]) for p in pts],
        "body-diag": [float(p[0] + p[1] + p[2]) for p in pts],
    }
    kernels = {"I": I, "A": A, "J": J, "Dx": Dx}

    print("== 5x5x5 立方 ==")
    for name, R in shapes.items():
        dR = dipole(pts, R)
        row = []
        for kn, K in kernels.items():
            ds = dipole(pts, apply(K, R))
            a = angle(ds, dR)
            row.append(f"{kn}={'-' if a is None else f'{a:.2f}deg'}")
        print(f"{name:10s} dR={tuple(round(x,1) for x in dR)}  " + "  ".join(row))


def k4_case():
    # 正四面体四顶点
    pts = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    n = 4
    # 一跳核：完全图（非对角全 1）
    A = [[0.0 if m == q else 1.0 for q in range(n)] for m in range(n)]
    J = [[0.25] * n for _ in range(n)]

    def apply(K, s):
        return [sum(K[m][q] * s[q] for q in range(n)) for m in range(n)]

    R = [1.0, 0.0, 0.0, 0.0]
    dR = dipole(pts, R)
    print("\n== K4 ==")
    for kn, K in {"A": A, "J": J}.items():
        ds = dipole(pts, apply(K, R))
        a = angle(ds, dR)
        print(f"K={kn}: dR={tuple(round(x,2) for x in dR)}  ds={tuple(round(x,2) for x in ds)}  "
              f"angle={'zero' if a is None else f'{a:.2f}deg'}")


def distortion():
    import math
    print("\n== 1.55 deg deviation: shear vs tetragonal ==")
    print(f"shear delta=1.55deg -> plane angle {90-1.55:.2f}deg")
    c = math.tan(math.radians(88.45))
    print(f"tetragonal: required c/a = {c:.3f} (eps = {c-1:.3f})")
    for eps in (0, 1, 10, 36):
        print(f"  eps={eps}: arctan(1+eps) = {math.degrees(math.atan(1+eps)):.2f}deg")
    a = math.sqrt(2) - 1
    r = a * a
    print("16-slot natural mappings:")
    print(f"  2*pi*r      = {math.degrees(2*math.pi*r):.2f}deg")
    print(f"  arccos(r)   = {math.degrees(math.acos(r)):.2f}deg")
    print(f"  r (rad)     = {math.degrees(r):.2f}deg")
    print(f"  a^3         = {math.degrees(a**3):.2f}deg")
    print(f"  a^4         = {math.degrees(a**4):.3f}deg")
    print(f"  a^5         = {math.degrees(a**5):.3f}deg")
    print(f"  r/(2*pi)    = {math.degrees(r/(2*math.pi)):.3f}deg (ad hoc)")


if __name__ == "__main__":
    cubic_case()
    k4_case()
    distortion()
