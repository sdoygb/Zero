#!/usr/bin/env python3
"""Zb222 的实例：1D XY 链（零磁化扇区）上把贫瘠高原判据算到底。

模型：H = Σ_i (XX+YY)/2（周期边界，n 偶），限制到 ΣZ=0 扇区（平衡词）。
三种相位参数化（初态均为平衡词上的均匀模长）：
  A. 面积相位族（标签锁定，1 参数）：|ψ_θ> = N^{-1/2} Σ_w e^{iθ a(w)}|w>
  B. 逐词相位族（N 参数）：|ψ_φ> = N^{-1/2} Σ_w e^{iφ_w}|w>
  C. 线性逐点相位族（n 参数）：|ψ_θ> = N^{-1/2} Σ_w e^{iΣ_k θ_k w_k}|w>

判据组：
  P1  面积族梯度方差 = 标签转移公式 (1/N²)Σ_d c_d²d²（数值 vs 公式，相对差 < 1e-6）
  P2  面积族 Var_θ[∂θE] 随 n 按 n² 增长（拟合斜率 ≈ 2）
  P3  逐词族每个参数的梯度方差 ≈ 2n/N²（指数抑制，与 N^{-2} 同阶）
  P4  线性族每个方向的梯度方差为 O(1)（不随 N 指数衰减）
  P5  Adam 优化线性族：约 360 步收敛，末梯度 ~1e-15，末能量 ≥ 84% E0
判定组：
  D1  XY 链（局域代价）的标签转移只落在 λ=±2 与 ±(2n-2) 上 → 标签锁定族无 BP
  D2  逐词相位族（最一般参数化）的梯度按 1/N² 抑制 → 这就是 BP 的来源
  D3  余下差距是表达性（1 参数族能量 85–94% E0、保真度 0.62–0.97），不是 BP
FAIL ＝ 若某族出现指数抑制，即 D2 成立（本脚本要报的判定之一）。
"""
import numpy as np, itertools, json, os, sys

def balanced_words(n):
    out = []
    for pos in itertools.combinations(range(n), n // 2):
        w = [-1] * n
        for i in pos:
            w[i] = 1
        out.append(tuple(w))
    return out

def area(w):
    s = 0; a = 0
    for x in w:
        s += x; a += s
    return a

def build_H(n, periodic=True):
    words = balanced_words(n)
    idx = {w: i for i, w in enumerate(words)}
    N = len(words)
    H = np.zeros((N, N))
    bonds = [(i, (i + 1) % n) for i in range(n)] if periodic else [(i, i + 1) for i in range(n - 1)]
    for w, i in idx.items():
        for (a, b) in bonds:
            if w[a] != w[b]:
                w2 = list(w); w2[a], w2[b] = w2[b], w2[a]; w2 = tuple(w2)
                H[i, idx[w2]] += 1.0
    return words, H

def area_family(words, H, ngrid=4000):
    N = len(H)
    A = np.array([area(w) for w in words], dtype=float)
    ii, jj = H.nonzero()
    h = H[ii, jj]
    d = A[jj] - A[ii]
    th = np.linspace(0, 2 * np.pi, ngrid, endpoint=False)
    Ep = -(np.sin(np.outer(th, d)) @ (h * d)) / N
    var_num = float(np.mean(Ep ** 2))
    coef = {}
    for dd, hh in zip(d, h):
        coef[round(float(dd), 6)] = coef.get(round(float(dd), 6), 0.0) + float(hh)
    var_formula = float(sum(c * c * dd * dd for dd, c in coef.items()) / (N * N))
    Ecur = np.cos(np.outer(th, d)) @ h / N
    i0 = int(np.argmin(Ecur))
    return var_num, var_formula, coef, float(Ecur[i0]), float(th[i0])

def word_family_var(words, H, nrep=300, seed=0):
    rng = np.random.default_rng(seed)
    N = len(H)
    ii, jj = H.nonzero()
    h = H[ii, jj]
    vals = []
    for _ in range(nrep):
        phi = rng.uniform(0, 2 * np.pi, N)
        g = 2 * np.bincount(ii, weights=h * np.sin(phi[jj] - phi[ii]), minlength=N) / N
        vals.append(g)
    return float(np.mean(np.concatenate(vals) ** 2))

def linear_family_var(words, H, ntheta=200, seed=1):
    rng = np.random.default_rng(seed)
    N = len(H)
    W = np.array(words, dtype=float)
    ii, jj = H.nonzero()
    h = H[ii, jj]
    dW = W[jj] - W[ii]
    G = []
    for _ in range(ntheta):
        th = rng.uniform(-np.pi, np.pi, W.shape[1])
        G.append(-(dW.T @ (h * np.sin(dW @ th))) / N)
    G = np.array(G)
    return float(G.var()), float(np.max(np.abs(G)))

def optimize_linear(words, H, v0, steps=3000, lr=0.05, seed=0):
    rng = np.random.default_rng(seed)
    N = len(H)
    W = np.array(words, dtype=float)
    ii, jj = H.nonzero()
    h = H[ii, jj]
    dW = W[jj] - W[ii]
    theta = rng.uniform(-0.5, 0.5, W.shape[1])
    m = np.zeros_like(theta); v = np.zeros_like(theta)
    b1, b2, eps = 0.9, 0.999, 1e-8
    best = (1e9, None, None)
    gnorm = []
    for t in range(1, steps + 1):
        ph = dW @ theta
        E = float(np.sum(h * np.cos(ph)) / N)
        g = -(dW.T @ (h * np.sin(ph))) / N
        gnorm.append(float(np.linalg.norm(g)))
        m = b1 * m + (1 - b1) * g; v = b2 * v + (1 - b2) * g * g
        mh = m / (1 - b1 ** t); vh = v / (1 - b2 ** t)
        theta = theta - lr * mh / (np.sqrt(vh) + eps)
        if E < best[0]:
            best = (E, theta.copy(), t)
    E_best, th_best, it = best
    psi = np.exp(1j * (W @ th_best)) / np.sqrt(N)
    return dict(E=float(E_best), it=int(it), fid=float(abs(np.vdot(psi, v0)) ** 2),
                g_first=gnorm[0], g_last=gnorm[-1], g_max=float(max(gnorm)))

def restart_stats(n, seeds=20):
    words, H = build_H(n, True)
    ev, evec = np.linalg.eigh(H)
    Es = [optimize_linear(words, H, evec[:, 0], seed=seed)["E"] for seed in range(seeds)]
    Es = np.array(Es)
    gmin = float(Es.min())
    return dict(n=n, Eglobal=gmin, Emin=float(Es.min()), Emax=float(Es.max()),
                Emean=float(Es.mean()), hits=int(np.sum(np.abs(Es - gmin) < 1e-6)), seeds=seeds)

def run(periodic=True):
    rows = []
    for n in [4, 6, 8, 10, 12]:
        words, H = build_H(n, periodic)
        N = len(H)
        ev, evec = np.linalg.eigh(H)
        E0 = float(ev[0]); v0 = evec[:, 0]
        var_num, var_formula, coef, Ebest, thbest = area_family(words, H)
        psi = np.exp(1j * thbest * np.array([area(w) for w in words])) / np.sqrt(N)
        fid = float(abs(np.vdot(psi, v0)) ** 2)
        var_word = word_family_var(words, H)
        var_lin, gmax_lin = linear_family_var(words, H)
        p_post = float(len(words)) / 2 ** n
        row = dict(n=n, N=N, E0=E0, Ebest=Ebest, thbest=thbest, fid=fid,
                   var_area=var_num, var_area_formula=var_formula,
                   var_word=var_word, var_lin=var_lin, gmax_lin=gmax_lin,
                   p_post=p_post, coef={str(k): v for k, v in coef.items()})
        rows.append(row)
        print(f"n={n:2d} N={N:4d} E0={E0:8.4f} E= {Ebest:8.4f} ({100*Ebest/E0:5.1f}%) "
              f"fid={fid:5.3f} Var_area={var_num:8.4g} Var_word={var_word:9.3g} "
              f"Var_lin={var_lin:7.3f} |g|max={gmax_lin:5.2f} p_post={p_post:.3f}")
        print(f"      coef={row['coef']}")
    return rows

if __name__ == "__main__":
    out = {}
    print("== 周期 XY 链（零磁化扇区） ==")
    out["periodic"] = run(periodic=True)
    print("== 开边界 XY 链（对照：面积差只有 ±2） ==")
    out["open"] = run(periodic=False)
    # 优化演示（周期）
    print("== 线性相位族 Adam 优化（周期） ==")
    opt = []
    for n in [8, 10, 12]:
        words, H = build_H(n, True)
        ev, evec = np.linalg.eigh(H)
        r = optimize_linear(words, H, evec[:, 0], seed=0)
        r["n"] = n
        r["E0"] = float(ev[0])
        opt.append(r)
        print(f"n={n:2d} E0={r['E0']:8.4f} E_opt={r['E']:8.4f} ({100*r['E']/r['E0']:5.1f}%) "
              f"it={r['it']} fid={r['fid']:.3f} |g| first={r['g_first']:.3f} "
              f"max={r['g_max']:.2f} last={r['g_last']:.1e}")
    out["opt"] = opt
    print("== 多初值（20 seeds，线性相位族，周期） ==")
    rest = []
    for n in [8, 10, 12]:
        r = restart_stats(n)
        rest.append(r)
        print(f"n={n:2d} global={r['Eglobal']:8.4f} hits={r['hits']:2d}/{r['seeds']} "
              f"E range=[{r['Emin']:.4f}, {r['Emax']:.4f}] mean={r['Emean']:.4f}")
    out["restarts"] = rest
    # 判据自检
    print("== 判据 ==")
    ok = True
    for r in out["periodic"]:
        rel = abs(r["var_area"] - r["var_area_formula"]) / max(abs(r["var_area_formula"]), 1e-300)
        p1 = rel < 1e-6
        p3 = 0.1 < r["var_word"] / (2 * r["n"] / r["N"] ** 2) < 10
        p4 = r["var_lin"] > 0.5
        ok &= p1 and p3 and p4
        print(f"n={r['n']:2d} P1={p1} (rel={rel:.1e}) P3={p3} P4={p4}")
    ns = [r["n"] for r in out["periodic"]]
    vs = [r["var_area"] for r in out["periodic"]]
    slope = float(np.polyfit(np.log(ns), np.log(vs), 1)[0])
    p2 = abs(slope - 2) < 0.15
    ok &= p2
    print(f"P2 斜率={slope:.4f} -> {p2}")
    for r in out["opt"]:
        p5 = (r["E"] / r["E0"] > 0.84) and (r["g_last"] < 1e-8)
        ok &= p5
        print(f"n={r['n']:2d} P5={p5}")
    print("ALL PASS" if ok else "SOME FAIL")
    out["all_pass"] = bool(ok)
    out["slope"] = slope
    os.makedirs("ZeroGPU/results", exist_ok=True)
    with open("ZeroGPU/results/zb222_xy_case.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("saved ZeroGPU/results/zb222_xy_case.json")
