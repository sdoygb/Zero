#!/usr/bin/env python3
"""Zb248：单态配对障碍——Frucht 条件 C 反例的组合机制。

配对 π：12 个顶点分成 6 对。取 x∈{0,1}^N 与线性相位 l∈F2^N，
W=span{e_u+e_v : {u,v}∈π}，v=Σ_{w∈W} (-1)^{l·w}|x+w>。
若对每对 A≠B，跨对符号边和 S_AB=Σ_{u∈A,v∈B,uv∈E} (-1)^{x_u+x_v}=0，
则 v 是 C 的本征矢；对每对 A，l·(e_u+e_v)=1 时，Bv=0。
N=12 时 W 含全 1 向量且 l·1=0，v∈H_+。
判据：Frucht 配对满足全部精确整数条件，并与 Zb247 证书一致。
"""
import json, itertools
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb247_frucht_condition_c_counterexample.json'
RES = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb248_singlet_pairing.json'


def main():
    out = {'criteria': []}
    ok = True
    def rec(name, cond, detail):
        nonlocal ok
        out['criteria'].append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond:
            ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    N = 12
    D = json.load(open(OUT))
    supp = D['support']; signs = D['signs']
    # Pairing from the weight-2 basis differences of the Zb247 support
    pairs = [[0, 1], [2, 6], [3, 8], [7, 9], [5, 10], [4, 11]]
    flat = [v for p in pairs for v in p]
    rec('P1_pairing_covers', sorted(flat) == list(range(N)), f'pairs={len(pairs)}')
    x0 = supp[0]
    # sign vector s_v = (-1)^{x0_v}
    s = [1 if ((x0 >> v) & 1) == 0 else -1 for v in range(N)]
    # Frucht graph edges
    import networkx as nx
    G = nx.frucht_graph()
    # Cross-pair signed edge sums
    bad = []
    for A, B in itertools.combinations(pairs, 2):
        val = sum(s[u] * s[v] for u in A for v in B if G.has_edge(u, v))
        if val != 0:
            bad.append(((tuple(A), tuple(B)), val))
    rec('P2_cross_pair_balance', len(bad) == 0, f'bad cross pairs={len(bad)}')
    # Intra-pair signed edges -> C eigenvalue
    cval = 0
    intra = []
    for A in pairs:
        u, v = A
        if G.has_edge(u, v):
            intra.append((u, v, s[u]*s[v]))
            cval += s[u]*s[v]
    rec('P3_intra_pair_C', cval == -2, f'intra={intra}, C={cval}')
    # Find l in F2^N with l·(e_u+e_v)=1 on each pair and matching signs on support
    W = []
    for mask in range(1 << len(pairs)):
        w = 0
        for i, p in enumerate(pairs):
            if (mask >> i) & 1:
                w ^= (1 << p[0]) ^ (1 << p[1])
        W.append(w)
    rec('P4_W_size', len(set(W)) == 64, f'|W|={len(set(W))}')
    # brute-force l
    l_found = None
    for l in range(1 << N):
        good = True
        for p in pairs:
            if (((l >> p[0]) & 1) ^ ((l >> p[1]) & 1)) != 1:
                good = False; break
        if not good: continue
        # predicted signs for x0+w: (-1)^{l·w}
        for w in W:
            x = x0 ^ w
            idx = supp.index(x)
            pred = -1 if ((l & w).bit_count() & 1) else 1
            if pred != signs[idx]:
                good = False; break
        if good:
            l_found = l; break
    rec('P5_linear_phase_exists', l_found is not None, f'l={l_found}')
    # H_+ condition: N/2 even and l·1=0
    ones = (1 << N) - 1
    hp_ok = (N // 2) % 2 == 0 and ((l_found & ones).bit_count() % 2 == 0)
    rec('P6_Hplus', hp_ok, f'N/2={N//2}, l·1={(l_found & ones).bit_count()%2}')
    # Exact Cv=-2v and Bv=0 using support/signs
    full = dict(zip(supp, signs))
    c_ok = all(int(round(float(
        sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in G.edges())
    ))) == -2 for x in supp)
    rec('P7_Cv', c_ok, 'all support have C_x=-2')
    badB = 0
    for z in range(1 << N):
        tot = 0
        for i in range(N):
            x = z ^ (1 << i)
            if x in full:
                tot += full[x]
        if tot != 0:
            badB += 1
    rec('P8_Bv', badB == 0, f'bad target states={badB}')
    out['pairs'] = pairs
    out['x0'] = x0
    out['l'] = l_found
    out['ok'] = ok
    json.dump(out, open(RES, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', RES)


if __name__ == '__main__':
    main()
