#!/usr/bin/env python3
"""Zb247：N=7 条件 C 图的精确模 1009 Lie 证书（C++ 求解器）。"""
import json, os, subprocess, sys, tempfile, time
import numpy as np
ROOT = '/Users/oygb/Downloads/Zero'
SRC = os.path.join(ROOT, 'ZeroGPU/src/zb247_lie_cert.cpp')
OUT = os.path.join(ROOT, 'ZeroGPU/results/zb247_exact_cl_n7.json')
N = 7
EDGES = [(0,4),(0,6),(1,4),(2,5),(2,6),(3,5),(4,6)]
P = 1009


def hplus_integer_ops(N, edges):
    a = 1 << (N - 1); full = (1 << N) - 1
    C = np.zeros((a, a), dtype=np.int64)
    for x in range(a):
        C[x, x] = sum(1 if ((x >> u) & 1) == ((x >> v) & 1) else -1 for u, v in edges)
    B = np.zeros((a, a), dtype=np.int64)
    for s in range(a):
        for i in range(N):
            t = s ^ (1 << i)
            r = t if not ((t >> (N - 1)) & 1) else (t ^ full)
            B[r, s] += 1
    return C, B


def main():
    t0 = time.time(); a = 1 << (N - 1)
    C, B = hplus_integer_ops(N, EDGES)
    trC = int(np.trace(C)); trB = int(np.trace(B))
    assert trC == 0 and trB == 0, (trC, trB)
    assert np.all(B.sum(axis=1) == N)
    inp = '/tmp/zb247_n7_input.txt'; exe = '/tmp/zb247_lie'
    with open(inp, 'w') as f:
        f.write(f'{a}\n')
        f.write(' '.join(map(str, C.reshape(-1).tolist())) + '\n')
        f.write(' '.join(map(str, B.reshape(-1).tolist())) + '\n')
    subprocess.run(['/usr/local/bin/g++-15', '-O3', '-march=native', '-fopenmp',
                    '-o', exe, SRC], check=True)
    res = subprocess.run([exe, inp, '1', '5000'], capture_output=True, text=True, timeout=250)
    outtxt = res.stdout.strip()
    err = res.stderr.strip().splitlines()
    dim = it = None; ok = False
    for line in outtxt.splitlines():
        if line.startswith('dim '):
            parts = line.split(); dim = int(parts[1]); it = int(parts[3])
        if line.strip() == 'PASS':
            ok = True
    data = dict(N=N, a=a, p=P, edges=EDGES, traceC=trC, traceB=trB,
                dim=dim, iterations=it, seed=1, ok=bool(ok and dim == a*a),
                seconds=round(time.time() - t0, 1), tail_log=err[-3:])
    json.dump(data, open(OUT, 'w'), indent=1)
    print(f'N={N} a={a} trC={trC} trB={trB} dim={dim} it={it} '
          f'seconds={time.time()-t0:.1f} ok={data["ok"]}')
    print('PASS' if data['ok'] else 'FAIL')
    if not data['ok']:
        sys.exit(1)


if __name__ == '__main__':
    main()
