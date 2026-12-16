#!/usr/bin/env python3
"""Zb274：完全图 K_N 深极限的偶/奇 N 有理公式核对。"""
import json, sys
from fractions import Fraction
import sympy as sp
sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from zb272_complete_graph_symmetric import vinf_complete
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb274_complete_formula.json'
N = sp.symbols('N')
FORM_EVEN = (56*N**4 + 213*N**3 + 34*N**2 - 408*N) / (1920*(N + 4))
FORM_ODD = 7*N*(N - 1)*(N + 2) / 240


def main():
    rows = []; ok = True
    evens = [4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 30, 40]
    odds = [3, 5, 7, 9, 11, 13, 15, 17, 19]
    for parity, Ns, form in [('even', evens, FORM_EVEN), ('odd', odds, FORM_ODD)]:
        for n in Ns:
            v = vinf_complete(n, 120)[-1]
            pred = float(form.subs(N, n))
            err = abs(v - pred)
            fr = Fraction(v).limit_denominator(10**7)
            rows.append(dict(parity=parity, N=n, Vinf=v, frac=str(fr), formula=pred, err=err))
            print(f'{parity} N={n} V={v:.10f} formula={pred:.10f} err={err:.2e}', flush=True)
            if err > 1e-8: ok = False
    # independent checks not used in fitting
    for n in [25, 50]:
        v = vinf_complete(n, 120)[-1]
        pred = float(FORM_ODD.subs(N, n) if n % 2 else FORM_EVEN.subs(N, n))
        err = abs(v - pred)
        rows.append(dict(parity='check_' + ('odd' if n % 2 else 'even'), N=n, Vinf=v,
                         frac=str(Fraction(v).limit_denominator(10**7)), formula=pred, err=err))
        print(f'check N={n} V={v:.10f} formula={pred:.10f} err={err:.2e}', flush=True)
        if err > 1e-8: ok = False
    print('PASS' if ok else 'FAIL')
    json.dump({'rows': rows, 'ok': bool(ok)}, open(OUT, 'w'), indent=1)


if __name__ == '__main__':
    main()
