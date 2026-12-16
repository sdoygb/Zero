#!/usr/bin/env python3
"""Zb239：Zb236 数值局部极大的严格区间证书（三角棱柱 N=6, p=2）。

方法：二阶区间自动微分（Taylor jet，degree 2，4 个参数）。
在有理中心 x0 的小盒 X 上：
  P1 用 Krawczyk 算子验证 K(X) ⊂ int(X)（存在唯一驻点 x*∈X）；
  P2 区间 Hessian_C(X) 用 Gershgorin 判据证明正定（故 J=-C 严格局部极大）；
  P3 另取有理点 x_best，证明 E_C(x_best) < min E_C(X)（非全局）。

依赖：mpmath.iv（80 位十进制精度，区间算术）；三角界用中点±Lipschitz
半径加 1e-50 安全余量。
"""
import sys, json
import numpy as np
import networkx as nx
from mpmath import iv, mp

sys.path.insert(0, '/Users/oygb/Downloads/Zero/ZeroGPU/src')
from qaoa_sweetspot_scan import cost_vec, state, SQ

iv.dps = 80
mp.dps = 100
OUT = '/Users/oygb/Downloads/Zero/ZeroGPU/results/zb239_rigorous_local_max.json'

# ---------- interval helpers ----------
def ivp(x):
    return iv.mpf(x)

def iv_pt(x):
    return iv.mpf(x)

def trig_bounds(center, rad):
    """Rigorous enclosures of cos(center±rad), sin(...) via Lipschitz."""
    c = mp.cos(center); s = mp.sin(center)
    rr = abs(rad) + mp.mpf('1e-50')
    clo = max(mp.mpf(-1), c - rr); chi = min(mp.mpf(1), c + rr)
    slo = max(mp.mpf(-1), s - rr); shi = min(mp.mpf(1), s + rr)
    return iv.mpf([clo, chi]), iv.mpf([slo, shi])

# ---------- degree-2 jets in 4 variables ----------
ZERO_MONO = (0, 0, 0, 0)
def monoi(i, n=4):
    e = [0]*n; e[i] = 1; return tuple(e)

class Jet:
    __slots__ = ('d',)
    def __init__(self, d=None):
        self.d = d if d is not None else {}
    @staticmethod
    def const(x):
        return Jet({ZERO_MONO: x})
    @staticmethod
    def zero():
        return Jet({})
    def __add__(self, other):
        out = dict(self.d)
        for k, v in other.d.items():
            out[k] = out.get(k, iv.mpf(0)) + v
        return Jet(out)
    def __neg__(self):
        return Jet({k: -v for k, v in self.d.items()})
    def __sub__(self, other):
        return self + (-other)
    def __mul__(self, other):
        out = {}
        for a, va in self.d.items():
            for b, vb in other.d.items():
                c = (a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3])
                if sum(c) <= 2:
                    out[c] = out.get(c, iv.mpf(0)) + va*vb
        return Jet(out)
    def scale(self, s):
        return Jet({k: v*s for k, v in self.d.items()})
    def coeff(self, mono):
        return self.d.get(mono, iv.mpf(0))

def sin_var(i, xc, rad, k=1):
    """Jet of sin(k*theta_i) over theta_i in xc±rad."""
    center = mp.mpf(k)*mp.mpf(xc)
    radk = abs(k)*mp.mpf(rad)
    C, S = trig_bounds(center, radk)
    d = {ZERO_MONO: S}
    e = monoi(i)
    d[e] = C * k
    e2 = list(e); e2[i] = 2; e2 = tuple(e2)
    d[e2] = (S * (-k*k)) / 2
    return Jet(d)

def cos_var(i, xc, rad, k=1):
    center = mp.mpf(k)*mp.mpf(xc)
    radk = abs(k)*mp.mpf(rad)
    C, S = trig_bounds(center, radk)
    d = {ZERO_MONO: C}
    e = monoi(i)
    d[e] = S * (-k)
    e2 = list(e); e2[i] = 2; e2 = tuple(e2)
    d[e2] = (C * (-k*k)) / 2
    return Jet(d)

# ---------- complex jet ----------
class CJet:
    __slots__ = ('re', 'im')
    def __init__(self, re, im):
        self.re = re; self.im = im
    @staticmethod
    def zero():
        return CJet(Jet.zero(), Jet.zero())
    @staticmethod
    def one():
        return CJet(Jet.const(iv.mpf(1)), Jet.zero())
    def __add__(self, o):
        return CJet(self.re + o.re, self.im + o.im)
    def scale_real(self, s):
        return CJet(self.re.scale(s), self.im.scale(s))
    def mul_real_jet(self, r):
        return CJet(self.re * r, self.im * r)
    def mul_imag_jet(self, imj):
        # (a+ib)*(i c) = -b c + i a c
        return CJet(-(self.im * imj), self.re * imj)
    def mul_complex(self, o):
        re = self.re*o.re - self.im*o.im
        im = self.re*o.im + self.im*o.re
        return CJet(re, im)
    def sq_abs(self):
        return self.re*self.re + self.im*self.im

# ---------- exact graph / circuit ----------
def eval_energy_jet(xc, rad):
    """Return Jet of E_C(theta) over box xc±rad (4 vars)."""
    G = nx.circular_ladder_graph(3)
    N = 6
    edges = sorted(G.edges())
    Cvals = []
    for x in range(1 << N):
        s = 0
        for i, j in edges:
            s += 1 if ((x >> i) & 1) == ((x >> j) & 1) else -1
        Cvals.append(s)
    p = 2
    conv = 2.0**(-N/2.0)
    psi = [CJet(Jet.const(iv.mpf(conv)), Jet.zero()) for _ in range(1 << N)]
    # variable indices: beta1=0,beta2=1,gamma1=2,gamma2=3
    for layer in range(p):
        bi = layer
        gi = 2 + layer
        # phase diagonal
        for x in range(1 << N):
            k = Cvals[x]
            cj = cos_var(gi, xc[gi], rad, k)
            sj = sin_var(gi, xc[gi], rad, k)
            ph = CJet(cj, -sj)
            psi[x] = psi[x].mul_complex(ph)
        # mixer product over sites
        cb = cos_var(bi, xc[bi], rad, 1)
        sb = sin_var(bi, xc[bi], rad, 1)
        neg_i_sb = Jet.zero() - sb           # -sin
        for site in range(N):
            bit = 1 << site
            new = [None]*(1 << N)
            for x in range(1 << N):
                if x & bit:
                    continue
                y = x ^ bit
                a0, a1 = psi[x], psi[y]
                # new0 = cb*a0 + (-i sb)*a1 ; (-i sb) acts as (a+ib)*(-i sb)= b*sb - i a*sb
                def mix_cos(a):
                    return a.mul_real_jet(cb)
                def mix_mi_sin(a):
                    # a * (-i sb) = (b sb) + i(-a sb)
                    return CJet(a.im * sb, -(a.re * sb))
                new[x] = mix_cos(a0) + mix_mi_sin(a1)
                new[y] = mix_mi_sin(a0) + mix_cos(a1)
            psi = new
    E = Jet.zero()
    for x in range(1 << N):
        q = psi[x].sq_abs()
        E = E + q.scale(Cvals[x])
    return E

def evaluate(xc, rad):
    E = eval_energy_jet(xc, rad)
    n = 4
    grad = [E.coeff(monoi(i)) for i in range(n)]
    H = [[None]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                m = list(monoi(i)); m[i] = 2; m = tuple(m)
                H[i][j] = E.coeff(m) * 2
            else:
                m = list(monoi(i))
                m = tuple(a+b for a, b in zip(monoi(i), monoi(j)))
                H[i][j] = E.coeff(m)
    return E.coeff(ZERO_MONO), grad, H

def iv_absmax(x):
    return max(abs(x.a), abs(x.b))

def mat_vec_iv(M, v):
    out = []
    for i in range(len(M)):
        s = iv.mpf(0)
        for j in range(len(M[0])):
            s += M[i][j] * v[j]
        out.append(s)
    return out

def main():
    out = {'criteria': [], 'certificate': {}}
    ok = True
    def record(name, cond, detail):
        nonlocal ok
        crit = out['criteria']
        crit.append({'name': name, 'pass': bool(cond), 'detail': detail})
        if not cond: ok = False
        print(('PASS' if cond else 'FAIL'), name, detail)

    # independent float check uses state + grads_adjoint / finite diff (P0 later)
    # refine root in float using jet gradient/Hessian at points
    G = nx.circular_ladder_graph(3); N = 6; C = cost_vec(N, sorted(G.edges()))
    psi0 = np.ones(1 << N, complex)/SQ(1 << N)
    xf = np.array([5.044647, 5.579426, 6.709886, 2.981695], dtype=float)
    for it in range(6):
        _, gtmp, Htmp = evaluate([str(v) for v in xf], 0.0)
        gf = np.array([(float(g.a)+float(g.b))/2 for g in gtmp])
        Hf = np.array([[(float(Htmp[i][j].a)+float(Htmp[i][j].b))/2 for j in range(4)] for i in range(4)])
        step = np.linalg.solve(Hf, -gf)
        xf = xf + step
        if np.linalg.norm(step) < 1e-15:
            break
    x0 = [f'{v:.10f}' for v in xf]
    print('refined x0', x0, 'grad norm', np.linalg.norm(gf))
    # rational center near Zb236 numerical x_sub (prism N=6 p=2)

    # evaluate point
    E0, g0, H0 = evaluate(x0, 0.0)
    print('interval E0', E0)
    print('grad0', [str(g) for g in g0])

    # P0 independent cross-check with state/grads_adjoint/finite-difference
    from qaoa_sweetspot_scan import grads_adjoint
    x0f = [float(v) for v in x0]
    s = state(psi0, x0f[:2], x0f[2:], N, C)
    Efloat = float(np.real(np.vdot(s, C*s)))
    gr = grads_adjoint(psi0, x0f[:2], x0f[2:], N, C)
    gfloat = np.concatenate([gr[2:], gr[:2]])  # order [b1,b2,g1,g2]
    Hfd = np.zeros((4, 4)); hfd = 1e-4
    def Efun(z):
        ss = state(psi0, z[:2], z[2:], N, C); return float(np.real(np.vdot(ss, C*ss)))
    f0 = Efun(x0f)
    for a in range(4):
        ea = np.zeros(4); ea[a] = hfd
        for b in range(4):
            eb = np.zeros(4); eb[b] = hfd
            if a == b:
                Hfd[a, b] = (Efun(np.array(x0f)+ea) - 2*f0 + Efun(np.array(x0f)-ea))/hfd**2
            else:
                Hfd[a, b] = (Efun(np.array(x0f)+ea+eb) - Efun(np.array(x0f)+ea-eb)
                              - Efun(np.array(x0f)-ea+eb) + Efun(np.array(x0f)-ea-eb))/(4*hfd*hfd)
    gjet = np.array([(float(g.a)+float(g.b))/2 for g in g0])
    Hjet = np.array([[(float(H0[i][j].a)+float(H0[i][j].b))/2 for j in range(4)] for i in range(4)])
    p0 = (abs(Efloat - (float(E0.a)+float(E0.b))/2) < 1e-9
          and np.max(np.abs(gjet-gfloat)) < 1e-7
          and np.max(np.abs(Hjet-Hfd)) < 1e-2)
    record('P0_independent_check', p0,
           f'E diff={abs(Efloat-(float(E0.a)+float(E0.b))/2):.2e}, '
           f'grad diff={np.max(np.abs(gjet-gfloat)):.2e}, '
           f'H diff={np.max(np.abs(Hjet-Hfd)):.2e}')
    # midpoint values for inverse
    H0mid = [[mp.mpf(str((float(H0[i][j].a) + float(H0[i][j].b)) / 2.0)) for j in range(4)] for i in range(4)]
    # mpmath inverse
    Hm = mp.matrix(H0mid)
    Hinv = Hm**-1
    R = [[Hinv[i, j] for j in range(4)] for i in range(4)]
    # convert R to iv points for interval computation
    Rint = [[iv.mpf(str(R[i][j])) for j in range(4)] for i in range(4)]
    g0mid = [(float(g.a) + float(g.b))/2 for g in g0]
    print('H0mid', [[round(float(x),3) for x in row] for row in H0mid])

    # box radius
    delta = 1e-7
    X = [iv.mpf([float(x) - delta, float(x) + delta]) for x in x0]
    Ebox, gbox, Hbox = evaluate(x0, delta)
    # K(X) = x0 - R*f(x0) + (I - R*H(X))(X-x0)
    # f(x0) interval; x0 interval point
    x0iv = [iv.mpf(x) for x in x0]
    Rx = mat_vec_iv(Rint, g0)
    base = [x0iv[i] - Rx[i] for i in range(4)]
    # (I - R H(X))
    Bmat = [[None]*4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            val = iv.mpf(1) if i == j else iv.mpf(0)
            s = iv.mpf(0)
            for k in range(4):
                s += Rint[i][k]*Hbox[k][j]
            Bmat[i][j] = val - s
    dx = [X[i] - x0iv[i] for i in range(4)]
    Bdx = mat_vec_iv(Bmat, dx)
    K = [base[i] + Bdx[i] for i in range(4)]
    contained = True
    for i in range(4):
        print('K[%d] = [%s, %s] vs X [%s, %s]' % (i, K[i].a, K[i].b, X[i].a, X[i].b))
        if not (float(K[i].a) > float(X[i].a) and float(K[i].b) < float(X[i].b)):
            contained = False
    record('P1_krawczyk', contained, 'Krawczyk K(X) 严格包含于 X（唯一驻点）')

    # P2 Hessian positive definite: Hsym symmetric intersection; bound perturbation
    # from midpoint; check all leading principal minors of (Hmid - nu I) positive.
    def det_iv(M):
        n = len(M)
        if n == 1:
            return M[0][0]
        total = iv.mpf(0)
        for j in range(n):
            minor = [[M[i][k] for k in range(n) if k != j] for i in range(1, n)]
            term = M[0][j] * det_iv(minor)
            total = total + (term if j % 2 == 0 else -term)
        return total
    Hsym = [[None]*4 for _ in range(4)]
    sym_ok = True
    for i in range(4):
        for j in range(4):
            lo = Hbox[i][j].a if Hbox[i][j].a > Hbox[j][i].a else Hbox[j][i].a
            hi = Hbox[i][j].b if Hbox[i][j].b < Hbox[j][i].b else Hbox[j][i].b
            # compare ivmpf endpoints
            if float(lo) > float(hi):
                sym_ok = False
            Hsym[i][j] = iv.mpf([float(lo), float(hi)])
    Hmid = [[iv.mpf((float(Hsym[i][j].a)+float(Hsym[i][j].b))/2.0) for j in range(4)] for i in range(4)]
    rads = []
    for i in range(4):
        for j in range(4):
            mid = (float(Hsym[i][j].a)+float(Hsym[i][j].b))/2.0
            rad = max(abs(float(Hsym[i][j].a)-mid), abs(float(Hsym[i][j].b)-mid))
            rads.append(rad)
    nu = mp.sqrt(sum(mp.mpf(str(r))**2 for r in rads))
    # Hmid - nu I
    Mshift = [[Hmid[i][j] - (iv.mpf(str(nu)) if i == j else iv.mpf(0)) for j in range(4)] for i in range(4)]
    minors = []
    p2_ok = sym_ok
    for k in range(1, 5):
        mk = [[Mshift[i][j] for j in range(k)] for i in range(k)]
        d = det_iv(mk)
        minors.append((float(d.a), float(d.b)))
        if not (float(d.a) > 0):
            p2_ok = False
        print('leading minor', k, 'interval', d.a, d.b)
    print('nu bound', nu)
    record('P2_hessian_positive', p2_ok, 'Hmid - nu I 所有顺序主子式区间下界 >0（严格局部极小）')

    # P3 non-global: find explicit rational lower point (use known BFGS best approx)
    xbest = ['4.234000', '4.426500', '0.251200', '0.458400']
    Eb, gb, Hb = evaluate(xbest, 0.0)
    print('E at xbest interval', Eb)
    non_global = Eb.b < Ebox.a
    record('P3_non_global', non_global,
           f'E(xbest)={Eb.b} < E(box)={Ebox.a}')

    out['certificate'] = {
        'x0': x0, 'delta': delta,
        'E0_interval': [str(E0.a), str(E0.b)],
        'Ebox_interval': [str(Ebox.a), str(Ebox.b)],
        'grad0': [[str(g.a), str(g.b)] for g in g0],
        'H0mid': [[str(x) for x in row] for row in H0mid],
        'K': [[str(K[i].a), str(K[i].b)] for i in range(4)],
        'X': [[str(X[i].a), str(X[i].b)] for i in range(4)],
        'leading_minors': minors, 'nu': str(nu),
        'xbest': xbest,
        'Ebest_interval': [str(Eb.a), str(Eb.b)],
    }
    out['ok'] = ok
    json.dump(out, open(OUT, 'w'), indent=1)
    print('criteria', sum(c['pass'] for c in out['criteria']), '/', len(out['criteria']), 'ok=', ok)
    print('saved', OUT)

if __name__ == '__main__':
    main()
