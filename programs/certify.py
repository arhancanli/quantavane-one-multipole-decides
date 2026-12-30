#!/usr/bin/env python3
"""PROGRAM 1 (interval arithmetic, mpmath.iv with outward rounding, exact rational input).
For every example in certificates.json: W(psi) = psi + a2 psi^2 + a3 psi^3 + L (L = -lambda), dimension D = n+2, horizon r_h = 1,
charge Q^2 = Q^2_ext - d with 0 <= d <= deficit*Q^2_ext. With x = 1/r in [0,1] the program proves
 (1) W' > 0, f > 0 for x < 1, T' > 0, T'' > 0, (1/T)'' > 0;
 (2) for the listed l: R1 > 0 and R R1 > (m tau xi/H^2)(2 gamma/n - f theta - f phi)^2, with f theta = (1-x)p(x), f phi = (1-x)q(x).
     By the criterion quoted in the paper no scalar mode with this l grows.
usage: certify.py [name ...] [control]   With "control" the same functions are used for the smallest l that grows (growth.py):
the statement is then false, and the proof has to fail for every example."""
from fractions import Fraction as F
from mpmath import iv
import json, sys, time
iv.prec = 80
def I(q): q = F(q); return iv.mpf(q.numerator)/iv.mpf(q.denominator)
def hull(lo, hi): return iv.mpf([I(lo).a, I(hi).b])
def mul(a, b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i, s in enumerate(a):
        for j, t in enumerate(b): c[i+j] += s*t
    return c
def ev(c, x0, h):                                   # centred enclosure of a polynomial on [x0-h, x0+h], exact Taylor coefficients
    c = list(c); N = len(c)
    for i in range(N):
        for j in range(N-2, i-1, -1): c[j] += x0*c[j+1]
    d = iv.mpf([-1, 1])*I(h); r = iv.mpf(0)
    for t in reversed(c): r = r*d+I(t)
    return r
class Example:
    def __init__(s, e):
        s.name, s.n, s.a2, s.a3, s.L = e['name'], e['D']-2, F(e['a2']), F(e['a3']), F(e['L']); n = s.n
        s.w0 = 1+s.a2+s.a3+s.L; W1 = 1+2*s.a2+3*s.a3; s.Q = ((n+1)*s.w0-2*W1)/(n-1)      # extremal charge squared
        mu = s.w0+s.Q; g = [F(0)]*(2*n+1); g[0] += s.L; g[2] += 1; g[4] += s.a2; g[6] += s.a3; g[n+1] -= mu; g[2*n] += s.Q
        G = []; c1 = c2 = F(0)                      # g = W(x^2) - B(x) has a double zero at x = 1: divide by (1-x)^2
        for t in g: c1 += t; c2 += c1; G.append(c2)
        assert G[-1] == 0 and G[-2] == 0; G = G[:-2]
        assert mul(G, [F(1), F(-2), F(1)]) == g
        s.flat = s.L == 0
        if s.flat: assert G[0] == 0 and G[1] == 0; G = G[2:]        # Lambda = 0: divide by x^2 as well
        s.G = G; e1 = [F(0)]*(2*n+1); e1[n+1] = F(1); e2 = [F(0)]*(2*n+1); e2[2*n] = F(1)
        dif = lambda a, b: [a*x-b*y for x, y in zip(e1, e2)]
        # B = w0 x^(n+1) + Q^2 (x^(n+1)-x^(2n)); S = x B'(x); Sd = -x S'(x)
        s.B0 = [s.w0*t for t in e1]; s.B1 = dif(1, 1); s.S0 = [(n+1)*s.w0*t for t in e1]; s.S1 = dif(n+1, 2*n)
        s.D0 = [-(n+1)**2*s.w0*t for t in e1]; s.D1 = [-t for t in dif((n+1)**2, 4*n*n)]
        s.plo, s.phi_ = F(1), F(1)                  # range of psi met so far (contains psi(1) = 1)
    def W(s, p): return p*(1+p*(I(s.a2)+p*I(s.a3)))+I(s.L)
    def W1(s, p): return 1+p*(2*I(s.a2)+3*I(s.a3)*p)
    def psi(s, B):                                  # enclosure of the solution of W(psi) = B near psi = 1
        def newton(b):
            p = 1.0
            for _ in range(80): p -= (p+float(s.a2)*p*p+float(s.a3)*p**3+float(s.L)-b)/(1+2*float(s.a2)*p+3*float(s.a3)*p*p)
            return p
        e = 1e-11; lo = F(newton(float(B.a))-e); hi = F(newton(float(B.b))+e)
        assert s.W(I(lo)).b < B.a and s.W(I(hi)).a > B.b
        s.plo = min(s.plo, lo); s.phi_ = max(s.phi_, hi); return hull(lo, hi)
    def field(s, a, b, Q):                          # background functions on the box a <= x <= b, charge interval Q
        x0, h = (a+b)/2, (b-a)/2; n = s.n; E = lambda c: ev(c, x0, h); X_ = I(x0)+iv.mpf([-1, 1])*I(h)
        B = E(s.B0)+Q*E(s.B1); S = E(s.S0)+Q*E(s.S1); Sd = E(s.D0)+Q*E(s.D1); p = s.psi(B); w = s.W1(p); w2 = 2*I(s.a2)+6*I(s.a3)*p
        d1 = -S/w; d2 = (-Sd-w2*d1*d1)/w            # r d/dr and (r d/dr)^2 of psi
        ta = n-1+w2*d1/w; tad = (6*I(s.a3)*d1*d1+w2*d2)/w-(w2*d1/w)**2; rho = 1+ta-tad/ta
        X = I(F(n, 2))*((n+1)*I(s.w0)+Q*((n+1)-2*n*X_**(n-1)))*X_**(n-1)/w; xi = n*n*(n-1)*Q*X_**(2*n-2)/w
        D = 1+I(s.a2)*(X_*X_+p)+I(s.a3)*(X_**4+X_*X_*p+p*p); G = E(s.G)
        fi = D/G if s.flat else X_*X_*D/G           # (1-x)^2/f at the extremal charge; an upper bound for smaller charge, because W(x^2)-B grows by d(x^(n+1)-x^(2n))
        ok = w.a > 0 and ta.a > 0 and rho.a > 0 and (2*ta-rho).a > 0 and D.a > 0 and G.a > 0 and X.a >= 0
        return ok, E, x0, h, ta, rho, X, xi, fi
    def branch(s):                                  # W' > 0 on the whole range of psi: one smooth branch
        N = 64; w = (s.phi_-s.plo)/N; return all(s.W1(hull(s.plo+i*w, s.plo+(i+1)*w)).a > 0 for i in range(N))
def good(s, a, b, Q, l, P):
    ok, E, x0, h, ta, rho, X, xi, fi = s.field(a, b, Q)
    if not ok: return False
    n = s.n; g = l*(l+n-1); m = g-n; H = m+X; p, q, Th, Ph, dT, dP = P
    T, U = E(Th), E(Ph); T2 = iv.mpf([0, (E(p)**2*fi).b]); U2 = iv.mpf([0, (E(q)**2*fi).b])      # f theta^2, f phi^2
    R = (I(F(g, n))-T)*(rho-2*ta*X/H)+E(dT)+T-T2; R1 = g*(1+2*xi/(n*H))+E(dP)-(n-1)*U-2*xi/H*U-U2
    if not (R.a > 0 and R1.a > 0): return False
    c = iv.mpf([0, abs(I(F(2*g, n))-T-U).b])
    return (iv.mpf(R.a)*iv.mpf(R1.a)-m*ta*xi/(H*H)*c*c).a > 0
def prove(s, Q, l, P):
    N0 = 32; st = [(F(i, N0), F(i+1, N0)) for i in range(N0)][::-1]; end = F(0); done = 0
    while st:
        a, b = st.pop()
        if good(s, a, b, Q, l, P): assert a == end; end = b; done += 1
        elif b-a < F(1, 2**20): return False, done, float(a)
        else: c = (a+b)/2; st += [(c, b), (a, c)]
    return end == 1, done, 1.0
def main():
    args = sys.argv[1:]; control = 'control' in args; names = [a for a in args if a != 'control']; allok = True; t0 = time.time()
    for e in json.load(open('certificates.json')):
        if names and e['name'] not in names: continue
        s = Example(e); dmax = F(e['deficit'])*s.Q; K = 1 if dmax == 0 else e.get('pieces', 12)
        print('example', e['name'], 'D', e['D'], 'a2', e['a2'], 'a3', e['a3'], 'lambda', -s.L, 'Q2_ext', s.Q, 'mu_ext', s.w0+s.Q, flush=True)
        for l, c in e['no_growth'].items():
            l = e["throat_growth"][0] if control else int(l); p = [F(t) for t in c['p']]; q = [F(t) for t in c['q']]; Th = mul([F(1), F(-1)], p); Ph = mul([F(1), F(-1)], q)
            P = (p, q, Th, Ph, [-j*t for j, t in enumerate(Th)], [-j*t for j, t in enumerate(Ph)]); boxes = 0; res = True
            for i in range(K):
                Q = hull(s.Q-dmax*(i+1)/K, s.Q-dmax*i/K); r, nb, at = prove(s, Q, l, P); boxes += nb
                if not r: res = False; print('   open at x =', at, 'piece', i); break
            res = res and s.branch()
            print('  l = %d: %s for 0 <= 1-Q2/Q2_ext <= %s, boxes %d, psi in [%.4f, %.4f], %.0f s' % (l, 'no growth PROVED' if res else 'NOT PROVED', e['deficit'], boxes, float(s.plo), float(s.phi_), time.time()-t0), flush=True)
            allok = allok and (res != control)
    if control: print('RESULT ALL CHECKS PASSED' if allok else 'RESULT A CONTROL WAS NOT REJECTED')
    else: print('RESULT ALL CHECKS PASSED' if allok else 'RESULT NOT PROVED')
    sys.exit(0 if allok else 1)
if __name__ == '__main__': main()
