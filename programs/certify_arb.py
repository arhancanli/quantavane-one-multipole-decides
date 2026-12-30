#!/usr/bin/env python3
"""PROGRAM 2: the statements of certify.py and of part 2 of growth.py once more, with Arb balls (python-flint) and other formulas.
T', T'' come from power series of T, psi from a square root (a3 = 0) or an interval Newton step, f from 1 - psi/x^2 in the middle region;
Shared with program 1: certificates.json, the criterion and the form of the energy quoted in the paper.
usage: certify_arb.py [name ...] [control]   control: the same functions for the smallest l that grows, and 1 for 4 in the last factor of the energy; both must be rejected."""
from flint import arb, arb_series, fmpq, fmpq_poly, ctx
import json, sys, time
ctx.prec = 100; ctx.cap = 3
def q_(s): a, _, b = s.partition('/'); return fmpq(int(a), int(b or 1))
def dec(s): neg = s.startswith('-'); a, _, b = s.lstrip('-').partition('.'); v = fmpq(int(a+b), 10**len(b)); return -v if neg else v
def pv(P, x0, h):                                   # enclosure of P on [x0-h, x0+h] from the exact Taylor polynomial at x0
    s = P(fmpq_poly([x0, 1])); d = arb(0, h); r = arb(0)
    for i in range(s.degree(), -1, -1): r = r*d+arb(s[i])
    return r
def ser(P, x0, h):
    d1 = P.derivative(); d2 = d1.derivative(); return [pv(P, x0, h), pv(d1, x0, h), pv(d2, x0, h)/2]
def ball(lo, hi): return arb(lo).union(arb(hi))
X = fmpq_poly([0, 1]); ONE = fmpq_poly([1])
class Ex:
    def __init__(s, e):
        s.n = n = e['D']-2; s.a2, s.a3, s.L = q_(e['a2']), q_(e['a3']), q_(e['L']); s.w0 = 1+s.a2+s.a3+s.L; s.W1 = 1+2*s.a2+3*s.a3
        s.Q = ((n+1)*s.w0-2*s.W1)/(n-1); s.e1 = X**(n+1); s.e2 = X**(n+1)-X**(2*n)
        g = s.L+X**2+s.a2*X**4+s.a3*X**6-s.w0*s.e1-s.Q*s.e2; s.G, rem = divmod(g, (1-X)*(1-X)); assert rem == 0
        s.flat = s.L == 0
        if s.flat: s.G, rem = divmod(s.G, X*X); assert rem == 0
        s.lo, s.hi = arb(1), arb(1)
    def back(s, a, b, Q):
        n = s.n; x0 = (a+b)/2; h = arb((b-a)/2).upper(); x = arb(x0)+arb(0, h); a2, a3, L = arb(s.a2), arb(s.a3), arb(s.L)
        u1, u2 = ser(s.e1, x0, h), ser(s.e2, x0, h); B = [arb(s.w0)*p+Q*q for p, q in zip(u1, u2)]
        if s.a3 == 0:
            w = (4*a2*arb_series(B)+(1-4*a2*L)).sqrt(); w = [w[0], w[1], w[2]]; psi = (w[0]-1)/(2*a2)
        else:
            t = 1.0; bm = float(B[0].mid())
            for _ in range(80): t -= (t+float(a2)*t*t+float(a3)*t**3+float(L)-bm)/(1+2*float(a2)*t+3*float(a3)*t*t)
            r = float(B[0].rad())*2+1e-9; m = arb(t)
            for _ in range(40):
                box = m+arb(0, r); new = m-(m+a2*m*m+a3*m**3+L-B[0])/(1+2*a2*box+3*a3*box*box)
                if box.contains_interior(new): break
                r *= 2
            else: return None
            psi = new; W1 = 1+2*a2*psi+3*a3*psi*psi; p1 = B[1]/W1; p2 = (B[2]-(a2+3*a3*psi)*p1*p1)/W1
            w = [W1, 2*a2*p1+6*a3*psi*p1, 2*a2*p2+3*a3*(2*psi*p2+p1*p1)]
        s.lo = s.lo.min(psi.lower()); s.hi = s.hi.max(psi.upper())
        w0, w1, w2 = w[0], w[1], 2*w[2]; A = (n-1)*w0-x*w1; C = (n-1)**2*w0-(2*n-3)*x*w1+x*x*w2      # r T', (r d/dr)^2 T, times x^(n-1)
        if not (w0 > 0 and A > 0 and C-A > 0): return None                                             # W' > 0, T' > 0, T'' > 0
        ta = A/w0; rho = 2*ta-(C-A)/A
        if not rho > 0: return None                                                                    # (1/T)'' > 0
        XX = arb(n)*((n+1)*arb(s.w0)+Q*((n+1)-2*n*x**(n-1)))*x**(n-1)/(2*w0); xi = n*n*(n-1)*Q*x**(2*n-2)/w0
        Dd = 1+a2*(x*x+psi)+a3*(x**4+x*x*psi+psi*psi); G = pv(s.G, x0, h)
        if not (Dd > 0 and G > 0): return None
        return x0, h, x, psi, w0, ta, rho, XX, xi, (Dd/G if s.flat else x*x*Dd/G)
def good(s, a, b, Q, l, P):
    r = s.back(a, b, Q)
    if r is None: return False
    x0, h, x, psi, w0, ta, rho, XX, xi, k = r; n = s.n; g = l*(l+n-1); m = g-n; p, q, Th, Ph, dTh, dPh = P; H = m+XX
    T, U = pv(Th, x0, h), pv(Ph, x0, h)
    if a >= fmpq(1, 8) and b <= fmpq(3, 4):
        f = 1-psi/(x*x)
        if not f > 0: return False
        T2, U2 = T*T/f, U*U/f
    else: T2, U2 = pv(p, x0, h)**2*k, pv(q, x0, h)**2*k
    T2, U2 = ball(0, T2.upper()), ball(0, U2.upper())
    R = (arb(fmpq(g, n))-T)*(rho-2*ta*XX/H)+pv(dTh, x0, h)+T-T2; R1 = g*(1+2*xi/(n*H))+pv(dPh, x0, h)-(n-1)*U-2*xi/H*U-U2; S = arb(fmpq(2*g, n))-T-U
    return bool(R1 > 0) and bool(R > 0) and bool(R.lower()*R1.lower()*H*H-m*ta*xi*S*S > 0)
def prove(s, Q, l, P):
    a = fmpq(0); step = fmpq(1, 64); N = 0
    while a < 1:
        b = min(a+step, fmpq(1))
        if good(s, a, b, Q, l, P): a = b; N += 1; step = step*2 if step < fmpq(1, 16) else step
        else:
            step = step/2
            if step < fmpq(1, 2**22): return False, N
    return True, N
def energy(s, t, dmax, K, N, cc):
    """energy of the trial function, the form of growth.py: P[f a^2 + (f xi/(m tau)) b^2 + (gamma/n)(rho-2 tau X/H) u^2 - (cc gamma xi/(n H)) u y + (gamma xi/(m tau))(1+2 xi/(n H)) y^2] dr/r, cc = 4"""
    n = s.n; l = t['l']; g = l*(l+n-1); m = g-n; ys = q_(t['ys']); y1 = 1/q_(t['x1'])-1; z1 = y1/(y1+ys); u = (z1-X)*fmpq_poly([dec(c) for c in t['u']]); y = (z1-X)*fmpq_poly([dec(c) for c in t['y']])
    du, dy = u.derivative(), y.derivative(); xof = lambda z: (1-z)/(1-z*(1-ys)); gn = arb(fmpq(g, n)); worst = None; neg = True
    for i in range(K):
        d = ball(dmax*i/K, dmax*(i+1)/K); Q = arb(s.Q)-d; tot = arb(0); pos = arb(0)
        for j in range(N):
            za, zb = z1*j/N, z1*(j+1)/N; zc = (za+zb)/2; hz = arb((zb-za)/2).upper(); z = arb(zc)+arb(0, hz); bb = s.back(xof(zb), xof(za), Q); assert bb is not None
            x0, h, x, psi, w0, ta, rho, XX, xi, k = bb; U, Y, Uz, Yz = pv(u, zc, hz), pv(y, zc, hz), pv(du, zc, hz), pv(dy, zc, hz); H = m+XX; om = 1-z; be = 1-z*arb(1-ys); omx = arb(ys)*z/be
            Dd = 1+arb(s.a2)*(x*x+psi)+arb(s.a3)*(x**4+x*x*psi+psi*psi); f = (omx*omx*pv(s.G, x0, h)*(x*x if s.flat else 1)+d*pv(s.e2, x0, h))/(x*x*Dd)
            Ud, Yd = Uz*om*be/arb(ys), Yz*om*be/arb(ys); Ph = U+Y; a = Ud-xi/H*Ph; b = Ud+Yd-(m*ta+xi)/H*Ph-a; meas = ta*x**(n-1)/(w0*H*H)*arb(ys)/(om*be)*arb(z1/N)
            good_ = f*a*a+f*xi/(m*ta)*b*b+g*xi/(m*ta)*(1+2*xi/(n*H))*Y*Y; pos += meas*good_; tot += meas*(good_+gn*(rho-2*ta*XX/H)*U*U-cc*gn*xi/H*U*Y)
        up = float(tot.upper())/float(pos.upper()); worst = up if worst is None else max(worst, up); neg = neg and bool(tot < 0)
    return neg, worst
def main():
    args = sys.argv[1:]; control = 'control' in args; names = [a for a in args if a != 'control']; allok = True; t0 = time.time()
    for e in json.load(open('certificates.json')):
        if names and e['name'] not in names: continue
        s = Ex(e); dmax = q_(e['deficit'])*s.Q; K = 1 if dmax == 0 else 12; print('example', e['name'], 'D', e['D'], 'Q2_ext', s.Q, flush=True)
        for l, c in e['no_growth'].items():
            l = e["throat_growth"][0] if control else int(l); p = fmpq_poly([dec(t) for t in c['p']]); q = fmpq_poly([dec(t) for t in c['q']]); Th, Ph = (1-X)*p, (1-X)*q; P = (p, q, Th, Ph, -X*Th.derivative(), -X*Ph.derivative())
            res = True; boxes = 0
            for i in range(K):
                r, N = prove(s, ball(s.Q-dmax*(i+1)/K, s.Q-dmax*i/K), l, P); boxes += N
                if not r: res = False; break
            M = 64; res = res and all(1+2*arb(s.a2)*v+3*arb(s.a3)*v*v > 0 for v in (ball(s.lo+(s.hi-s.lo)*i/M, s.lo+(s.hi-s.lo)*(i+1)/M) for i in range(M)))
            print('  l = %d: %s for 0 <= 1-Q2/Q2_ext <= %s, boxes %d, %.0f s' % (l, 'no growth PROVED' if res else 'NOT PROVED', e['deficit'], boxes, time.time()-t0), flush=True); allok = allok and (res != control)
        if 'trial' in e:
            r, w = energy(s, e['trial'], dmax, 25, 1000, 1 if control else 4); allok = allok and (r != control)
            print('  trial function l = %d, 0 <= 1-Q2/Q2_ext <= %s: energy %s (upper bound / positive part %.4f), %.0f s' % (e['trial']['l'], e['deficit'], 'NEGATIVE' if r else 'not shown negative', w, time.time()-t0), flush=True)
    print('RESULT ALL CHECKS PASSED' if allok else ('RESULT A CONTROL WAS NOT REJECTED' if control else 'RESULT NOT PROVED')); sys.exit(0 if allok else 1)
main()
