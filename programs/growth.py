#!/usr/bin/env python3
"""Growing modes.
Part 1 (exact fractions): the near-horizon matrix U + k/4 of the extremal holes in certificates.json; determinant < 0 means that the l-mode
grows for the extremal hole and for all holes near it. Also the Einstein-Maxwell polynomials for D = 11.
Part 2 (interval arithmetic): the energy of one explicit trial function for example A, l = 9, for all charges 0 <= 1-Q^2/Q^2_ext <= 1/25.
Energy density: P [ f a^2 + (f xi/(m tau)) b^2 + (gamma/n)(rho-2 tau X/H) u^2 + (gamma xi/(m tau))(1+2 xi/(n H)) y^2 - (4 gamma xi/(n H)) u y ] dr/r,
P = tau/(T H^2), a = r u' - xi (u+y)/H, b = r(u+y)' - (m tau+xi)(u+y)/H - a. Trial function: u, y = (z1-z) * polynomial in z,
z = (r-1)/(r-1+ys), for 1 <= r <= 1/x1, and 0 beyond. usage: growth.py [control]: control replaces 4 by 1 in the last term; the energy is then not negative."""
from fractions import Fraction as F
import json, sys
from certify import Example, I, iv, hull, ev, mul
def throat(n, a2, a3, L, Q2=None):
    W1, W2, W3 = 1+2*a2+3*a3, 2*a2+6*a3, 6*a3; Q2 = ((n+1)*(1+a2+a3+L)-2*W1)/(n-1)
    ta = n-1-2*W2/W1; k = n*(n-1)*Q2/W1-ta; p2 = 6-2*k                                    # psi = 1, psi' = -2, psi'' = 6-2k at r = 1
    T2 = (n-1)*(n-2)*W1-4*(n-1)*W2+4*W3+W2*p2; rho = 2*ta-T2/(ta*W1)
    def det(l):
        g = F(l*(l+n-1)); m = g-n; A = g*rho/n-2*ta+k/4; D = g+2*(k+ta)+k/4; return A*D-4*m*ta*(k+ta)/n, D
    return Q2, k, ta, rho, det
def main():
    control = 'control' in sys.argv; ok = True; data = json.load(open('certificates.json'))
    for e in data:
        n = e['D']-2; Q2, k, ta, rho, det = throat(n, F(e['a2']), F(e['a3']), F(e['L'])); neg = [l for l in range(2, 2000) if det(l)[0] < 0]; assert all(det(l)[1] > 0 for l in range(2, 2000))
        print('example', e['name'], 'k', k, 'tau', ta, 'rho', rho, 'T"/T\'', 2*ta-rho, '; det(U+k/4) for l = 2..5:', *[str(det(l)[0]) for l in (2, 3, 4, 5)])
        print('   det < 0 exactly for l =', neg[0], '...', neg[-1]); ok &= neg == list(range(neg[0], neg[-1]+1)) and neg[0] == e['throat_growth'][0] and set(e['throat_growth']) <= set(neg)
        ok &= k > 0 and all(det(l)[0] > 0 for l in map(int, e['no_growth']))
    # Einstein-Maxwell, D = 11, Lambda > 0: q = Q^2 = 1-5 lambda/4
    for q in (F(1, 2), F(3, 4), F(9, 10), F(99, 100)):
        la = (1-q)*F(4, 5); Q2, k, ta, rho, det = throat(9, F(0), F(0), -la); assert Q2 == q and ta == 8 and rho == 9
        ok &= det(2)[0] == 36-2168*q+2916*q*q and det(3)[0] == 465-3156*q+2916*q*q and det(4)[0] == 12*(1-q)*(115-243*q)
    print('D = 11, Einstein-Maxwell: polynomials for l = 2, 3, 4', 'right' if ok else 'FAILED')
    e = data[0]; s = Example(e); t = e['trial']; l = t['l']; n = s.n; g = l*(l+n-1); m = g-n; ys = F(t['ys']); y1 = 1/F(t['x1'])-1; z1 = y1/(y1+ys)
    u = mul([z1, F(-1)], [F(c) for c in t['u']]); y = mul([z1, F(-1)], [F(c) for c in t['y']]); du = [j*c for j, c in enumerate(u)][1:]; dy = [j*c for j, c in enumerate(y)][1:]
    K, N = 20, 400; dmax = F(e['deficit'])*s.Q; worst = None; cc = 1 if control else 4; xof = lambda z: (1-z)/(1-z*(1-ys)); neg = True
    for i in range(K):
        Q = hull(s.Q-dmax*(i+1)/K, s.Q-dmax*i/K); d = hull(dmax*i/K, dmax*(i+1)/K); tot = iv.mpf(0); pos = iv.mpf(0)
        for j in range(N):
            za, zb = z1*j/N, z1*(j+1)/N; xa, xb = xof(zb), xof(za); good, E, x0, h, ta, rho, X, xi, fi = s.field(xa, xb, Q); assert good
            x = hull(xa, xb); w = iv.mpf(1)*X; c0, hz = (za+zb)/2, (zb-za)/2; U, Y, Uz, Yz = ev(u, c0, hz), ev(y, c0, hz), ev(du, c0, hz), ev(dy, c0, hz); z = hull(za, zb); om = 1-z; b_ = 1-z*I(1-ys)
            H = m+X; B = E(s.B0)+Q*E(s.B1); p = s.psi(B); W1 = s.W1(p); D = 1+I(s.a2)*(x*x+p)+I(s.a3)*(x**4+x*x*p+p*p); omx = I(ys)*z/b_
            f = (omx*omx*E(s.G)*(x*x if s.flat else 1)+d*(x**(n+1)-x**(2*n)))/(x*x*D); f = iv.mpf([max(0, f.a), f.b])
            Ud, Yd = Uz*om*b_/I(ys), Yz*om*b_/I(ys); Ph = U+Y; a = Ud-xi/H*Ph; b = Ud+Yd-(m*ta+xi)/H*Ph-a; P = ta*x**(n-1)/(W1*H*H)
            good_ = f*a**2+f*xi/(m*ta)*b**2+g*xi/(m*ta)*(1+2*xi/(n*H))*Y**2; rest = I(F(g, n))*(rho-2*ta*X/H)*U**2-cc*g*xi/(n*H)*U*Y
            meas = P*I(ys)/(om*b_)*I(z1/N); tot += meas*(good_+rest); pos += meas*good_
        r = float(tot.b)/float(pos.b); worst = r if worst is None else max(worst, r); neg &= tot.b < 0
    print('trial function, example A, l = %d, 0 <= 1-Q2/Q2_ext <= %s: energy %s, largest upper bound relative to its positive part %.4f' % (l, e['deficit'], 'NEGATIVE' if neg else 'not shown negative', worst))
    ok &= neg != control
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
if __name__ == '__main__': main()
