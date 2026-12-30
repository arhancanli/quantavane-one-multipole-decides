#!/usr/bin/env python3
"""Identities of the paper, tested with exact fractions at random values of all quantities and their derivatives. A dot is r d/dr.
Every check has a control: the same statement with one factor changed must fail. A test at random values is not a proof; the proofs are in the paper."""
import random, sys
from fractions import Fraction as Fr
import sympy as sp
random.seed(20261230); fails = 0
r, f, e, ta, rho, rho1, T, u, v, g, n = sp.symbols('r f e tau rho rho1 T u v g n')
def D(ex, rate): return sum(sp.diff(ex, s)*w for s, w in rate.items() if ex.has(s))
def zero(ex, N=40):
    vs = sorted(ex.free_symbols, key=str); fn = sp.lambdify(vs, ex, 'math')
    for _ in range(N):
        val = None
        while val is None:
            try: val = fn(*[Fr(random.randint(2, 97), random.randint(1, 13)) for _ in vs])
            except ZeroDivisionError: val = None
        assert isinstance(val, (Fr, int)); 
        if val != 0: return False
    return True
def check(name, ex, wrong):
    global fails
    a, b = zero(ex), zero(wrong); ok = a and not b; fails += not ok; print(('ok      ' if ok else 'FAILED  ')+name, flush=True)
# 1. neutral static scalar equation: u. = v/f, v. = (q-1) v + (g/n) q u, q = rho-2 tau X/H ; e = 1-X/n
X = n*(1-e); H = g-n+X; G = ta/(r*T); c = 2*X*T; q = rho-2*ta*X/H
rate = {r: r, f: 2*(f-e), e: ta*(1-e), T: ta*T, ta: ta*(1-rho+ta), rho: rho1, u: v/f, v: (q-1)*v+g/n*q*u}
check('c = 2XT is constant', D(c, rate), D(c*r, rate)); check('G. = -rho G', D(G, rate)+rho*G, D(G, rate)+2*rho*G)
def system(fac):
    be = -fac*2/(c*r)*e*(1-e/f); b = be+G/n; y = G/H**2*(v+g*u/n)+be*u/H; A = b*H/(f*G)+e/f-1; E = b**2/(f*G); return be, b, y, A, E
be, b, y, A, E = system(1); wb, wbb, wy, wA, wE = system(sp.Integer(2))
check('system, first equation', D(y, rate)-A*y+E*u, D(wy, rate)-wA*wy+wE*u); check('system, second equation', D(u, rate)-H**2/(f*G)*y+(A+1)*u, D(u, rate)-H**2/(f*G)*y+A*u)
check('(f b/r). = f G./(n r)', D(f*b/r, rate)-f*D(G, rate)/(n*r), D(f*b/r, rate)-2*f*D(G, rate)/(n*r))
Ed = D(E, rate); C0 = D(A, rate)-Ed/E*A+A**2+A-E*H**2/(f*G)                     # y.. + (1-E./E) y. = C0 y
yd = A*y-E*u; check('second-order equation', D(yd, rate)+(1-Ed/E)*yd-C0*y, D(yd, rate)+(1-Ed/E)*yd-(C0+1/f)*y)
check('coefficient of gamma is rho/(n f)', sp.diff(C0, g)-rho/(n*f), sp.diff(C0, g)-2*rho/(n*f)); check('coefficient is linear in gamma', sp.diff(C0, g, 2), sp.diff(C0*g, g, 2))
# 2. Gauss-Bonnet, neutral: tau = n-1-t, t. = -t(n+1-2t)
t = sp.Symbol('t'); tt = n-1-t; td = t*(n+1-2*t); ro = 1+tt-td/tt; check('Gauss-Bonnet: rho tau = n(n-1)-3nt+3t^2', ro*tt-(n*(n-1)-3*n*t+3*t*t), ro*tt-(n*(n-1)-2*n*t+3*t*t))
# 3. charged energy form: the squares of the criterion, and the form without theta, phi
Xs, xi, ys, ud, yd_, F1, F2, F1d, F2d = sp.symbols('X xi y ud yd F1 F2 F1d F2d'); m = g-n; H = m+Xs; P = ta/(T*H**2); Ph = u+ys; a = ud-xi*Ph/H; bb = ud+yd_-(m*ta+xi)/H*Ph-a
rate = {f: 2*f+2*(Xs-n)/n, Xs: -ta*Xs+xi, xi: -(n-1+ta)*xi, T: ta*T, ta: ta*(1-rho+ta), u: ud, ys: yd_, F1: F1d, F2: F2d}
def dens(k): return f*a**2+2*g/n*u*a+g/n*u**2+f*xi/(m*ta)*bb**2+g*xi/(m*ta)*(1+2*xi/(n*H))*ys**2-k*g*xi/(n*H)*u*ys
R = (g/n-F1)*(rho-2*ta*Xs/H)+F1d+F1-F1**2/f; R1 = g*(1+2*xi/(n*H))+F2d-(n-1)*F2-2*xi/H*F2-F2**2/f
sq = f*(a+F1/f*u)**2+f*xi/(m*ta)*(bb+F2/f*ys)**2+R*u**2+2*xi/H*(F1+F2-2*g/n)*u*ys+xi/(m*ta)*R1*ys**2
tot = P*(F1-g/n)*u**2+P*xi*F2/(m*ta)*ys**2
check('criterion: completed squares', P*(sq-dens(2))-D(tot, rate), P*(sq-dens(3))-D(tot, rate))
sub = {F1: 0, F2: 0, F1d: 0, F2d: 0}; plain = f*a**2+f*xi/(m*ta)*bb**2+g/n*(rho-2*ta*Xs/H)*u**2+g*xi/(m*ta)*(1+2*xi/(n*H))*ys**2-4*g*xi/(n*H)*u*ys
check('energy of the trial function', plain-sq.subs(sub), plain+u*ys-sq.subs(sub))
# 4. near-horizon matrix at gamma = n
kq = sp.Symbol('kq'); k = 4*kq; det = (g*rho/n-2*ta+kq)*(g+2*(k+ta)+kq)-4*(g-n)*ta*(k+ta)/n; check('determinant at gamma = n', det.subs(g, n)-(kq-(2*ta-rho))*(n+2*(k+ta)+kq), det.subs(g, n)-(kq-(2*ta-rho))*(n+2*(k+ta)))
print('RESULT ALL CHECKS PASSED' if not fails else 'RESULT FAILED'); sys.exit(1 if fails else 0)
