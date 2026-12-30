#!/usr/bin/env python3
"""Floating point, an illustration and not a proof: the number of independent directions with negative energy of the charged energy form
(energy of the trial function in the paper, piecewise linear functions of ln(r-1), 400 elements, vanishing far away), and the largest
1-Q^2/Q^2_ext for which the l-mode grows. Examples A, B, D and E of certificates.json (a3 = 0)."""
import json, sys
import numpy as np
from fractions import Fraction as Fr
def data(n, a, L, d, r):
    x = 1/r; w0 = 1+a+L; Q2 = ((n+1)*w0-2*(1+2*a))/(n-1)-d; mu = w0+Q2; B = mu*x**(n+1)-Q2*x**(2*n); w = np.sqrt(1+4*a*(B-L)); psi = (w-1)/(2*a)
    S = (n+1)*mu*x**(n+1)-2*n*Q2*x**(2*n); Sd = (n+1)**2*mu*x**(n+1)-4*n*n*Q2*x**(2*n); c = -2*a*S/w**2; ta = n-1+c; rho = 1+ta-(2*a*Sd/w**2-2*c*c)/ta
    X = n/2*((n+1)*mu-2*n*Q2*x**(n-1))*x**(n-1)/w; xi = n*n*(n-1)*Q2*x**(2*n-2)/w; return x, psi, w, ta, rho, X, xi
def quotient(n, a, L):                              # W(x^2)-B at the extremal charge divided by (1-x)^2, exact
    a, L = Fr(a), Fr(L); w0 = 1+a+L; Q = ((n+1)*w0-2*(1+2*a))/(n-1); g = [Fr(0)]*(2*n+1); g[0] = L; g[2] = Fr(1); g[4] += a; g[n+1] -= w0+Q; g[2*n] += Q
    for _ in range(2):
        c = Fr(0); h = []
        for t in g: c += t; h.append(c)
        assert h[-1] == 0; g = h[:-1]
    return np.array([float(t) for t in g]), float(Q)
def count(n, a, L, d, l, G, N=400, ylo=1e-10, yhi=1e3):
    g = l*(l+n-1.); m = g-n; s = np.linspace(np.log(ylo), np.log(yhi), N+1); h = s[1]-s[0]; A = np.zeros((N+1, 2, 2)); C = np.zeros((N, 2, 2))
    for t in (.5-.5/3**.5, .5+.5/3**.5):
        y = np.exp(s[:-1]+t*h); r = 1+y; x, psi, w, ta, rho, X, xi = data(n, a, L, d, r); H = m+X; omx = y/r
        f = (omx**2*np.polyval(G[::-1], x)+d*(x**(n+1)-x**(2*n)))/(x*x*(1+a*(x*x+psi))); P = ta*x**(n-1)/(w*H*H)*h/2*y/r
        def rows(N_, D_): z = xi/H*N_; p = np.array([D_-z, -z]); q = np.array([D_, D_])-(m*ta+xi)/H*N_-p; return p, q, N_
        def form(i, j):
            (p, q, N_), (p2, q2, M_) = i, j; K = np.einsum('ik,jk,k->ijk', p, p2, f*P)+np.einsum('ik,jk,k->ijk', q, q2, f*xi/(m*ta)*P); o = N_*M_*P
            K[0, 0] += g/n*(rho-2*ta*X/H)*o; K[1, 1] += g*xi/(m*ta)*(1+2*xi/(n*H))*o; K[0, 1] -= 2*g*xi/(n*H)*o; K[1, 0] -= 2*g*xi/(n*H)*o; return np.moveaxis(K, 2, 0)
        D_ = r/y/h; R0, R1 = rows(1-t, -D_), rows(t, D_); A[:-1] += form(R0, R0); A[1:] += form(R1, R1); C += form(R0, R1)
    A, C = A[:-1], C[:-1]; neg = 0                  # the function vanishes at the far end only
    for i in range(N):
        S = A[i] if i == 0 else A[i]-C[i-1].T@np.linalg.solve(S, C[i-1])
        neg += (np.linalg.det(S) < 0)+2*(np.linalg.det(S) > 0 and S[0, 0] < 0)
    return int(neg)
def main():
    ok = True
    for e in json.load(open('certificates.json')):
        if e['name'] not in 'ABDE': continue
        n = e['D']-2; a, L = float(Fr(e['a2'])), float(Fr(e['L'])); G, Q = quotient(n, e['a2'], e['L']); ls = (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 20)
        print('example', e['name'], 'Q2_ext %.4f' % Q); print('  1-Q2/Q2_ext    number for l = '+' '.join(map(str, ls)))
        for rel in (0, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 2e-2, 3e-2, 4e-2, 6e-2):
            c = [count(n, a, L, rel*Q, l, G) for l in ls]; print('  %-10g     ' % rel, *c, flush=True); ok &= all(c[ls.index(int(l))] == 0 for l in e['no_growth'])
        out = []
        for l in ls:
            if count(n, a, L, 0., l, G) == 0: out.append('-'); continue
            lo, hi = -9., 0.
            for _ in range(11):
                mid = (lo+hi)/2
                if count(n, a, L, 10**mid*Q, l, G) > 0: lo = mid
                else: hi = mid
            out.append('%.2g' % 10**lo)
        print('  largest 1-Q2/Q2_ext with growth:', *out, flush=True)
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
main()
