"""Exact checks of the algebra in Sections 7 and 8 and of the number in Theorem 1.

(a) Solution operators (7.2) of the linearised constraints: with d_k replaced by a variable X_k, I_v by 1/(v.X) and II_v by
    1/(v.X)^2 the identities are rational identities; they are tested at random rational points.
(b) The axial perturbation (8.3) with Y = xyz satisfies the linearised constraints for every radius function r(s), and the
    component (8.4) of the magnetic part of the Weyl tensor is 12 k Y/r^2 up to the sign of the orientation.
(c) lambda_* = 3 exactly at Lambda M^2 = (17 sqrt5 - 31)/36.
Controls: one term changed in (a), another constant in (b)."""
import random
import sys
from fractions import Fraction as Fr

import sympy as sp

bad = 0


def report(ok, text):
    global bad
    print(('ok      ' if ok else 'FAILED  ') + text, flush=True)
    bad += 0 if ok else 1


# (a)
random.seed(7)
R3 = range(3)


def vec():
    return [Fr(random.randint(-9, 9), random.randint(1, 9)) for _ in R3]


def operators(v, X, f, F, wrong=False):
    s = sum(a*b for a, b in zip(v, X))
    I, II = 1/s, 1/s**2
    E = [v[i]*I*F for i in R3]
    kt = [[v[i]*v[j]*II*F for j in R3] for i in R3]
    tr = sum(kt[i][i] for i in R3)
    k = [[kt[i][j] - (tr/2 if i == j else 0) for j in R3] for i in R3]
    T = [[v[i]*I*f[j] for j in R3] for i in R3]
    U = [[[v[m]*II*(v[i]*f[j] - v[j]*f[i]) for j in R3] for i in R3] for m in R3]
    A = [[[-U[m][i][j] + (0 if wrong else U[i][m][j]) + U[j][m][i] for j in R3] for i in R3] for m in R3]
    pi = [[T[i][j] + sum(X[m]*A[m][i][j] for m in R3)/2 for j in R3] for i in R3]
    return E, k, pi


def holds(wrong=False):
    n = 0
    while n < 200:
        v, X, f, F = vec(), vec(), vec(), vec()[0]
        if sum(a*b for a, b in zip(v, X)) == 0:
            continue
        E, k, pi = operators(v, X, f, F, wrong)
        X2, tr = sum(x*x for x in X), sum(k[i][i] for i in R3)
        if not (sum(X[i]*E[i] for i in R3) == F and sum(X[i]*X[j]*k[i][j] for i in R3 for j in R3) - X2*tr == F
                and all(k[i][j] == k[j][i] for i in R3 for j in R3)
                and all(sum(X[i]*pi[i][j] for i in R3) == f[j] for j in R3)
                and all(pi[i][j] == pi[j][i] for i in R3 for j in R3)):
            return False
        n += 1
    return True


report(holds(), 'solution operators of the linearised constraints: divergence, double divergence, symmetry (200 random points)')
report(not holds(wrong=True), 'control: with one term left out the identities fail')

# (b)
s, th, ph = sp.symbols('s theta phi', positive=True)
r, k, K1, V = [sp.Function(n)(s) for n in ('r', 'k', 'K1', 'V')]
x = [s, th, ph]
Y = sp.sin(th)**2*sp.cos(th)*sp.sin(ph)*sp.cos(ph)
h = sp.diag(1, r**2, r**2*sp.sin(th)**2)
hi = h.inv()
sig = sp.diag(1, sp.sin(th)**2)
Gam = [[[sum(hi[l, m]*(sp.diff(h[m, i], x[j]) + sp.diff(h[m, j], x[i]) - sp.diff(h[i, j], x[m])) for m in R3)/2 for j in R3]
        for i in R3] for l in R3]
S = [sp.diff(Y, ph)/sp.sin(th), -sp.sin(th)*sp.diff(Y, th)]      # S_A = eps_A^B d_B Y on the unit sphere
y2 = [th, ph]
si = sig.inv()
g2 = [[[sum(si[c, d]*(sp.diff(sig[d, a], y2[b]) + sp.diff(sig[d, b], y2[a]) - sp.diff(sig[a, b], y2[d])) for d in (0, 1))/2
        for b in (0, 1)] for a in (0, 1)] for c in (0, 1)]
DS = [[sp.diff(S[b], y2[a]) - sum(g2[c][a][b]*S[c] for c in (0, 1)) for b in (0, 1)] for a in (0, 1)]


def perturbation(number):
    j = sp.diff(r**2*k, s)/number
    P = sp.zeros(3)
    for a in (0, 1):
        P[0, a + 1] = P[a + 1, 0] = k*S[a]
        for b in (0, 1):
            P[a + 1, b + 1] = j*(DS[a][b] + DS[b][a])
    return P


def cov(P):
    return [[[sp.diff(P[i, j], x[m]) - sum(Gam[l][m][i]*P[l, j] + Gam[l][m][j]*P[i, l] for l in R3) for j in R3] for i in R3]
            for m in R3]


def constraints_hold(P):
    D = cov(P)
    K0 = sp.diag(K1, r*V, r*V*sp.sin(th)**2)
    div = [sp.simplify(sum(hi[m, i]*D[m][i][j] for m in R3 for i in R3)) for j in R3]
    tr = sp.simplify(sum(hi[i, i]*P[i, i] for i in R3))
    pair = sp.simplify(sum(hi[i, i]*hi[j, j]*K0[i, j]*P[i, j] for i in R3 for j in R3))
    return div == [0, 0, 0] and tr == 0 and pair == 0


P = perturbation(10)
report(constraints_hold(P), 'the axial perturbation has divergence 0, trace 0 and is orthogonal to K_0')
D = cov(P)
H = sp.simplify((D[1][2][0] - D[2][1][0])/(r**2*sp.sin(th)))
report(sp.simplify(H - 12*k*Y/r**2) == 0 or sp.simplify(H + 12*k*Y/r**2) == 0, 'curl component: +-12 k Y/r^2')
report(not constraints_hold(perturbation(9)), 'control: with 9 in place of 10 the divergence is not 0')

# (c)
q5 = sp.sqrt(5)
hh = (3 - q5)/2
lam = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + (6 + hh - sp.sqrt(hh**2 + 12*(1 + hh)))/hh)
xx = (1 - hh)/2
report(sp.simplify(sp.nsimplify(lam - 3)) == 0 or abs(sp.N(lam - 3, 60)) < sp.Float(10)**-50, 'lambda_* = 3 at h = (3 - sqrt5)/2')
report(sp.simplify(xx*(1 - 2*xx/3)**2 - (17*q5 - 31)/36) == 0, 'there Lambda M^2 = (17 sqrt5 - 31)/36 = %s' % sp.N((17*q5 - 31)/36, 8))
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(0 if bad == 0 else 1)
