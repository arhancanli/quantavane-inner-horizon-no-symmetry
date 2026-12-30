"""Exact check of Lemma 4.1: the terms with one transversal derivative at the inner horizon, in the damped gauge.

The Einstein-Maxwell equations in the gauge (4.2) are linearised at a Reissner-Nordstroem-de Sitter black hole with three
horizons and inner horizon r = 1. The program inserts h = q*c, a = q*c' with constants c, c' and evaluates at q = 0. There
exactly the terms with one derivative d/dq survive. The result is the matrix M of (4.4), which is compared with the table
(4.5) and with the list (4.6) of the other entries. Everything is exact (sympy, rational numbers).
Controls: without damping, with the wrong sign of the damping and with a wrong electric charge the checks must fail."""
import sys
import sympy as sp

w, q, t, p, e = sp.symbols('w q theta phi e')
X = [w, q, t, p]
S = range(4)
R = sp.Rational
bad = 0


def report(ok, text):
    global bad
    print(('ok      ' if ok else 'FAILED  ') + text, flush=True)
    bad += 0 if ok else 1


def lin(x):
    return x.subs(e, 0) + e*sp.diff(x, e).subs(e, 0)


def christoffel(g, gi):
    return [[[lin(sp.expand(sum(gi[l, s]*(sp.diff(g[s, m], X[n]) + sp.diff(g[s, n], X[m]) - sp.diff(g[m, n], X[s]))
                                for s in S)/2)) for n in S] for m in S] for l in S]


class Hole:
    def __init__(self, Lam, Q, factor=1):
        self.Lam, self.Q = Lam, Q
        self.M = (1 + Q**2 - Lam/3)/2                       # mu(1) = 0
        self.kappa = (Q**2 + Lam - 1)/2                     # -mu'(1)/2
        x = sp.symbols('x')
        roots = sorted(sp.real_roots(sp.Poly(-Lam/3*x**4 + x**2 - 2*self.M*x + Q**2, x)), key=lambda z: z.evalf(30))
        self.roots = [z for z in roots if z > 0]
        r = 1 + self.kappa*q
        mu = 1 - 2*self.M/r + Q**2/r**2 - Lam*r**2/3
        G = sp.together(-mu/self.kappa**2)
        self.g0 = sp.Matrix([[G, -1, 0, 0], [-1, 0, 0, 0], [0, 0, r**2, 0], [0, 0, 0, r**2*sp.sin(t)**2]])
        self.g0i = sp.Matrix([[0, -1, 0, 0], [-1, -G, 0, 0], [0, 0, 1/r**2, 0], [0, 0, 0, 1/(r**2*sp.sin(t)**2)]])
        self.Aw = -factor*Q/(self.kappa*r)                  # F_qw = d_q A_w = Q/r^2
        self.G0 = christoffel(self.g0, self.g0i)


def equations(H, h, a, damp):
    """-2(Ric - Lam g - 2T - (1/2) L_Z g) and nabla^m F_mn + d_n z, up to first order in e."""
    g = H.g0 + e*h
    gi = H.g0i - e*H.g0i*h*H.g0i
    A = [H.Aw + e*a[0], e*a[1], e*a[2], e*a[3]]
    Ga = christoffel(g, gi)
    F = [[sp.diff(A[n], X[m]) - sp.diff(A[m], X[n]) for n in S] for m in S]
    Ric = sp.zeros(4)
    for m in S:
        for n in range(m, 4):
            Ric[m, n] = Ric[n, m] = (sum(sp.diff(Ga[l][m][n], X[l]) - sp.diff(Ga[l][m][l], X[n]) for l in S)
                                     + sum(Ga[l][l][s]*Ga[s][m][n] - Ga[l][n][s]*Ga[s][m][l] for l in S for s in S))
    Fu = [[sum(gi[n, b]*F[m][b] for b in S) for n in S] for m in S]
    F2 = sum(Fu[m][n]*sum(gi[m, s]*F[s][n] for s in S) for m in S for n in S)
    T = sp.Matrix(4, 4, lambda m, n: sum(Fu[m][s]*F[n][s] for s in S) - g[m, n]*F2/4)
    Wu = [sum(gi[m, n]*(Ga[l][m][n] - H.G0[l][m][n]) for m in S for n in S) for l in S]
    Z = [sum(g[n, l]*Wu[l] for l in S) + damp*2*e*h[1, n] for n in S]
    LZ = sp.Matrix(4, 4, lambda m, n: sp.diff(Z[n], X[m]) + sp.diff(Z[m], X[n]) - 2*sum(Ga[l][m][n]*Z[l] for l in S))
    E1 = -2*(Ric - H.Lam*g - 2*T - LZ/2)
    z = (sum(gi[m, n]*(sp.diff(e*a[n], X[m]) - sum(H.G0[l][m][n]*e*a[l] for l in S)) for m in S for n in S)
         + damp*2*e*a[1])

    def dF(k, m, n):
        return sp.diff(F[m][n], X[k]) - sum(Ga[l][k][m]*F[l][n] + Ga[l][k][n]*F[m][l] for l in S)
    E2 = [sum(gi[m, k]*dF(k, m, n) for m in S for k in S) + sp.diff(z, X[n]) for n in S]
    return E1, E2


names = ['ww', 'wq', 'qq', 'wt', 'wp', 'qt', 'qp', 'tt', 'tp', 'pp', 'aw', 'aq', 'at', 'ap']
index = [(0, 0), (0, 1), (1, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
weight = dict(zip(names, [-2, 0, 2, -1, -1, 1, 1, 0, 0, 0, -1, 1, 0, 0]))
table = dict(zip(names, [-2, -1, 0, -1, -1, 0, 0, 0, 0, 0, -1, 0, 0, 0]))      # (4.5)


def background_ok(H):
    E1, E2 = equations(H, sp.zeros(4), [0]*4, 1)
    return all(sp.simplify(x.subs(e, 0)) == 0 for x in list(E1) + E2)


def matrix(H, damp, theta):
    pt = {q: 0, t: theta}
    ev = lambda x: sp.nsimplify(sp.simplify(sp.diff(x, e).subs(e, 0).subs(pt)))
    M = sp.zeros(14)
    for j in range(14):
        h, a = sp.zeros(4), [0]*4
        if j < 10:
            m, n = index[j]
            h[m, n] = h[n, m] = q
        else:
            a[j - 10] = q
        E1, E2 = equations(H, h, a, damp)
        for i in range(10):
            M[i, j] = ev(E1[index[i]])
        for i in range(4):
            M[10 + i, j] = ev(E2[i])
    return -M/2 - sp.eye(14)                                # -2M is the coefficient of d_q beside -2 d_w d_q - d_q(G d_q)


def expected_rest(H, theta):                                # (4.6) at r = 1, with e0 = F_qw = Q
    e0, s2 = H.Q, sp.sin(theta)**2
    return {('wq', 'aw'): -2*e0, ('qt', 'at'): -2*e0, ('qp', 'ap'): -2*e0, ('tt', 'aw'): -2*e0, ('pp', 'aw'): -2*e0*s2,
            ('aq', 'wq'): -e0/2, ('aq', 'tt'): -e0/4, ('aq', 'pp'): -e0/(4*s2), ('at', 'wt'): -e0/2, ('ap', 'wp'): -e0/2}


def compare(M, H, theta):
    diag = all(M[i, i] == table[names[i]] for i in range(14))
    rest = {(names[i], names[j]): M[i, j] for i in range(14) for j in range(14) if i != j and M[i, j] != 0}
    want = expected_rest(H, theta)
    return (diag, set(rest) == set(want) and all(sp.simplify(rest[k] - want[k]) == 0 for k in want),
            all(weight[a] > weight[b] for a, b in rest))


for Lam, Q, theta in ((R(1, 10), R(21, 20), sp.pi/3), (R(1, 5), R(19, 20), sp.pi/4)):
    H = Hole(Lam, Q)
    LM2 = Lam*H.M**2
    print('hole: Lambda = %s, Q = %s, M = %s, Lambda M^2 = %.4f, horizons %s'
          % (Lam, Q, H.M, float(LM2), ', '.join('%.4f' % z.evalf() for z in H.roots)), flush=True)
    report(len(H.roots) == 3 and H.roots[0] == 1 and H.kappa > 0 and LM2 < R(2, 9),
           'three horizons, the inner one at r = 1, 0 < Lambda M^2 < 2/9')
    report(background_ok(H), 'the background solves the equations')
    M = matrix(H, 1, theta)
    d, o, tri = compare(M, H, theta)
    report(d, 'diagonal entries equal to table (4.5)')
    report(o, 'the other entries equal to list (4.6)')
    report(tri, 'every component is fed only by components of smaller weight')

H = Hole(R(1, 10), R(21, 20))
M0 = matrix(H, 0, sp.pi/3)
grow = {names[i]: M0[i, i] for i in range(14) if M0[i, i] > 0}
report(not compare(M0, H, sp.pi/3)[0] and grow == {'qq': 2, 'qt': 1, 'qp': 1, 'aq': 1},
       'control: without damping the check of (4.5) fails, growing entries %s' % grow)
M1 = matrix(H, -1, sp.pi/3)
report(not compare(M1, H, sp.pi/3)[0] and M1[2, 2] == 4, 'control: with the wrong sign of the damping the check of (4.5) fails')
report(not background_ok(Hole(R(1, 10), R(21, 20), factor=2)), 'control: twice the electric field is no solution')
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(0 if bad == 0 else 1)
