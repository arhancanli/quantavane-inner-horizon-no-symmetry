"""Numerical illustration, not used in any proof: the slowest axial modes of Reissner-Nordstroem-de Sitter black holes.

Chebyshev collocation for the axial (vector type) master equations psi_zz + (omega^2 - V) psi = 0 with the potentials of
Kodama and Ishibashi, Lambda = 3, angular momenta 1 to 5, both fields. psi = exp(i omega H) phi, where f H' is linear in r,
-1 at r_+ and 1 at r_c, so that phi is smooth at both horizons. A frequency is accepted if it is found with 50 and with
66 points. Floating point without error bounds. The polar potentials have the same modes and are not computed.
Checks: (1) for charge zero the frequencies agree with printed values (A. Zhidenko, gr-qc/0307012, gravitational, l = 2);
(2) close to extremality the slowest rate is that of l = 2, field -, and agrees with the formula of Theorem 4 of our preprint
on the modes (quantavane-near-extremal-gravitational-modes), lambda 2 kappa_+ /(kappa_+ + kappa_-); (3) controls: with a wrong potential (1) and (2) must fail."""
import sys
import numpy as np
from scipy.linalg import eig

bad = 0


def report(ok, text):
    global bad
    print(('ok      ' if ok else 'FAILED  ') + text, flush=True)
    bad += 0 if ok else 1


def cheb(N):
    x = np.cos(np.pi*np.arange(N + 1)/N)
    c = np.ones(N + 1)
    c[0] = c[-1] = 2
    c *= (-1.)**np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    D = np.outer(c, 1/c)/(X - X.T + np.eye(N + 1))
    return D - np.diag(D.sum(1)), x


def hole(rm, rp):                                           # Lambda = 3; horizons rm < rp < rc
    b = rm + rp
    rc = (-b + np.sqrt(b*b - 4*(rm**2 + rp**2 + rm*rp - 1)))/2
    s = b + rc
    Q2 = rm*rp*rc*s
    M = (s*(rm*rp + rm*rc + rp*rc) - rm*rp*rc)/2
    km = (rp - rm)*(rc - rm)*(rm + s)/rm**2/2 if rm > 0 else np.inf
    kp = (rp - rm)*(rc - rp)*(rp + s)/rp**2/2
    return rc, s, Q2, M, km, kp


def spectrum(rm, rp, l, sign, N, wrong):                    # frequencies in units of kappa_+
    rc, s, Q2, M, km, kp = hole(rm, rp)
    d, X = rp - rm, rc - rp
    D, x = cheb(N)
    Y = np.log(1 + X/d)
    y = Y*(1 + x)/2
    u = d*np.expm1(y)
    r = rp + u
    Dr = np.diag(np.exp(-y)/d*2/Y) @ D
    f = (r - rm)*(r - rp)*(rc - r)*(r + s)/r**2
    W, Wp = -1 + 2*u/X, 2/X
    rest = 4/X**2*r**2/((r - rm)*(r + s))                   # (1 - W^2)/f
    L = l*(l + 1)
    qq = 3*M - sign*np.sqrt(9*M*M + 4*Q2*(L - 2))
    U = (L - (0.8 if wrong else 1)*qq/r + 4*Q2/r**2)/r**2   # V/f ; wrong: another coefficient of 1/r
    one = np.eye(N + 1)
    A0 = Dr @ np.diag(f) @ Dr - np.diag(U)
    A1 = 1j*kp*(2*np.diag(W) @ Dr + Wp*one)
    A2 = kp**2*np.diag(rest)
    t = np.abs(A0).max(1)[:, None]
    A0, A1, A2 = A0/t, A1/t, A2/t
    O = np.zeros_like(A0)
    ev = eig(np.block([[O, one], [-A0, -A1]]), np.block([[one, O], [O, A2]]), right=False)
    return ev[np.isfinite(ev)]


def modes(rm, rp, l, sign, cap, wrong=False):               # accepted frequencies with 0 < -Im omega < cap kappa_+
    a, b = spectrum(rm, rp, l, sign, 50, wrong), spectrum(rm, rp, l, sign, 66, wrong)
    g = [w for w in a if -cap < w.imag < 0.5 and abs(w) < 400 and np.min(abs(b - w)) < 1e-3*max(1, abs(w))]
    return sorted(g, key=lambda w: -w.imag)


def lam(h, l, sign):
    L = l*(l + 1)
    return .5 + np.sqrt(.25 + (L + h + sign*np.sqrt(h*h + 2*L*(1 + h)))/h)


def uncharged(LM2, wrong=False):                            # l = 2, field -, charge zero, omega M
    M = np.sqrt(LM2/3)
    rp = min(z.real for z in np.roots([1, 0, -1, 2*M]) if abs(z.imag) < 1e-9 and z.real > 0)
    kp = hole(0., rp)[5]
    g = [w for w in modes(0., rp, 2, -1, 6., wrong) if w.real > 1e-3]
    w = g[0]*kp*M
    return complex(w)


printed = {0.02: 0.338391 - 0.0817564j, 0.06: 0.253289 - 0.0630425j, 0.10: 0.117916 - 0.0302105j}
for LM2, value in printed.items():
    w = uncharged(LM2)
    report(abs(w - value) < 3e-6, 'charge 0, Lambda M^2 = %.2f: omega M = %.6f %.7f i, printed %.6f %.7f i'
           % (LM2, w.real, w.imag, value.real, value.imag))
w = uncharged(0.02, wrong=True)
report(abs(w - printed[0.02]) > 1e-3, 'control: a wrong potential gives another value, %.6f %.7f i' % (w.real, w.imag))


def slowest(r0, d, wrong=False):
    rm, rp = r0 - d/2, r0 + d/2
    rc, s, Q2, M, km, kp = hole(rm, rp)
    cap = (1.5*lam(1 - 6*r0*r0, 2, -1) + 1)*km/kp
    out = []
    for l in range(1, 6):
        for sign in ((1,) if l == 1 else (-1, 1)):
            g = modes(rm, rp, l, sign, cap, wrong)
            if g:
                out.append((-g[0].imag*kp/km, abs(g[0].real)*kp/km, l, sign))
    return min(out), lam(1 - 6*r0*r0, 2, -1)*2*kp/(kp + km), 3*M*M, np.sqrt(Q2)/M


print('table: Lambda M^2, |Q|/M, (r_+ - r_-)/r_0, slowest rate/kappa_-, |Re omega|/kappa_-, l, field, formula, limit lambda_*')
for r0 in (0.05, 0.15, 0.30, 0.38):
    for x in (0.02, 0.004):
        (rate, re, l, sign), pred, LM2, QM = slowest(r0, x*r0)
        print('row     %.4f  %.5f  %.3f  %.4f  %7.3f  %d  %s  %.4f  %.4f'
              % (LM2, QM, x, rate, re, l, '+' if sign > 0 else '-', pred, lam(1 - 6*r0*r0, 2, -1)), flush=True)
        if x == 0.004:
            report(l == 2 and sign < 0 and re < 1e-2 and abs(rate/pred - 1) < 5e-4,
                   'slowest mode: l = 2, field -, purely damped, rate as in the formula; larger than 2: %s' % (rate > 2))
(rate, re, l, sign), pred, LM2, QM = slowest(0.30, 0.0012, wrong=True)
report(abs(rate/pred - 1) > 1e-2, 'control: with the wrong potential the rate %.4f does not agree with the formula %.4f' % (rate, pred))
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(0 if bad == 0 else 1)
