"""Tests for PROOF_CHI.md section 1 (numerical, not a proof): the identities (1.1) to (1.7).
h(t) = f~(t) + 3 e3(t),  e3 = eta(3t)^4/(eta(6t)^2 eta(t)),  q^(-1/24) 4 chi(q) = h(t) - D(t)."""
from mpmath import mp, mpf, mpc, pi, sqrt, exp, nstr, qp
import mock_theta as L
mp.dps = 40
L.mp.dps = 40

def e(x): return exp(2j * pi * x)
def eta(t): return e(t / 24) * qp(e(t))
def e3(t): return eta(3 * t) ** 4 / (eta(6 * t) ** 2 * eta(t))
def f(q):
    s = mpc(1); P = mpc(1); n = 1
    while True:
        P *= (1 + q ** n) ** 2
        t = q ** (n * n) / P; s += t
        if abs(t) < mpf(10) ** (-36): return s
        n += 1
def chi(q):
    s = mpc(1); P = mpc(1); n = 1
    while True:
        P *= (1 - q ** n + q ** (2 * n))
        t = q ** (n * n) / P; s += t
        if abs(t) < mpf(10) ** (-36): return s
        n += 1
def E3(q): return qp(q ** 3) ** 4 / (qp(q ** 6) ** 2 * qp(q))
def D(t): return 2 * L.V(6, 1, t) - 2 * L.V(6, 5, t)
def ft(t): return e(-t / 24) * f(e(t)) + D(t)
def h(t): return ft(t) + 3 * e3(t)
def Delta(w): return eta((w + 2) / 3) ** 4 / (eta((2 * w + 1) / 3) ** 2 * eta(w))
def B(t): return eta(t / 3) ** 4 / (eta(t / 6) ** 2 * eta(t))
def mob(g, t): return (g[0] * t + g[1]) / (g[2] * t + g[3])

pts = [mpc("0.13", "0.9"), mpc("-0.37", "0.6"), mpc("0.21", "1.4"), mpc("0.45", "0.35"), mpc("-0.08", "0.22")]
w = {}
def rec(k, v): w[k] = max(w.get(k, 0), abs(v))
for t in pts:
    q = e(t)
    rec("(1.1) q^(-1/24) 4chi = h - D", e(-t / 24) * 4 * chi(q) - (h(t) - D(t)))
    rec("Watson: 4 chi = f + 3 E3", 4 * chi(q) - f(q) - 3 * E3(q))
    rec("(1.2) e3(t+1) = e(-1/24) e3", e3(t + 1) - e(-mpf(1) / 24) * e3(t))
    rec("(1.2) f~(t+1) = e(-1/24) f~", ft(t + 1) - e(-mpf(1) / 24) * ft(t))
    W = t / (6 * t + 1)
    rec("(1.3) e3(t/(6t+1)) = (6t+1)^(1/2) e3", e3(W) - sqrt(6 * t + 1) * e3(t))
    rec("(1.3) f~(t/(6t+1)) = (6t+1)^(1/2) f~", ft(W) - sqrt(6 * t + 1) * ft(t))
    U = t / (2 * t + 1)
    rec("[PHI,(1.6)] f~(Ut) = e(1/3)(2t+1)^(1/2) f~", ft(U) - e(mpf(1) / 3) * sqrt(2 * t + 1) * ft(t))
    rec("(1.4) 3 e3(Ut) = e(-1/4)(2t+1)^(1/2) Delta", 3 * e3(U) - e(-mpf(1) / 4) * sqrt(2 * t + 1) * Delta(t))
    rec("extra (not used in the proof): e3(-1/t) = (2/3)(-it)^(1/2) B", e3(-1 / t) - mpf(2) / 3 * sqrt(-1j * t) * B(t))
    for name, g in (("G1=(5,-1;6,-1)", (5, -1, 6, -1)), ("G2=(7,-3;12,-5)", (7, -3, 12, -5))):
        gt = mob(g, t)
        rec("same multiplier on " + name + ": f~(gt)/f~(t) - e3(gt)/e3(t)", ft(gt) / ft(t) - e3(gt) / e3(t))
# leading term of e(-1/12) Delta(w): q^(-1/24) (1 + O(q^(1/3)))
for y in (2, 4, 8):
    t = mpc("0.3", y)
    print("y=%d  e(-1/12) Delta / q^(-1/24) - 1 = %s   (q^(1/3) has modulus %s)" % (y, nstr(abs(e(-mpf(1) / 12) * Delta(t) / e(-t / 24) - 1), 4), nstr(abs(e(t / 3)), 4)))
# major arc identity at q = e(-1/6) e^(-z)
K6 = sqrt(pi / 3) * e(-mpf(5) / 36)
for z in (mpc("0.3", "0.1"), mpc("0.08", "-0.07"), mpc("0.7", "0.6"), mpc("0.02", "0.015")):
    t = -mpf(1) / 6 + 1j * z / (2 * pi); tp = mpf(1) / 6 + 1j * pi / (18 * z)
    q = e(t); Q = e(tp)
    mu = z ** mpf(-0.5) * exp(pi ** 2 / (216 * z) - z / 24)
    rhs = K6 * mu * (f(Q) + 3 * E3(Q)) + K6 * e(mpf(1) / 144) * z ** mpf(-0.5) * exp(-z / 24) * D(tp) - e(-mpf(1) / 144) * exp(-z / 24) * D(t)
    rec("(1.7) major arc identity (relative)", (4 * chi(q) - rhs) / abs(4 * chi(q)))
    rec("      tau' = tau/(6 tau+1)", tp - t / (6 * t + 1))
    print("z=%s  |4chi|/|4 K6 mu| = %s" % (nstr(z, 3), nstr(abs(4 * chi(q)) / abs(4 * K6 * mu), 6)))
for k, v in w.items():
    print("%-66s %s" % (k, nstr(v, 3)))
