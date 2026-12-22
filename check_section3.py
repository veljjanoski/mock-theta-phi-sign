"""Tests (numerical) for PROOF.md section 3: the reduction lemma (Lemma 3) and the minor-arc bound (Proposition 3).
For tau = x + iy reduce to tau* = gamma tau in the standard fundamental domain, gamma = (a b; c d), c >= 1.
Claims tested at every sample point:
 (A) |f~(tau)| = |c tau + d|^(-1/2) |g_j(tau*)|, with j = 1 if c is even and j in {2,3} if c is odd;
 (B) c even: |e1(tau)| = |c tau + d|^(-1/2) |e1(tau*)|;   c odd: |e1(tau)| = 2 |c tau+d|^(-1/2) |eta(tau*)|^3/|eta((tau*+k)/2)|^2
     for k = 0 or 1;        e1 = eta(tau)^3/eta(2 tau)^2 = q^(-1/24) E(q);
 (C) c = 2:  |f~(tau) + e1(tau)| = |2 tau + d|^(-1/2) |f~(tau*) - e1(tau*)|;
 (D) the final bounds:  |f~ + e1| <= |c tau+d|^(-1/2) * C,  C = 4 (c odd), 3 (c = 2), 2.02 e^(pi y*/12) + 2.85 (c even >= 4);
 (E) on the minor arcs (|x -+ 1/4| > y):  |F(q)| <= y^(-1/2) (0.85 e^(pi/(384 y)) + 5.2) + 8.
"""
import random
from mpmath import mp, mpf, mpc, pi, sqrt, exp, nstr, qp, floor
import mock_theta as L
mp.dps = 60
L.mp.dps = 60


def f(q):
    s = mpc(1); P = mpc(1); n = 1
    while True:
        P *= (1 + q ** n) ** 2
        t = q ** (n * n) / P
        s += t
        if abs(t) < mpf(10) ** (-50) and n > 3:
            return s
        n += 1


def e(x):
    return exp(2j * pi * x)


def eta(t):
    return e(t / 24) * qp(e(t))


def e1(t):
    return eta(t) ** 3 / eta(2 * t) ** 2


def ft(t):
    return e(-t / 24) * f(e(t)) + 2 * L.V(6, 1, t) - 2 * L.V(6, 5, t)


def wt(t):
    return 2 * e(2 * t / 3) * L.omega(e(t)) - 2 * L.V(6, 2, 2 * t) - 2 * L.V(6, 4, 2 * t)


def reduce(tau):
    a, b, c, d = 1, 0, 0, 1
    t = tau
    for _ in range(10000):
        m = int(floor(t.real + mpf(1) / 2))
        t = t - m; a -= m * c; b -= m * d
        if abs(t) >= 1 - mpf(10) ** -30:
            break
        t = -1 / t; a, b, c, d = -c, -d, a, b
    if c < 0:
        a, b, c, d = -a, -b, -c, -d
    return t, (a, b, c, d)


def Bnd(y):
    return 2 * sum(exp(-pi * b * b * y / 12) for b in (1, 5, 7, 11)) + 2 / sqrt(3) / sqrt(y)


random.seed(7)
w = {}
def rec(k, v):
    w[k] = max(w.get(k, 0), v)
cnt = {"odd": 0, "2": 0, "even>=4": 0, "minor": 0}
samples = []
for y in ("0.15", "0.08", "0.04", "0.02", "0.012"):
    for i in range(60):
        samples.append(mpc(mpf(random.random()) - mpf("0.5"), mpf(y)))
    for x0 in (0, 0.25, -0.25, 0.5, 1 / 3.0, 1 / 6.0, 1 / 8.0, 0.2):
        for dx in (0.3, 1.01, 1.5, 3.0, -1.2):
            samples.append(mpc(mpf(x0) + mpf(dx) * mpf(y), mpf(y)))
for tau in samples:
    y = tau.imag; x = tau.real
    ts, (a, b, c, d) = reduce(tau)
    ys = ts.imag
    assert ys >= sqrt(3) / 2 - mpf(10) ** -20 and a * d - b * c == 1 and c >= 1
    assert abs((a * tau + b) / (c * tau + d) - ts) < mpf(10) ** -40
    j = abs(c * tau + d) ** -0.5
    F1 = ft(tau); E1 = e1(tau)
    gs = [abs(ft(ts)), abs(wt(ts / 2)), abs(wt((ts + 1) / 2))]
    if c % 2 == 0:
        rec("(A) c even", abs(abs(F1) - j * gs[0]) / abs(F1))
        rec("(B) c even", abs(abs(E1) - j * abs(e1(ts))) / abs(E1))
    else:
        rec("(A) c odd", min(abs(abs(F1) - j * gs[1]), abs(abs(F1) - j * gs[2])) / abs(F1))
        rec("(B) c odd", min(abs(abs(E1) - 2 * j * abs(eta(ts)) ** 3 / abs(eta((ts + k) / 2)) ** 2) for k in (0, 1)) / abs(E1))
    S = abs(F1 + E1)
    if c % 2 == 1:
        cnt["odd"] += 1; rec("(D) c odd, ratio to 4", S / (4 * j))
    elif c == 2:
        cnt["2"] += 1
        rec("(C) c = 2", abs(S - j * abs(ft(ts) - e1(ts))) / S)
        rec("(D) c = 2, ratio to 3", S / (3 * j))
    else:
        cnt["even>=4"] += 1
        rec("(D) c even >= 4, ratio", S / (j * (mpf("2.02") * exp(pi * ys / 12) + mpf("2.85"))))
    q = e(tau); Fq = f(q) + qp(q) ** 3 / qp(q * q) ** 2
    rec("|D(tau)| / B(y)", abs(2 * L.V(6, 1, tau) - 2 * L.V(6, 5, tau)) / Bnd(y))
    xm = x - floor(x + mpf(1) / 2)
    if abs(xm - mpf(1) / 4) > y and abs(xm + mpf(1) / 4) > y:
        cnt["minor"] += 1
        rec("(E) minor arcs, ratio", abs(Fq) / (y ** -0.5 * (mpf("0.85") * exp(pi / (384 * y)) + mpf("5.2")) + 8))
print("points:", len(samples), cnt)
for k, v in sorted(w.items()):
    print("%-28s %s" % (k, nstr(v, 6)))
print("(A),(B),(C) are identities: values must be ~1e-40.  (D),(E) are bounds: values must be <= 1.")
