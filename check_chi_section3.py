"""Tests for PROOF_CHI.md sections 3.1 and 3.2.
Part A (EXACT, rational arithmetic): the character of r = eta(t)^4 eta(6t)^2/(eta(2t)^2 eta(3t)^4) on the Schreier
        generators of Gamma_0(6), from Dedekind sums (DLMF 27.14.11, 27.14.14).
Part B (numerical): r(g t) = (-1)^(c/2) r(t) on random elements of Gamma_0(6); the coset identities.
Part C (numerical): the reduction lemma at sample points, all four classes gcd(c,6)."""
import random
from fractions import Fraction as Fr
from math import gcd, floor as ifloor
from mpmath import mp, mpf, mpc, pi, sqrt, exp, nstr, qp, floor
from chi_lib import *
setdps(50)

# ---------- Part A
def ded(h, k):
    if k == 1: return Fr(0)
    s = Fr(0)
    for r in range(1, k):
        x = Fr(h * r, k)
        s += Fr(r, k) * (x - (x.numerator // x.denominator) - Fr(1, 2))
    return s
def char_exponent(a, b, c, d):
    """r(g t) = exp(pi i * E) r(t) for g = (a b; c d) in Gamma_0(6), c > 0:  E = -(4 s(d,c) - 2 s(d,c/2) - 4 s(d,c/3) + 2 s(d,c/6))."""
    assert c > 0 and c % 6 == 0 and a * d - b * c == 1
    return -(4 * ded(d, c) - 2 * ded(d, c // 2) - 4 * ded(d, c // 3) + 2 * ded(d, c // 6))
gens = {"A1 = U^2 (U T^2)^-1": (5, -2, 18, -7), "A2 = U T U (U T)^-1": (7, -2, 18, -5),
        "A3 = U T^2 U": (5, 2, 12, 5), "-A4, A4 = U T^3 U^-1": (5, -3, 12, -7), "U^3": (1, 0, 6, 1)}
print("Part A (exact):")
okA = True
for name, (a, b, c, d) in gens.items():
    E = char_exponent(a, b, c, d)
    want = Fr(c // 2)
    good = (E - want) % 2 == 0
    okA &= good
    print("  %-22s (a b; c d) = (%d %d; %d %d)   E = %s   c/2 = %d   E = c/2 mod 2: %s" % (name, a, b, c, d, E, c // 2, good))
# all of Gamma_0(6) with small entries, as an extra exact check
cnt = 0; bad = 0
for c in range(6, 121, 6):
    for d in range(-c + 1, c):
        if gcd(c, abs(d)) != 1: continue
        a = pow(d, -1, c); b = (a * d - 1) // c
        cnt += 1
        if (char_exponent(a, b, c, d) - Fr(c // 2)) % 2 != 0: bad += 1
print("  exact check on all (c,d), 6 | c <= 120:", cnt, "matrices,", bad, "failures;  generators OK:", okA)

# ---------- Part B
def r(t): return eta(t) ** 4 * eta(6 * t) ** 2 / (eta(2 * t) ** 2 * eta(3 * t) ** 4)
def e1(t): return eta(t) ** 3 / eta(2 * t) ** 2
def mob(g, t): return (g[0] * t + g[1]) / (g[2] * t + g[3])
def Delta(w): return eta((w + 2) / 3) ** 4 / (eta((2 * w + 1) / 3) ** 2 * eta(w))
def kap(w): return ft(w) - e(-mpf(1) / 12) * Delta(w)
random.seed(11)
t0 = mpc("0.137", "0.83")
wB = 0; wB2 = 0; wB3 = 0
for _ in range(40):
    while True:
        c = 6 * random.randint(1, 3); d = random.randint(-7, 7)      # small entries: Im(g t) stays large enough for the series
        if gcd(c, abs(d)) == 1 and d != 0: break
    a = pow(d, -1, c) + c * random.randint(-1, 1); b = (a * d - 1) // c
    g = (a, b, c, d); gt = mob(g, t0)
    wB = max(wB, abs(r(gt) - (-1) ** (c // 2) * r(t0)))
    wB2 = max(wB2, abs(ft(gt) / ft(t0) - e3(gt) / e3(t0)))            # same multiplier of f~ and e3
    wB3 = max(wB3, abs(ft(gt) / ft(t0) - (-1) ** (c // 2) * e1(gt) / e1(t0)))   # chi_2 = (-1)^(c/2)
print("Part B: r(gt) = (-1)^(c/2) r(t): %s ;  f~ and e3 same multiplier on Gamma_0(6): %s ;  f~ = (-1)^(c/2) x e1 multiplier: %s" % (nstr(wB, 3), nstr(wB2, 3), nstr(wB3, 3)))
wk = 0
for t in (mpc("0.2", "0.9"), mpc("-0.4", "1.3")):
    wk = max(wk, abs(kap(t + 3) - e(-mpf(1) / 8) * kap(t)), abs(h(t / (2 * t + 1)) - e(mpf(1) / 3) * sqrt(2 * t + 1) * kap(t)))
print("        kappa(t+3) = e(-1/8) kappa(t) and h(Ut) = e(1/3)(2t+1)^(1/2) kappa(t):", nstr(wk, 3))

# ---------- Part C
def reduce(tau):
    a, b, c, d = 1, 0, 0, 1; t = tau
    while True:
        n = int(floor(t.real + mpf(1) / 2))
        if n: t = t - n; a, b = a - n * c, b - n * d
        if abs(t) < 1 - mpf(10) ** (-30):
            t = -1 / t; a, b, c, d = -c, -d, a, b
        else: break
    if c < 0: a, b, c, d = -a, -b, -c, -d
    return t, (a, b, c, d)
def poch(x):
    return qp(x)
ys0 = sqrt(mpf(3)) / 2
rho3 = exp(-2 * pi * ys0 / 3); rho6 = exp(-2 * pi * ys0 / 6); r2 = exp(-2 * pi * ys0)
C1 = mpf(2) / 3 / (poch(rho3) ** 4 * poch(rho6) ** 2 * poch(r2))
C3 = 2 * exp(-2 * pi * ys0 / 3) / (poch(exp(-3 * pi * ys0)) ** 2 * poch(r2))
s1 = exp(-2 * pi * ys0 / 3)
def Lam2(s): return 4 * s / (1 - s) ** 2 + 2 * s ** 2 / (1 - s ** 2) ** 2 + s ** 3 / (1 - s ** 3) ** 2
cD = (exp(Lam2(s1)) - 1) / s1
def Lam(t): return t / (1 - t) ** 2 + 4 * t ** 3 / (1 - t ** 3) ** 2 + 2 * t ** 6 / (1 - t ** 6) ** 2
cE2 = (exp(Lam(r2)) - 1) / r2
print("Part C constants: |e3| <= %s j (gcd 1), %s j (gcd 3);  c_Delta = %s;  c_E3(r2) = %s;  class-2 bound = %s" % (
    nstr(C1, 6), nstr(C3, 6), nstr(cD, 6), nstr(cE2, 6), nstr(exp(pi * ys0 / 12) * (mpf("1.02") * r2 + cD * s1) + mpf("2.85"), 6)))
random.seed(5)
pts = [mpc(random.uniform(-0.5, 0.5), random.choice([0.004, 0.008, 0.015, 0.03, 0.06])) for _ in range(220)]
for x0 in (0, 0.5, 0.25, 0.75, 1/6, 5/6, 1/3, 2/3, 1/8, 3/8, 1/10, 3/10, 1/12, 5/12, 1/5, 1/14):
    for y in (0.004, 0.01, 0.03):
        for dx in (0, 0.3 * y, -0.7 * y, 2.5 * y):
            pts.append(mpc(x0 + dx, y))
w = {}; cnt = {}
def rec(k, v): w[k] = max(w.get(k, 0), v)
for tau in pts:
    ts, (a, b, c, d) = reduce(tau)
    j = abs(c * tau + d) ** mpf(-0.5); ys = ts.imag
    hv = h(tau); g = gcd(c, 6)
    cnt[g] = cnt.get(g, 0) + 1
    if g == 1:
        rec("gcd 1: |e3|/(C1 j)", abs(e3(tau)) / (C1 * j)); rec("gcd 1: |h|/(26 j)", abs(hv) / (26 * j))
    elif g == 3:
        rec("gcd 3: |e3|/(C3 j)", abs(e3(tau)) / (C3 * j)); rec("gcd 3: |h|/(26 j)", abs(hv) / (26 * j))
    elif g == 6:
        rec("gcd 6: identity |h(tau)| = j |h(tau*)| (relative)", abs(abs(hv) - j * abs(h(ts))) / abs(hv))
        rec("gcd 6: |h|/(j (4.02 e^(pi y*/12) + 2.85))", abs(hv) / (j * (mpf("4.02") * exp(pi * ys / 12) + mpf("2.85"))))
    else:
        # gamma^{-1} = (d -b; -c a) = gamma6 * U T^m : find m
        found = None
        for m in range(3):
            # gamma6 = gamma^{-1} (U T^m)^{-1};  (U T^m)^{-1} = (2m+1, -m; -2, 1)
            c6 = -c * (2 * m + 1) + a * (-2)
            if c6 % 6 == 0: found = m
        wv = ts + found
        rec("gcd 2: identity |h(tau)| = j |kappa(tau*+m)| (relative)", abs(abs(hv) - j * abs(kap(wv))) / (j * abs(kap(wv))))
        rec("gcd 2: |Delta0 - 1| / (c_Delta s)", abs(e(wv / 24) * e(-mpf(1) / 12) * Delta(wv) - 1) / (cD * exp(-2 * pi * ys / 3) + mpf(10) ** (-40)))   # + numerical floor
        rec("gcd 2: |h|/(5 j)", abs(hv) / (5 * j))
print("Part C: points by class", dict(sorted(cnt.items())))
for k, v in w.items():
    print("  %-58s %s" % (k, nstr(v, 6)))
