"""Tests for PROOF_CHI.md section 2 (numerical): every identity and inequality of the major-arc estimate.
Sector S6: 0 < |z| <= 0.31, |arg z| <= pi/4.  tau = -1/6 + i z/(2 pi), tau' = 1/6 + i pi/(18 z), Q = e(tau')."""
from mpmath import mp, mpf, mpc, pi, sqrt, exp, nstr, cos, sin
from chi_lib import *
setdps(30)
z0 = mpf("0.31")
Rmin = 1 / (sqrt(2) * z0)
r6 = exp(-pi ** 2 * Rmin / 9)
cf = 1 / ((1 - r6) * (1 - r6 - r6 ** 2) ** 2)
def Lam(t): return t / (1 - t) ** 2 + 4 * t ** 3 / (1 - t ** 3) ** 2 + 2 * t ** 6 / (1 - t ** 6) ** 2
cE = (exp(Lam(r6)) - 1) / r6
print("Rmin=%s r6=%s c_f=%s Lambda(r6)=%s c_E3=%s" % (nstr(Rmin, 6), nstr(r6, 6), nstr(cf, 6), nstr(Lam(r6), 6), nstr(cE, 6)))
print("sqrt(2)*beta(1) =", nstr(sqrt(2) * pi / (3 * sqrt(23)), 8), " (must be <= 0.31)")
K6 = sqrt(pi / 3) * e(-mpf(5) / 36)
def Bd(y): return 2 * sum(exp(-pi * b * b * y / 12) for b in (1, 5, 7, 11)) + 2 / sqrt(3) / sqrt(y)
w = {}
def rec(k, v): w[k] = max(w.get(k, 0), v)
for rr in ("0.31", "0.25", "0.15", "0.08", "0.04", "0.02", "0.01"):
    for k in range(-8, 9):
        th = pi / 4 * k / 8
        z = mpf(rr) * mpc(cos(th), sin(th)); az = abs(z)
        t = -mpf(1) / 6 + 1j * z / (2 * pi); tp = mpf(1) / 6 + 1j * pi / (18 * z)
        q = e(t); Q = e(tp)
        mu = z ** mpf(-0.5) * exp(pi ** 2 / (216 * z) - z / 24)
        fQ = f(Q); EQ = E3(Q); F = 4 * chi(q)
        T1 = K6 * mu * ((fQ - 1) + 3 * (EQ - 1))
        T2 = K6 * e(mpf(1) / 144) * z ** mpf(-0.5) * exp(-z / 24) * D(tp)
        T3 = e(-mpf(1) / 144) * exp(-z / 24) * D(t)
        rec("identity (relative)", abs(F - 4 * K6 * mu - (T1 + T2 - T3)) / abs(F))
        rec("|Q| / r6", abs(Q) / r6)
        rec("(B1) |f(Q)-1| / (c_f |Q|)", abs(fQ - 1) / (cf * abs(Q)))
        rec("(B2') |E3(Q)-1| / (c_E3 |Q|)", abs(EQ - 1) / (cE * abs(Q)))
        rec("|D(tau')| / B(Im tau')", abs(D(tp)) / Bd(tp.imag))
        rec("|D(tau)| / B(Im tau)", abs(D(t)) / Bd(t.imag))
        rec("T1 / (0.48 |z|^-1/2)", abs(T1) * sqrt(az) / mpf("0.48"))
        rec("T2 / (3.9 |z|^-1/2)", abs(T2) * sqrt(az) / mpf("3.9"))
        rec("T3 / (7.9 |z|^-1/2)", abs(T3) * sqrt(az) / mpf("7.9"))
        rec("true |4chi - 4 K6 mu6| |z|^(1/2)  (bound 12.5)", abs(F - 4 * K6 * mu) * sqrt(az))
        # conjugate arc
        qc = e(mpf(1) / 6) * exp(-z)
        rec("conjugate arc (relative)", abs(4 * chi(qc) - (4 * chi(e(-mpf(1) / 6) * exp(-z.conjugate()))).conjugate()) / abs(F))
for k, v in w.items():
    print("%-52s %s" % (k, nstr(v, 6)))
