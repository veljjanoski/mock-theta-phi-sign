"""Tests (numerical) for PROOF.md section 2: the two exact identities at q = -i e^(-z) and every inequality of PROOF.md section 2.
Sector: 0 < |z| <= 1, |arg z| <= pi/4.   tau = -1/4 + i z/(2 pi),  tau' = 1/4 + i pi/(8 z),  Q = e(tau') = i exp(-pi^2/(4 z))."""
from mpmath import mp, mpf, mpc, pi, sqrt, exp, nstr, qp, cos, sin
from mock_theta import f, V, e
mp.dps = 30


def E(q):
    return qp(q) ** 3 / qp(q * q) ** 2


K = sqrt(pi / 2) * exp(3j * pi / 8)
r0 = exp(-pi ** 2 / (4 * sqrt(2)))
cf = 1 / ((1 - r0) * (1 - r0 - r0 ** 2) ** 2)
Lc = 3 / (1 - r0) ** 2 + 2 * r0 / (1 - r0 ** 2) ** 2
cE = (exp(Lc * r0) - 1) / r0
print("r0=%s  c_f=%s  c_E=%s" % (nstr(r0, 6), nstr(cf, 6), nstr(cE, 6)))


def Bnd(y):  # bound for |2 V_{6,1} - 2 V_{6,5}| at height y
    return 2 * sum(exp(-pi * b * b * y / 12) for b in (1, 5, 7, 11)) + 2 / sqrt(3) / sqrt(y)


worst = {"idE": 0, "idf": 0, "fQ": 0, "EQ": 0, "V'": 0, "V": 0, "total/|z|^-1/2": 0, "T1": 0, "T2": 0, "T3": 0}
pts = []
for r in ("1", "0.7", "0.4", "0.2", "0.1", "0.05", "0.02"):
    for k in range(-8, 9):
        pts.append(mpf(r) * exp(1j * pi / 4 * mpf(k) / 8))
for z in pts:
    q = -1j * exp(-z); tau = mpc(-0.25) + 1j * z / (2 * pi); taup = mpc(0.25) + 1j * pi / (8 * z)
    Q = 1j * exp(-pi ** 2 / (4 * z)); R = (1 / z).real
    model = z ** -0.5 * exp(pi ** 2 / (96 * z) - z / 24)
    # identity (E):  E(q) = K model E(Q)
    worst["idE"] = max(worst["idE"], abs(E(q) - K * model * E(Q)) / abs(E(q)))
    # identity (f):  f(q) = K model f(Q) + K z^(-1/2) e^(-z/24) e(1/96) D(tau') - e(-1/96) e^(-z/24) D(tau)
    D = lambda t: 2 * V(6, 1, t) - 2 * V(6, 5, t)
    A2 = K * z ** -0.5 * exp(-z / 24) * e(mpf(1) / 96) * D(taup)
    A3 = e(-mpf(1) / 96) * exp(-z / 24) * D(tau)
    worst["idf"] = max(worst["idf"], abs(f(q) - (K * model * f(Q) + A2 - A3)) / abs(f(q)))
    x = abs(Q)
    assert x <= r0 * (1 + mpf(10) ** -20)
    worst["fQ"] = max(worst["fQ"], abs(f(Q) - 1) / (cf * x))
    worst["EQ"] = max(worst["EQ"], abs(E(Q) - 1) / (cE * x))
    worst["V'"] = max(worst["V'"], abs(D(taup)) / Bnd(taup.imag))
    worst["V"] = max(worst["V"], abs(D(tau)) / Bnd(tau.imag))
    s = abs(z) ** 0.5
    T1 = abs(K * model * (f(Q) - 1 + E(Q) - 1)) * s
    worst["T1"] = max(worst["T1"], T1 / mpf("2.3")); worst["T2"] = max(worst["T2"], abs(A2) * s / mpf("5.6")); worst["T3"] = max(worst["T3"], abs(A3) * s / mpf("11.5"))
    Fq = f(q) + E(q)
    worst["total/|z|^-1/2"] = max(worst["total/|z|^-1/2"], abs(Fq - 2 * K * model) * s)
for k, v in worst.items():
    print("%-16s %s" % (k, nstr(v, 6)))
print("identities hold if idE, idf ~ 1e-28; each bound holds if its ratio is <= 1; total must be <= 20")
