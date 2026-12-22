"""Functions shared by the chi(q) checks (mpmath)."""
from mpmath import mp, mpf, mpc, pi, sqrt, exp, qp
import mock_theta as L

def setdps(n):
    mp.dps = n; L.mp.dps = n
def e(x): return exp(2j * pi * x)
def eta(t): return e(t / 24) * qp(e(t))
def e3(t): return eta(3 * t) ** 4 / (eta(6 * t) ** 2 * eta(t))
def _series(q, den):
    s = mpc(1); P = mpc(1); n = 1; eps = mpf(10) ** (-(mp.dps - 4))
    while True:
        P *= den(q, n)
        t = q ** (n * n) / P; s += t
        if abs(t) < eps: return s
        n += 1
def f(q): return _series(q, lambda q, n: (1 + q ** n) ** 2)
def chi(q): return _series(q, lambda q, n: 1 - q ** n + q ** (2 * n))
def E3(q): return qp(q ** 3) ** 4 / (qp(q ** 6) ** 2 * qp(q))
def D(t): return 2 * L.V(6, 1, t) - 2 * L.V(6, 5, t)
def ft(t): return e(-t / 24) * f(e(t)) + D(t)
def h(t): return ft(t) + 3 * e3(t)
