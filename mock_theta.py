"""Functions used by all checks, and a numerical test (not a proof) of the transformation law (1.3) of PROOF.md.

 V_{N,a}(tau) = (i/sqrt(2N)) Int_{-conj(tau)}^{i oo} theta_{N,a}(u) (-i(tau+u))^(-1/2) du,
 theta_{N,a}(u) = Sum_{m = a mod 2N} m e(m^2 u/(4N)).
Integrating term by term along u = -x + it gives the closed form used here:
 V_{N,a}(tau) = - Sum_{m = a mod 2N} sgn(m) q^(-m^2/(4N)) erfc(|m| sqrt(pi y/N)),   q^s := e(s tau).

 f~(tau) = q^(-1/24) f(q) + 2 V_{6,1}(tau) - 2 V_{6,5}(tau)
 w~(tau) = 2 q^(2/3) omega(q) - 2 V_{6,2}(2 tau) - 2 V_{6,4}(2 tau)
   (Sign of the last term: arXiv:2509.02777 (2.12) and arXiv:2606.31606 Lemma 4.1 print +2 V_{6,4}; with that sign
    the S-law fails by 0.02 to 0.2,
    with -2 V_{6,4} it holds to 1e-30. See check_law_variants.py and PROOF.md, Appendix A.)
 g = (f~(tau), w~(tau/2), zeta_3^(-1) w~((tau+1)/2))
Claim: g(tau+1) = M_T g(tau),  g(-1/tau) = sqrt(-i tau) M_S g(tau).
"""
from mpmath import mp, mpf, mpc, pi, sqrt, exp, erfc, nstr, matrix
mp.dps = 30


def e(x):
    return exp(2j * pi * x)


def f(q):
    s = mpc(1); P = mpc(1); n = 1
    while True:
        P *= (1 + q ** n) ** 2
        t = q ** (n * n) / P
        s += t
        if abs(t) < mpf(10) ** (-28):
            return s
        n += 1


def omega(q):
    s = mpc(0); P = mpc(1); n = 0
    while True:
        P *= (1 - q ** (2 * n + 1)) ** 2
        t = q ** (2 * n * (n + 1)) / P
        s += t
        if abs(t) < mpf(10) ** (-28):
            return s
        n += 1


def V(N, a, tau):
    y = tau.imag; s = mpc(0)
    for k in range(-40, 41):
        m = a + 2 * N * k
        if m == 0:
            continue
        t = erfc(abs(m) * sqrt(pi * y / N))
        if t == 0:
            continue
        s += (1 if m > 0 else -1) * e(-mpf(m * m) / (4 * N) * tau) * t
    return -s


def ft(tau):
    return e(-tau / 24) * f(e(tau)) + 2 * V(6, 1, tau) - 2 * V(6, 5, tau)


def wt(tau):
    return 2 * e(2 * tau / 3) * omega(e(tau)) - 2 * V(6, 2, 2 * tau) - 2 * V(6, 4, 2 * tau)


z3 = e(mpf(1) / 3); z24 = e(mpf(1) / 24)


def g(tau):
    return matrix([ft(tau), wt(tau / 2), wt((tau + 1) / 2) / z3])


MT = matrix([[1 / z24, 0, 0], [0, 0, z3], [0, z3, 0]])
MS = matrix([[0, 1, 0], [1, 0, 0], [0, 0, -1]])

if __name__ == "__main__":
    for tau in (mpc("0.13", "0.9"), mpc("-0.37", "0.6"), mpc("0.21", "1.4"), mpc("0.45", "0.35")):
        dT = g(tau + 1) - MT * g(tau)
        dS = g(-1 / tau) - sqrt(-1j * tau) * (MS * g(tau))
        print("tau=%s  |T-law defect|=%s  |S-law defect|=%s  |g|=%s" % (
            nstr(tau, 3), nstr(max(abs(x) for x in dT), 3), nstr(max(abs(x) for x in dS), 3),
            nstr(max(abs(x) for x in g(tau)), 3)))
