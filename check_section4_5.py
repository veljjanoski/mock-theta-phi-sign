"""Tests (numerical + exact) for PROOF.md sections 4 and 5. In this file x is the X of PROOF.md and J is its P.
a = pi^2/96, N = n - 1/24, x = pi sqrt(24n-1)/24 = 2 sqrt(aN), beta = sqrt(a/N) = pi^2/(48 x).
(L)  Lemma 4:  | J/beta^(1/2) - sqrt(2/(pi x)) cosh x | <= (16/(7 pi)) e^(3x/4)/x,
     J = (1/(2 pi i)) Int_{beta-i beta}^{beta+i beta} z^(-1/2) exp(a/z + N z) dz.
(T)  Theorem 2:  | phi_n - Main(n) | <= Err(n) for all n >= 1, where
     Main(n) = sqrt(2 pi) cos(pi n/2 - 3 pi/8) beta^(1/2) sqrt(2/(pi x)) cosh x,
     Err(n)  = (1/2) [ 3.65 beta^(1/2) e^(3x/4)/x + (40/pi) beta^(1/2) e^(x/2+beta/24)
                       + ( sqrt(2 pi/beta) (0.85 e^(x/4) + 5.2) + 8 ) e^(x/2+beta/24) ].
(S)  Err(n) < |Main(n)| for all n >= 2491 (checked here for 2491 <= n <= 100000; proved for all n in the text).
(X)  Exact: sign law and zeros for all n <= 100000.
"""
from mpmath import mp, mpf, mpc, pi, sqrt, exp, cosh, cos, quad, nstr
from phi_exact import phi_coeffs
mp.dps = 30
a = pi ** 2 / 96


def par(n):
    N = mpf(n) - mpf(1) / 24
    x = 2 * sqrt(a * N); beta = sqrt(a / N)
    return N, x, beta


def Main(n):
    N, x, beta = par(n)
    return sqrt(2 * pi) * cos(pi * n / 2 - 3 * pi / 8) * sqrt(beta) * sqrt(2 / (pi * x)) * cosh(x)


def Err(n):
    N, x, beta = par(n)
    g = exp(x / 2 + beta / 24)
    return (mpf("3.65") * sqrt(beta) * exp(3 * x / 4) / x + 40 / pi * sqrt(beta) * g
            + (sqrt(2 * pi / beta) * (mpf("0.85") * exp(x / 4) + mpf("5.2")) + 8) * g) / 2


if __name__ == "__main__":
    worst = 0
    for n in (1, 2, 5, 20, 100, 1000, 2491, 20000):
        N, x, beta = par(n)
        J = quad(lambda u: (beta * mpc(1, u)) ** -0.5 * exp(a / (beta * mpc(1, u)) + N * beta * mpc(1, u)) * beta, [-1, -0.5, 0, 0.5, 1]) / (2 * pi)
        lhs = abs(J / sqrt(beta) - sqrt(2 / (pi * x)) * cosh(x)); rhs = 16 / (7 * pi) * exp(3 * x / 4) / x
        worst = max(worst, lhs / rhs)
        print("(L) n=%-6d x=%-8s |J/sqrt(beta) - I_(-1/2)(x)| / bound = %s   (imag part of J: %s)" % (n, nstr(x, 5), nstr(lhs / rhs, 4), nstr(abs(J.imag), 2)))
    R = phi_coeffs(100000)
    wT = max((abs(R[n] - Main(n)) / Err(n), n) for n in range(1, 100001))
    print("(T) max over 1 <= n <= 100000 of |phi_n - Main| / Err =", nstr(wT[0], 5), "at n =", wT[1])
    first_ok = next(n for n in range(1, 100001) if all(Err(m) < abs(Main(m)) for m in range(n, n + 8)))
    bad = [n for n in range(2491, 100001) if not Err(n) < abs(Main(n))]
    print("(S) violations of Err < |Main| in [2491, 100000]:", len(bad), "  Err/|Main| at 2491..2494:", [nstr(Err(n) / abs(Main(n)), 4) for n in range(2491, 2495)])
    print("    smallest n from which Err < |Main| holds for 8 consecutive n:", first_ok)
    zeros = [i for i, v in enumerate(R) if v == 0]
    viol = [i for i, v in enumerate(R) if (v < 0 if i % 4 in (0, 1) else v > 0)]
    print("(X) zeros:", zeros, " sign violations:", len(viol), " (n <= 100000)")
