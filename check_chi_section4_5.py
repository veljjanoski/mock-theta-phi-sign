"""Tests for PROOF_CHI.md sections 3.3, 4 and 5.
(M) Proposition 3.3 (minor arcs): for 0 < y <= 0.035 and |x -+ 1/6| > y (mod 1):
    |4 chi(e(x+iy))| <= y^(-1/2) (1.39 e^(pi/(864 y)) + 27.2) + 8.
(T) Theorem 2: |chi_n - Main(n)| <= Err(n) for all n >= 1;  (S) Err < |Main| for n >= 7091;  (X) exact signs and zeros."""
import random
from mpmath import mp, mpf, mpc, pi, sqrt, exp, cosh, cos, nstr
from chi_lib import *
from chi_exact import chi_coeffs
setdps(30)

def Main(n):
    X = pi * sqrt(24 * n - 1) / 36
    return 2 * pi / 3 * cos(pi * n / 3 - 5 * pi / 18) * (24 * n - 1) ** mpf(-0.25) * sqrt(2 / (pi * X)) * cosh(X)
def Err(n):
    X = pi * sqrt(24 * n - 1) / 36; b = pi ** 2 / (108 * X)
    return (mpf("5.96") * sqrt(b) * exp(3 * X / 4) / X + 25 / pi * sqrt(b) * exp(X / 2 + b / 24)
            + (sqrt(2 * pi / b) * (mpf("1.39") * exp(X / 4) + mpf("27.2")) + 8) * exp(X / 2 + b / 24)) / 4

if __name__ == "__main__":
    # (M)
    random.seed(3)
    pts = []
    for y in (0.035, 0.02, 0.01, 0.005, 0.003):
        for _ in range(40): pts.append((random.uniform(-0.5, 0.5), y))
        for x0 in (1/6, -1/6, 0.5, 0, 1/4, 1/3, 1/12, 5/12, 1/18, 1/8):
            for dx in (1.02 * y, -1.02 * y, 2 * y, -3 * y, 0.5 * y): pts.append((x0 + dx, y))
    worst = 0; used = 0; at = None
    for x, y in pts:
        dm = min(abs(((x - s + 0.5) % 1) - 0.5) for s in (1/6, -1/6))
        if dm <= y: continue
        used += 1
        t = mpc(x, y)
        val = abs(4 * chi(e(t))) / (y ** -0.5 * (mpf("1.39") * exp(pi / (864 * y)) + mpf("27.2")) + 8)
        if val > worst: worst = val; at = (round(x, 5), y)
    print("(M) minor-arc points:", used, " worst ratio:", nstr(worst, 5), "at", at)
    # (T), (S), (X)
    N = 100000
    R = chi_coeffs(N)
    wT = (0, 0); bad = []; first_ok = None; run = 0
    for n in range(1, N + 1):
        M = Main(n); E = Err(n)
        v = abs(R[n] - M) / E
        if v > wT[0]: wT = (v, n)
        if E < abs(M):
            run += 1
            if run == 12 and first_ok is None: first_ok = n - 11
        else:
            run = 0; first_ok = None
            if n >= 7091: bad.append(n)
    print("(T) max over 1 <= n <= %d of |chi_n - Main| / Err = %s at n = %d" % (N, nstr(wT[0], 5), wT[1]))
    print("(S) violations of Err < |Main| in [7091, %d]: %d   Err/|Main| at 7091..7096: %s" % (N, len(bad), [nstr(Err(n) / abs(Main(n)), 4) for n in range(7091, 7097)]))
    print("    Err < |Main| holds permanently (up to N) from n =", first_ok)
    X = pi * sqrt(mpf(24 * 7091 - 1)) / 36; X0 = pi * sqrt(mpf(24 * 7090 - 1)) / 36
    print("    X(7091) = %s, X(7090) = %s;  e^9/36^1.5 = %s" % (nstr(X, 10), nstr(X0, 10), nstr(exp(9) / mpf(36) ** 1.5, 8)))
    zeros = [i for i, v in enumerate(R) if v == 0]
    viol = [i for i, v in enumerate(R) if v != 0 and ((v < 0) if i % 6 in (0, 1, 2) else (v > 0))]
    print("(X) zeros:", zeros, " sign violations:", len(viol), " (n <= %d)" % N)
