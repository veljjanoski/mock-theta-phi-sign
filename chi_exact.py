"""Exact integer coefficients of the third-order mock theta function
chi(q) = Sum_{n>=0} q^(n^2) / Prod_{k=1..n} (1 - q^k + q^(2k))   (OEIS A053252).
Uses 1/(1 - x + x^2) = (1 + x)/(1 + x^3)."""


def chi_coeffs(N):
    P = [0] * (N + 1); P[0] = 1
    R = [0] * (N + 1); R[0] = 1
    n = 1
    while n * n <= N:
        for i in range(N, n - 1, -1):        # P *= (1 + q^n)
            P[i] += P[i - n]
        s = 3 * n
        for i in range(s, N + 1):            # P /= (1 + q^(3n))
            P[i] -= P[i - s]
        for i in range(N - n * n + 1):
            R[i + n * n] += P[i]
        n += 1
    return R


def f_coeffs(N):
    P = [0] * (N + 1); P[0] = 1
    R = [0] * (N + 1); R[0] = 1
    n = 1
    while n * n <= N:
        for _ in range(2):
            for i in range(n, N + 1):
                P[i] -= P[i - n]
        for i in range(N - n * n + 1):
            R[i + n * n] += P[i]
        n += 1
    return R


def E3_coeffs(N):
    """theta_4(0,q^3)^2 / (q;q) = (q^3;q^3)^4 / ((q^6;q^6)^2 (q;q))."""
    P = [0] * (N + 1); P[0] = 1
    for m in range(3, N + 1, 3):
        for _ in range(4):
            for i in range(N, m - 1, -1):
                P[i] -= P[i - m]
    for m in range(6, N + 1, 6):
        for _ in range(2):
            for i in range(m, N + 1):
                P[i] += P[i - m]
    for m in range(1, N + 1):
        for i in range(m, N + 1):
            P[i] += P[i - m]
    return P


if __name__ == "__main__":
    import sys
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    R = chi_coeffs(N)
    print("first terms", R[:32])
    print("OEIS A053252: 1,1,1,0,0,0,1,1,0,0,-1,0,1,1,1,-1,0,0,0,1,0,0,-1,0,1,1,1,0,-1,-1,1,1")
    zeros = [i for i, v in enumerate(R) if v == 0]
    bad = [i for i, v in enumerate(R) if (v < 0 if i % 6 in (0, 1, 2) else v > 0)]
    print("N =", N, " number of zeros:", len(zeros), " largest zero:", zeros[-1], " zeros:", zeros[:80])
    print("violations of the non-strict law:", len(bad), bad[:40])
    M = min(N, 3000)
    f = f_coeffs(M); E = E3_coeffs(M)
    print("Watson: 4 chi = f + 3 theta_4(q^3)^2/(q;q) for n <=", M, ":", all(4 * R[n] == f[n] + 3 * E[n] for n in range(M + 1)))
