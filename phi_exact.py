"""Exact integer coefficients of the third-order mock theta function
phi(q) = Sum_{n>=0} q^(n^2) / ((1+q^2)(1+q^4)...(1+q^(2n)))  (OEIS A053250)."""


def phi_coeffs(N):
    P = [0] * (N + 1); P[0] = 1
    R = [0] * (N + 1); R[0] = 1
    n = 1
    while n * n <= N:
        s = 2 * n
        for i in range(s, N + 1):      # P /= (1 + q^s)
            P[i] -= P[i - s]
        sh = n * n
        for i in range(N - sh + 1):
            R[i + sh] += P[i]
        n += 1
    return R


if __name__ == "__main__":
    R = phi_coeffs(100000)
    zeros = [i for i, v in enumerate(R) if v == 0]
    bad = [i for i, v in enumerate(R) if (v < 0 if i % 4 in (0, 1) else v > 0)]
    print("first terms", R[:20]); print("zeros", zeros, "violations", len(bad))
