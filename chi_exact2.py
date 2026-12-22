"""Second, independent exact computation of chi_n (different method from chi_exact.py).
chi(q) = Sum_n q^(n^2) / Prod_{k<=n} (1 - q^k + q^(2k)).
Here: 1 - x + x^2 = Phi_6(x), so 1/(1 - x + x^2) = Sum_{i>=0} u_i x^i with the 6-periodic sequence
u = 1, 1, 0, -1, -1, 0, ...  Each factor is applied as a direct convolution with this sequence (no division, no
(1+x)/(1+x^3) trick), row by row into a fresh array."""
import sys
from chi_exact import chi_coeffs
U = (1, 1, 0, -1, -1, 0)

def chi2(N):
    R = [0] * (N + 1); R[0] = 1
    prev = [0] * (N + 1); prev[0] = 1
    n = 1
    while n * n <= N:
        M = N - n * n                      # only degrees <= M matter from here on (later rows need even less)
        cur = [0] * (M + 1)
        # cur[m] = Sum_i u_i prev[m - i n]  computed via the recurrence of 1/(1 - x + x^2):  c_m = p_m + c_{m-n} - c_{m-2n}
        for m in range(M + 1):
            v = prev[m]
            if m >= n: v += cur[m - n]
            if m >= 2 * n: v -= cur[m - 2 * n]
            cur[m] = v
        for m in range(M + 1):
            R[n * n + m] += cur[m]
        prev = cur
        n += 1
    return R

def chi3(N):
    """Third way, tiny range: literal convolution with the periodic sequence u."""
    R = [0] * (N + 1); R[0] = 1
    P = [0] * (N + 1); P[0] = 1
    n = 1
    while n * n <= N:
        Q = [0] * (N + 1)
        for m in range(N + 1):
            if P[m]:
                i = 0
                while m + i * n <= N:
                    Q[m + i * n] += U[i % 6] * P[m]; i += 1
        P = Q
        for m in range(N - n * n + 1): R[n * n + m] += P[m]
        n += 1
    return R

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    A = chi2(N); B = chi_coeffs(N)
    print("N =", N, " chi_exact2 agrees with chi_exact:", A == B)
    C = chi3(1500)
    print("literal convolution agrees for n <= 1500:", C == B[:1501])
    print("zeros:", [i for i, v in enumerate(A) if v == 0])
    print("sign violations:", sum(1 for i, v in enumerate(A) if v != 0 and ((v < 0) if i % 6 in (0, 1, 2) else (v > 0))))
