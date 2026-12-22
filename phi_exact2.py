"""Second, independent exact computation of phi_n (different method from phi_exact.py).
phi(q) = Sum_n q^(n^2) / Prod_{j<=n} (1 + q^(2j)).  Here: n^2 + (even number), and
1/Prod_{j<=n}(1+q^(2j)) = Sum_m c_n(m) q^(2m), where c_n(m) = (number of partitions of m into parts <= n with an
even number of parts) - (same with an odd number).  Recurrence on the largest allowed part, signed:
   c_n(m) = c_{n-1}(m) - c_n(m - n)        (from (1 + q^n) C_n = C_{n-1} in the variable q^2).
phi_exact.py does the division in place on a single array in the variable q; this file keeps a table in the
variable q^2 and builds each row from the previous one, top-down, with its own loop structure."""
import sys
from phi_exact import phi_coeffs

def phi2(N):
    R = [0] * (N + 1)
    M = N // 2
    prev = [0] * (M + 1); prev[0] = 1          # c_0
    R[0] = 1
    n = 1
    while n * n <= N:
        cur = [0] * (M + 1)
        for m in range(M + 1):
            cur[m] = prev[m] - (cur[m - n] if m >= n else 0)
        base = n * n
        m = 0
        while base + 2 * m <= N:
            R[base + 2 * m] += cur[m]
            m += 1
        prev = cur
        n += 1
    return R

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    A = phi2(N); B = phi_coeffs(N)
    print("N =", N, " two programs agree:", A == B)
    print("zeros:", [i for i, v in enumerate(A) if v == 0], " sign violations:", sum(1 for i, v in enumerate(A) if (v < 0 if i % 4 in (0, 1) else v > 0)))
    print("first terms:", A[:16], " (OEIS A053250: 1, 1, 0, -1, 1, 1, -1, -1, 0, 2, 0, -2, 1, 1, -1, -2)")
