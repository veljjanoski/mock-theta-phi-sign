"""Check Watson's identities coefficientwise (exact integers):
   2 phi(-q) - f(q) = E(q),   E(q) = (q;q)^3 / (q^2;q^2)^2 = theta_4(0,q) / (-q;q)_inf."""
from phi_exact import phi_coeffs
N = 3000


def f_coeffs(N):  # f(q) = Sum q^(n^2) / ((1+q)...(1+q^n))^2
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


def E_coeffs(N):
    P = [0] * (N + 1); P[0] = 1
    for m in range(1, N + 1):            # * (1-q^m)^3
        for _ in range(3):
            for i in range(N, m - 1, -1):
                P[i] -= P[i - m]
    for m in range(2, N + 1, 2):         # / (1-q^m)^2
        for _ in range(2):
            for i in range(m, N + 1):
                P[i] += P[i - m]
    return P


phi = phi_coeffs(N); f = f_coeffs(N); E = E_coeffs(N)
ok = all(2 * (-1) ** n * phi[n] - f[n] == E[n] for n in range(N + 1))
print("f:", f[:12]); print("E:", E[:12])
print("2 phi(-q) - f(q) == (q;q)^3/(q^2;q^2)^2 for n <=", N, ":", ok)
