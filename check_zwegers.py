# Appendix A of PROOF.md: Zwegers' Theorem 3.6 (as printed in arXiv:2510.21157, Thm 1.3) versus the vector g of 1.2.
# G(tau) = 2 i sqrt3 Int_{-conj tau}^{i oo} (g1, g0, -g2)(z) / sqrt(-i(z+tau)) dz, integrated NUMERICALLY term by term
# (no closed form used), compared with the erfc sums V_{6,a}.
from mpmath import mp, mpf, mpc, exp, pi, sqrt, erfc, quad, inf, sign
mp.dps = 30
def e(x): return exp(2j*pi*x)
def V(N, a, tau, M=60):
    y = tau.imag; s = mpc(0)
    for k in range(-M, M+1):
        m = a + 2*N*k
        if m == 0: continue
        s -= sign(m)*e(-m*m*tau/(4*N))*erfc(abs(m)*sqrt(pi*y/N))
    return s
def period(coef, tau, M=14):
    # coef(n) -> (c, r): term c*exp(3 pi i r^2 z); integral along z = -conj(tau) + i t
    tot = mpc(0)
    for n in range(-M, M+1):
        c, r = coef(n)
        f = lambda t: c*exp(3j*pi*r*r*(-tau.conjugate()+1j*t))/sqrt(-1j*((-tau.conjugate()+1j*t)+tau))*1j
        tot += quad(f, [0, 1, 10, inf])
    return 2j*sqrt(3)*tot
g0 = lambda n: ((-1)**n*(n+mpf(1)/3), n+mpf(1)/3)
g1 = lambda n: (-(n+mpf(1)/6), n+mpf(1)/6)
g2 = lambda n: ((n+mpf(1)/3), n+mpf(1)/3)
worst = 0
for tau in [mpc('0.13','0.71'), mpc('-0.37','0.45'), mpc('0.5','1.2'), mpc('0.25','0.30')]:
    G1 = period(g1, tau); G2 = period(g0, tau); G3 = -period(g2, tau)
    d1 = abs(G1 - (-2*V(6,1,tau) + 2*V(6,5,tau)))
    d2 = abs(G2 - ( 2*V(6,2,tau) + 2*V(6,4,tau)))
    d3 = abs(G3 - (-2*V(6,2,tau) + 2*V(6,4,tau)))
    # third component of PROOF.md: zeta3^-1 * ( -2V62 - 2V64 )(tau+1) must equal -G3
    z3 = e(mpf(1)/3)
    d4 = abs((-2*V(6,2,tau+1) - 2*V(6,4,tau+1))/z3 - (-G3))
    # wrong variant printed in 2509.02777 (2.12): -(2V62 - 2V64)
    w = abs(G2 - (2*V(6,2,tau) - 2*V(6,4,tau)))
    print(tau, mp.nstr(d1,3), mp.nstr(d2,3), mp.nstr(d3,3), mp.nstr(d4,3), ' printed-variant defect', mp.nstr(w,3))
    worst = max(worst, d1, d2, d3, d4)
print('worst', mp.nstr(worst,3))
