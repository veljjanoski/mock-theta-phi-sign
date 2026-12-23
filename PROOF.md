# The signs of the coefficients of Ramanujan's third-order mock theta function phi(q)

Daniel Veljjanoski. Version of 2026-12-23. Claude (Anthropic) was used as assistant.

## 0. Result

Let

    phi(q) = Sum_{n>=0} q^(n^2) / (-q^2; q^2)_n = Sum_{n>=0} phi_n q^n          (OEIS A053250).

**Theorem 1 (sign law).** For every n >= 0: phi_n > 0 if n = 0 or 1 (mod 4), and phi_n < 0 if n = 2 or 3
(mod 4), with exactly four exceptions: phi_n = 0 for n = 2, 8, 10, 26.

**Theorem 2 (asymptotic formula with explicit error).** For n >= 1 put

    X = pi sqrt(24n-1)/24,    beta = pi^2/(48 X),    kappa_n = cos(pi n/2 - 3 pi/8)/2,
    Main(n) = 2 pi kappa_n (24n-1)^(-1/4) I_{-1/2}(X) = 2 pi kappa_n (24n-1)^(-1/4) sqrt(2/(pi X)) cosh X,
    Err(n)  = (1/2) [ 3.65 beta^(1/2) e^(3X/4)/X + (40/pi) beta^(1/2) e^(X/2 + beta/24)
                      + ( sqrt(2 pi/beta) (0.85 e^(X/4) + 5.2) + 8 ) e^(X/2 + beta/24) ].

Then |phi_n - Main(n)| <= Err(n) for every n >= 1, and Err(n) < |Main(n)| for every n >= 2491.

kappa_n equals sin(pi/8)/2, cos(pi/8)/2, -sin(pi/8)/2, -cos(pi/8)/2 for n = 0, 1, 2, 3 (mod 4). So Theorem 2
gives the sign law for n >= 2491, and the finitely many n <= 2490 are checked by exact computation.

**Prior work.** Theorem 1 is not new. The coefficient phi_n equals N(0,4,n) - N(2,4,n), where N(r,m,n) is the number
of partitions of n with rank congruent to r modulo m, and Theorem 1 is Theorem 2 of Andrews and Lewis [AL], who
prove it by an elementary argument. We learned of [AL] only after this text was written. The sign law was
stated again as a conjecture by M. Ghosh Dastidar [GD, section 8]. What this text adds is a second, analytic
proof, and Theorem 2 above. An exact formula of Rademacher
type for phi_n is in Andersen and Anderson [AA, Theorem 1.1]; its series converges only conditionally, and we
do not use it. Our proof is a direct circle-method argument with every constant explicit.

**Idea.** Watson's identity writes 2 phi(-q) as f(q) + E(q), where f is the third-order mock theta function
and E is an eta quotient. Zwegers' completion makes f modular. The dominant singularities of f + E are at
q = -i and q = +i, where both parts have the same leading term (they add). At q = -1 the two parts have
opposite leading terms and cancel exactly; this is why phi_n is far smaller than the coefficients of f. At
every other cusp the growth is at most half the exponent of the main term.

## 1. Set-up

Notation: e(t) = exp(2 pi i t), zeta_m = e(1/m), tau = x + i y in the upper half-plane, q = e(tau).
All square roots are principal. S tau = -1/tau, T tau = tau + 1.

### 1.1 Watson's identity

    f(q) = Sum_{n>=0} q^(n^2)/(-q;q)_n^2,      E(q) = (q;q)_oo^3 / (q^2;q^2)_oo^2,      F := f + E.

Watson [W]:   2 phi(-q) = f(q) + E(q).   Hence

    phi_n = (-1)^n F_n / 2.                                                              (1.1)

(In the literature the right side appears as f(q) + theta_4(0,q) Prod_{r>=1} (1+q^r)^(-1); this product equals
E(q).) Also q^(-1/24) E(q) = e1(tau) := eta(tau)^3 / eta(2 tau)^2.

### 1.2 The completed vector

For a mod 12 let

    V_a(tau) = - Sum_{m = a (mod 12)} sgn(m) q^(-m^2/24) erfc( |m| sqrt(pi y/6) ).      (1.2)

Put

    D(tau) = 2 V_1(tau) - 2 V_5(tau),       W(tau) = 2 V_2(tau) + 2 V_4(tau),
    f~(tau) = q^(-1/24) f(q) + D(tau),
    w~(tau) = 2 q^(2/3) omega(q) - W(2 tau),       omega(q) = Sum_{n>=0} q^(2n(n+1)) / (q;q^2)_{n+1}^2,
    g(tau)  = ( f~(tau),  w~(tau/2),  zeta_3^(-1) w~((tau+1)/2) )^T.

**Theorem Z (Zwegers [Z, Theorem 3.6]).**

    g(tau+1) = M_T g(tau),        g(-1/tau) = sqrt(-i tau) M_S g(tau),                   (1.3)
    M_T = [[zeta_24^(-1), 0, 0], [0, 0, zeta_3], [0, zeta_3, 0]],     M_S = [[0, 1, 0], [1, 0, 0], [0, 0, -1]].

Appendix A shows that g is exactly Zwegers' vector H, so (1.3) is his theorem. A second proof of the same
theorem, not using Watson's transformation formulas, is in Garvan and Mukhopadhyay [GM].

### 1.3 Two elementary tools

**Eta.** From eta(t+1) = e(1/24) eta(t) and eta(-1/t) = sqrt(-i t) eta(t): for every integer m >= 1 and Im t > 0,

    eta( t/(m t + 1) ) = e(-m/24) (m t + 1)^(1/2) eta(t).                                 (1.4)

Proof. t/(mt+1) = S T^(-m) S t. With v = -1/t - m: eta(S v) = sqrt(-i v) eta(v), eta(v) = e(-m/24) eta(-1/t)
= e(-m/24) sqrt(-i t) eta(t), and (-i v)(-i t) = m t + 1. Both -i v and -i t have positive real part, so the
product of their principal roots is the principal root of m t + 1.

**The same for g.** By the same argument and (1.3), for every integer m >= 1 and Im t > 0,

    g( t/(m t + 1) ) = (m t + 1)^(1/2) M_S M_T^(-m) M_S g(t).                             (1.5)

For even m the matrix M_T^(-m) is diagonal: M_T^(-2) = diag(zeta_12, zeta_3, zeta_3), so
M_S M_T^(-2) M_S = diag(zeta_3, zeta_12, zeta_3) and M_S M_T^(-4) M_S = diag(zeta_3^(-1), zeta_6, zeta_3^(-1)).
First components:

    f~( t/(2t+1) ) = e(1/3)  (2t+1)^(1/2) f~(t),       f~( t/(4t+1) ) = e(-1/3) (4t+1)^(1/2) f~(t).     (1.6)

From (1.4), with 2 t/(2t+1) = (2t)/((2t)+1) and 2 t/(4t+1) = (2t)/(2(2t)+1):

    e1( t/(2t+1) ) = e(-1/6) (2t+1)^(1/2) e1(t),       e1( t/(4t+1) ) = e(-1/3) (4t+1)^(1/2) e1(t).     (1.7)

So under t -> t/(4t+1) the functions f~ and e1 have the SAME multiplier, and under t -> t/(2t+1) their
multipliers differ by the factor e(1/2) = -1. These two facts carry the whole proof.

### 1.4 Three bounds

Let 0 < r < 1/4.

(B1) If |Q| <= r then |f(Q) - 1| <= c_f(r) |Q| with c_f(r) = 1/((1-r)(1-r-r^2)^2).
Proof. |(-Q;Q)_m| >= (r;r)_oo >= 1 - r - r^2 (pentagonal number theorem; the later terms pair up positively),
and the sum of |Q|^(m^2) over m >= 1 is at most |Q|/(1-r).

(B2) If |Q| <= r then |E(Q) - 1| <= c_E(r) |Q| with c_E(r) = (e^(L r) - 1)/r, L = 3/(1-r)^2 + 2r/(1-r^2)^2.
Proof. |log(1-w)| <= |w|/(1-|w|) gives |log (Q;Q)_oo| <= t/(1-t)^2 and |log (Q^2;Q^2)_oo| <= t^2/(1-t^2)^2 for
t = |Q|, so |log E(Q)| <= L t; and |e^w - 1| <= e^|w| - 1 <= |w| (e^(L r) - 1)/(L r) for |w| <= L r.

(B3) For y > 0 and a in {1,...,11}:
    |V_a(tau)| <= e^(-pi a^2 y/12) + e^(-pi (12-a)^2 y/12) + (12 y)^(-1/2).
Proof. erfc(s) <= e^(-s^2) gives |V_a| <= Sum_{m = a (12)} e^(-pi m^2 y/12). Keep the terms m = a and m = a - 12
and compare the rest with (1/12) Int e^(-pi u^2 y/12) du = (12 y)^(-1/2).
Consequences:
    |D(tau)| <= B(y) := 2 Sum_{b in {1,5,7,11}} e^(-pi b^2 y/12) + (2/sqrt 3) y^(-1/2) <= 8 + 1.155 y^(-1/2),
    |W(tau)| <= 2 Sum_{b in {2,4,8,10}} e^(-pi b^2 y/12) + (2/sqrt 3) y^(-1/2).

Finally, by the definitions,

    q^(-1/24) F(q) = f~(tau) + e1(tau) - D(tau).                                          (1.8)

## 2. The major arcs: q near -i and +i

Let S0 = { z : 0 < |z| <= 1, |arg z| <= pi/4 }. On S0: R := Re(1/z) >= 1/(sqrt(2)|z|) >= 1/sqrt 2. Put

    K = sqrt(pi/2) e^(3 pi i/8),        mu(z) = z^(-1/2) exp( pi^2/(96 z) - z/24 ).

**Proposition 2.** For z in S0:

    | F(-i e^(-z)) - 2 K mu(z) | <= 20 |z|^(-1/2),       | F(+i e^(-z)) - 2 conj(K) mu(z) | <= 20 |z|^(-1/2).

Proof. F has real coefficients, so F(i e^(-z)) = conj( F(-i e^(-conj z)) ); S0 and mu are symmetric under
conjugation; so the second bound follows from the first. For the first put

    tau = -1/4 + i z/(2 pi),     q = e(tau) = -i e^(-z),     4 tau + 1 = 2 i z/pi,
    tau' = tau/(4 tau + 1) = 1/4 + i pi/(8 z),     Q = e(tau') = i exp(-pi^2/(4 z)),
    |Q| = exp(-pi^2 R/4) <= r0 := exp(-pi^2/(4 sqrt 2)) < 0.1747.

We have e(-tau/24) = e(1/96) e^(z/24), e(-tau'/24) = e(-1/96) exp(pi^2/(96 z)) and
(2 i z/pi)^(-1/2) = sqrt(pi/2) e^(-pi i/4) z^(-1/2). Note 1/3 - 1/8 - 2/96 = 3/16, and e(3/16) = e^(3 pi i/8).

(2.1) By (1.7): e1(tau) = e(1/3) (2 i z/pi)^(-1/2) e1(tau'). Multiply by e(tau/24) and insert
e1(tau') = e(-tau'/24) E(Q):
    E(q) = K mu(z) E(Q).

(2.2) By (1.6): f~(tau) = e(1/3) (2 i z/pi)^(-1/2) f~(tau'). Insert f~(t) = e(-t/24) f(e(t)) + D(t) on both sides:
    f(q) = K mu(z) f(Q) + K e(1/96) z^(-1/2) e^(-z/24) D(tau') - e(-1/96) e^(-z/24) D(tau).

Adding:
    F(q) - 2 K mu(z) = K mu(z) [ (f(Q) - 1) + (E(Q) - 1) ] + K e(1/96) z^(-1/2) e^(-z/24) D(tau')
                       - e(-1/96) e^(-z/24) D(tau)  =:  T1 + T2 - T3.

T1. c_f(r0) < 1.92 and c_E(r0) < 7.47. |K mu(z)| |Q| <= sqrt(pi/2) |z|^(-1/2) exp(-23 pi^2 R/96)
    <= 0.236 |z|^(-1/2). So |T1| <= 9.39 * 0.236 |z|^(-1/2) <= 2.3 |z|^(-1/2).
T2. Im tau' = pi R/8 >= 0.2776, and (Im tau')^(-1/2) <= 1.898 |z|^(1/2). In B(Im tau') the four exponentials
    sum to at most 1.122. So |T2| <= sqrt(pi/2) |z|^(-1/2) (2.244 + 2.192 |z|^(1/2)) <= 5.6 |z|^(-1/2).
T3. Im tau = Re z/(2 pi) >= |z|/(2 pi sqrt 2), so |D(tau)| <= 8 + 3.45 |z|^(-1/2) <= 11.5 |z|^(-1/2).
Total: 2.3 + 5.6 + 11.5 = 19.4 <= 20.   QED

## 3. All other arcs

For 0 < y < sqrt(3)/2 choose gamma = (a b; c d) in SL2(Z) with tau* := gamma tau in the standard fundamental
domain (|Re tau*| <= 1/2, |tau*| >= 1). Then c != 0, and we take c >= 1. Put

    y* = Im tau* = y/|c tau + d|^2 >= sqrt(3)/2,     q* = e(tau*),     |q*| <= r2 := e^(-pi sqrt 3) < 0.00434,
    j := |c tau + d|^(-1/2) = (y*/y)^(1/4).

Since |c tau + d| >= c y:   j <= (c y)^(-1/2)   and   y* <= 1/(c^2 y).

**Lemma 3 (reduction).**
 (i)   c odd:          |f~(tau) + e1(tau)| <= 4 j.
 (ii)  c = 2:          |f~(tau) + e1(tau)| <= 3 j.
 (iii) c even, c >= 4: |f~(tau) + e1(tau)| <= j ( 2.02 e^(pi y*/12) + 2.85 ).

Proof.
(a) Components of g. By (1.3), for every gamma in SL2(Z): g(gamma t) = J(gamma,t) M g(t) with |J| = |c t + d|^(1/2)
and M a product of M_S^(+-1) and M_T^(+-1); M is a monomial matrix with entries of modulus 1. So
|f~(tau)| = j |g_k(tau*)| for one index k in {1,2,3}. The underlying permutations (T gives (2 3), S gives (1 2))
define a homomorphism SL2(Z) -> S_3: the defining relations S^4 = 1 and (ST)^3 = S^2 are respected, because
(1 2)(2 3) is a 3-cycle and S^2 goes to the identity. Its kernel contains T^2, S T^(-2) S^(-1) = (1 0; 2 1) and
-I = S^2, which generate Gamma(2). So it factors through SL2(Z/2), a group of order 6;
it is onto, hence an isomorphism. The index 1 is fixed exactly by the classes of I and T mod 2. So k = 1 if
and only if c is even.

(b) Bounds on the fundamental domain. By (B1), (B2) with r = r2: |f(q*) - 1| <= 1.02 |q*| and
|E(q*) - 1| <= 3.06 |q*|. By (B3) and y* >= sqrt(3)/2: |D(tau*)| <= B(y*) <= 2.85.
For k = 2, 3: g_k(tau*) = (unit) w~(t) with t = tau*/2 or (tau*+1)/2, so |e(t)| <= p := e^(-pi sqrt(3)/2) < 0.0659
and Im 2t = y*. Hence
    |w~(t)| <= 2 e^(-2 pi y*/3) |omega(e(t))| + |W(2t)| <= 2 * 0.163 * 1.157 + 2.11 <= 2.49,
using |omega(Q)| <= 1/((1-p^4)(1-p-p^2)^2) for |Q| <= p, and (B3) for a = 2, 4.

(c) The eta quotient. The function y^(1/4) |eta(tau)| is invariant under SL2(Z).
If c is even, then 2 gamma tau = gamma'(2 tau) with gamma' = (a 2b; c/2 d) in SL2(Z), so |e1(tau)| = j |e1(tau*)|.
If c is odd, then 2 tau = gamma''((tau* + l)/2) for some gamma'' in SL2(Z) and l in {0,1}: the integer matrix
diag(2,1) gamma^(-1) has determinant 2 and first column (2d, -c) with gcd 1, so its Hermite normal form is
(1 l; 0 2). So
|eta(2 tau)| = (y*/(4y))^(1/4) |eta((tau*+l)/2)| and
    |e1(tau)| = 2 j |eta(tau*)|^3 / |eta((tau*+l)/2)|^2 <= 2 j * 1.0044^3 / 0.9298^2 * e^(-pi y*/6) <= 1.49 j,
because |eta(t)| e^(pi Im t/12) lies between (|e(t)|;|e(t)|)_oo and 1/(|e(t)|;|e(t)|)_oo, with |e(tau*)| <= r2 and
|e((tau*+l)/2)| <= p (here 1/(r2;r2)_oo <= 1.0044, and (p;p)_oo >= 1 - p - p^2 >= 0.9298 with the exact value
p = 0.065829...).

(i) c odd: k != 1, so |f~(tau)| <= 2.49 j, and |e1(tau)| <= 1.49 j.
(iii) c even: |f~(tau)| = j |f~(tau*)| <= j ( e^(pi y*/12) (1 + 1.02 r2) + 2.85 ) and
|e1(tau)| = j e^(pi y*/12) |E(q*)| <= j e^(pi y*/12) (1 + 3.06 r2). The sum is at most j (2.02 e^(pi y*/12) + 2.85).
(ii) c = 2. Write U t = t/(2t+1). Every matrix (a b; 2 d) in SL2(Z) is T^m U T^n for some integers m, n. Under T
both f~ and e1 are multiplied by e(-1/24). Under U, by (1.6) and (1.7), their multipliers are
e(1/3) (2t+1)^(1/2) and e(-1/6) (2t+1)^(1/2): they differ by the factor -1. Hence
    |f~(tau) + e1(tau)| = j |f~(tau*) - e1(tau*)| <= j ( e^(pi y*/12) |f(q*) - E(q*)| + B(y*) )
                        <= j ( 4.08 e^(-23 pi sqrt(3)/24) + 2.85 ) <= 3 j,
because f(0) = E(0) = 1 gives |f(q*) - E(q*)| <= 4.08 |q*| and |q*| = e^(-2 pi y*).   QED

**Proposition 3 (minor arcs).** Let 0 < y <= 1/8 and let x satisfy |x - 1/4| > y and |x + 1/4| > y (distances
mod 1). Then

    |F(e(x + i y))| <= y^(-1/2) ( 0.85 e^(pi/(384 y)) + 5.2 ) + 8.

Proof. By (1.8), |F(q)| <= e^(-pi y/12) ( |f~ + e1| + |D(tau)| ) <= |f~ + e1| + 8 + 1.155 y^(-1/2).
- c odd: 4 j <= 4 y^(-1/2).
- c = 2: 3 j <= 2.13 y^(-1/2).
- c even, c >= 6: y* <= 1/(36 y) and j <= (6y)^(-1/2), so at most y^(-1/2) (0.83 e^(pi/(432 y)) + 1.17).
- c = 4: d is odd, so |x + d/4| > y by the assumption on x, and |4 tau + d|^2 = 16 ((x + d/4)^2 + y^2) > 32 y^2.
  Hence j <= (32 y^2)^(-1/4) and y* < 1/(32 y): at most y^(-1/2) (0.85 e^(pi/(384 y)) + 1.2).
In every case |f~ + e1| <= y^(-1/2) (0.85 e^(pi/(384 y)) + 4). Add the bound for D.   QED

Remark. With beta = 2 pi y the exponential is exp(pi^2/(192 beta)): half the exponent of the main term.
The case c = 2 covers the cusps -1 and all cusps of denominator 2 (exact cancellation); the case c = 4 on
the minor arcs is where the distance condition is used.

## 4. The coefficient formula

For n >= 1 put a = pi^2/96, N = n - 1/24, X = 2 sqrt(a N) = pi sqrt(24n-1)/24, beta = sqrt(a/N) = pi^2/(48 X).
Then a/beta = N beta = X/2 and n beta = X/2 + beta/24. For n >= 1: X >= 0.627, so beta <= 0.33; hence
sqrt(2) beta <= 1, and y := beta/(2 pi) <= 1/8.

**Lemma 4 (Bessel extraction).** Let
    P := (1/(2 pi i)) Int_{beta - i beta}^{beta + i beta} z^(-1/2) exp(a/z + N z) dz      (vertical segment).
Then P is real and
    | P - beta^(1/2) sqrt(2/(pi X)) cosh X | <= beta^(1/2) (16/(7 pi)) e^(3X/4)/X.

Proof. z = beta w gives P = beta^(1/2) (1/(2 pi i)) Int_{1-i}^{1+i} w^(-1/2) exp((X/2)(w + 1/w)) dw. Extend the
segment by the two rays w = s -+ i, s from -oo to 1. The resulting Hankel-type contour starts at -oo below the negative real
axis, passes to the right of 0 and ends at -oo above the axis. By the integral
    I_nu(X) = (1/(2 pi i)) Int_{oo - i pi}^{oo + i pi} e^(X cosh t - nu t) dt        [DLMF, 10.32.12]
with the substitution w = e^t (and a shift of contour, allowed because the integrand decays as Re w -> -oo), the
full contour gives I_{-1/2}(X) = sqrt(2/(pi X)) cosh X [DLMF, 10.39.1]. On the rays |w| >= 1, so
|w^(-1/2)| <= 1, and Re(w + 1/w) = h(s) := s + s/(s^2+1), with h(1) = 3/2 and
h'(s) = 1 + (1-s^2)/(1+s^2)^2 >= 7/8. So h(s) <= 3/2 - (7/8)(1-s), and the two rays contribute at most
    2 (1/(2 pi)) Int_{-oo}^1 exp( (X/2)(3/2 - (7/8)(1-s)) ) ds = (16/(7 pi)) e^(3X/4)/X.
P is real because the integrand at conj(z) is the conjugate of the integrand at z.   QED

**Proof of the first part of Theorem 2.** By Cauchy, F_n = Int_{-1/2}^{1/2} F(e(x + i y)) e(-n(x + i y)) dx with
y = beta/(2 pi).

Major arc |x + 1/4| <= y. Put z = beta - i theta, theta = 2 pi (x + 1/4). Then q = -i e^(-z), e(-n tau) = i^n e^(nz),
|z| <= sqrt(2) beta <= 1 and |arg z| <= pi/4, so Proposition 2 applies. The arc contributes
i^n (1/(2 pi)) Int_{-beta}^{beta} F(-i e^(-z)) e^(nz) d theta. Replacing F by 2 K mu(z) costs at most
(1/(2 pi)) * 2 beta * 20 beta^(-1/2) e^(n beta) = (20/pi) beta^(1/2) e^(n beta). The model integral equals 2 K i^n P,
because mu(z) e^(nz) = z^(-1/2) exp(a/z + N z).
The arc |x - 1/4| <= y gives the complex conjugate. The two model terms add up to
4 Re(i^n K) P, and Re(i^n K) = sqrt(pi/2) cos(pi n/2 + 3 pi/8).
Lemma 4 replaces P by beta^(1/2) I_{-1/2}(X) at a cost of 4 |K| (16/(7 pi)) beta^(1/2) e^(3X/4)/X
<= 3.65 beta^(1/2) e^(3X/4)/X.

Minor arcs. Total length < 1, |e(-n tau)| = e^(n beta), and Proposition 3 applies with y^(-1/2) = sqrt(2 pi/beta) and
pi/(384 y) = pi^2/(192 beta) = X/4.

Together: | F_n - 4 sqrt(pi/2) cos(pi n/2 + 3 pi/8) beta^(1/2) I_{-1/2}(X) | <= 2 Err(n). Finally
phi_n = (-1)^n F_n/2, (-1)^n cos(pi n/2 + 3 pi/8) = cos(pi n/2 - 3 pi/8), and
2 sqrt(2 pi) beta^(1/2) = 2 pi (24n-1)^(-1/4).   QED

## 5. The sign law

**Proof of the second part of Theorem 2.** n >= 2491 means X >= 32, because (768/pi)^2 < 59763 <= 24n - 1.
Divide both sides by (1/2) beta^(-1/2) e^(3X/4). Using cosh X >= e^X/2, |2 sqrt(2 pi) kappa_n| >= 0.959 and
beta = pi^2/(48 X):

    2 |Main| / (beta^(-1/2) e^(3X/4)) >= 1.918 beta sqrt(2/(pi X)) e^(X/4)/2 >= 0.1573 e^(X/4) X^(-3/2),
    2 Err / (beta^(-1/2) e^(3X/4)) = 3.65 beta/X + e^(beta/24) [ (40/pi) beta e^(-X/4)
            + sqrt(2 pi) (0.85 + 5.2 e^(-X/4)) + 8 beta^(1/2) e^(-X/4) ] <= 2.14       (X >= 32, beta <= 0.0065).

e^(X/4) X^(-3/2) is increasing for X > 6 and equals 16.46... at X = 32, so the first line is at least 2.5 > 2.14.   QED

**Proof of Theorem 1.** For n >= 2491, Theorem 2 gives phi_n != 0 and sign(phi_n) = sign(kappa_n).
For n <= 2490 the integers phi_n are computed exactly from the defining series (program phi_exact.py,
integer arithmetic only): the signs are as stated and the only zeros are at n = 2, 8, 10, 26.   QED

## Appendix A. The vector g is Zwegers' vector H

Zwegers' theorem, as printed in [GM, Theorem 1.3] (quoting [Z, Theorem 3.6]): with
    F(tau) = ( q^(-1/24) f(q),  2 q^(1/3) omega(q^(1/2)),  2 q^(1/3) omega(-q^(1/2)) )^T,
    G(tau) = 2 i sqrt(3) Int_{-conj(tau)}^{i oo} ( g_1(z), g_0(z), -g_2(z) )^T (-i(z+tau))^(-1/2) dz,
    g_0(z) = Sum_n (-1)^n (n+1/3) e^(3 pi i (n+1/3)^2 z),
    g_1(z) = - Sum_n (n+1/6) e^(3 pi i (n+1/6)^2 z),
    g_2(z) = Sum_n (n+1/3) e^(3 pi i (n+1/3)^2 z),
the function H = F - G satisfies H(tau+1) = M_T H(tau) and H(-1/tau) = sqrt(-i tau) M_S H(tau).

Claim: H = g.

Step 1 (one term). For a real m != 0, integrating along z = -conj(tau) + i s, s >= 0:
    (i/sqrt 12) Int_{-conj(tau)}^{i oo} m e(m^2 z/24) (-i(z+tau))^(-1/2) dz = - sgn(m) q^(-m^2/24) erfc(|m| sqrt(pi y/6)).
(Here -i(z+tau) = 2y + s, dz = i ds, and Int_{2y}^oo e^(-c u) u^(-1/2) du = sqrt(pi/c) erfc(sqrt(2 y c)) with
c = pi m^2/12.) So with theta_a(z) := Sum_{m = a (12)} m e(m^2 z/24):
    Int_{-conj(tau)}^{i oo} theta_a(z) (-i(z+tau))^(-1/2) dz = - i sqrt(12) V_a(tau).
Also theta_{-a} = - theta_a (replace m by -m).

Step 2 (the theta functions). Put m = 6n + 1 in g_1 and m = 6n + 2 in g_0, g_2; then 3(n+1/6)^2 = m^2/12 and
3(n+1/3)^2 = m^2/12 as well, so every term is (const) m e(m^2 z/24):
    g_1 = -(1/6) (theta_1 + theta_7)  = -(1/6) (theta_1 - theta_5),
    g_0 =  (1/6) (theta_2 - theta_8)  =  (1/6) (theta_2 + theta_4),     (n even gives m = 2 (12), n odd gives m = 8 (12))
    g_2 =  (1/6) (theta_2 + theta_8)  =  (1/6) (theta_2 - theta_4).

Step 3. 2 i sqrt(3) * (1/6) * (-i sqrt 12) = 2. Hence
    G_1 = -2 V_1 + 2 V_5 = -D,      G_2 = 2 V_2 + 2 V_4 = W,      G_3 = -2 V_2 + 2 V_4,
    H_1 = q^(-1/24) f(q) + D(tau) = f~(tau)         (first component of g),
    H_2 = 2 q^(1/3) omega(q^(1/2)) - W(tau) = w~(tau/2)   (second component of g),
    H_3 = 2 q^(1/3) omega(-q^(1/2)) + 2 V_2(tau) - 2 V_4(tau).
For the third component of g use V_a(tau+1) = e(-a^2/24) V_a(tau):
    zeta_3^(-1) w~((tau+1)/2) = zeta_3^(-1) [ 2 e(1/3) q^(1/3) omega(-q^(1/2)) - 2 e(-1/6) V_2(tau) - 2 e(1/3) V_4(tau) ]
                              = 2 q^(1/3) omega(-q^(1/2)) + 2 V_2(tau) - 2 V_4(tau) = H_3.          QED

Remark on two printed forms. In [AA, (2.12)] and in [GD, Lemma 4.1] the completion of omega is printed with
the sign of V_4 reversed (W replaced by 2 V_2 - 2 V_4). With that sign the S-law of (1.3) fails numerically
(defect 0.02 to 0.2, check_law_variants.py), the expression differs from Zwegers' G_2 by 0.004 to 0.36 at the test
points of check_zwegers.py, and it does not agree with Step 2 above. We
believe this is a misprint; we have not examined whether it affects any result in those papers.

Source note. We read Zwegers' theorem in the form quoted in [GM], not in the original volume [Z].

## Appendix B. Computations

All programs are in this folder; Python 3 with mpmath. None of them is part of the proof except phi_exact.py.

| Program | What it checks | Result |
| --- | --- | --- |
| phi_exact.py | exact phi_n from the defining series (integers) | to n = 100000: zeros exactly 2, 8, 10, 26; no sign violation |
| phi_exact2.py | the same by a second, different method | agrees for all n <= 20000 and with OEIS A053250 |
| check_watson.py | (1.1) | exact for n <= 3000 |
| check_zwegers.py | Appendix A: Zwegers' period integrals by numerical quadrature against (1.2) | agree to 3e-31 at 4 points |
| mock_theta.py | (1.3) | holds to 1e-30 at 4 points |
| check_section2.py | (2.1), (2.2), (B1)-(B3), T1-T3, Proposition 2 | identities to 1e-28; true constant 2.42 (bound 20) |
| check_section3.py | Lemma 3 and Proposition 3 | identities to 1e-50 (one line shows 1e-16 relative, at a point where f~ itself is 5e-38); worst ratios 0.44, 0.27, 0.71; Proposition 3: 0.21 |
| check_section4_5.py | Lemma 4 and Theorem 2 | \|phi_n - Main\|/Err <= 0.019 for all 1 <= n <= 100000; Err < \|Main\| for all n in [2491, 100000] |

Numerically Err(n) < |Main(n)| holds permanently from n = 2345, so the proved threshold 2491 is close to what
these constants allow.

## References

[AA] N. Andersen, G. Anderson, Transcendental formulas for the coefficients of Ramanujan's mock theta functions,
     arXiv:2509.02777.
[AL] G. E. Andrews, R. Lewis, The ranks and cranks of partitions moduli 2, 3, and 4, J. Number Theory 85 (2000),
     74-84.
[DLMF] NIST Digital Library of Mathematical Functions, https://dlmf.nist.gov/, formulas 10.32.12 and 10.39.1.
[GD] M. Ghosh Dastidar, Sign laws and mock theta functions, arXiv:2606.31606.
[GM] F. Garvan, A. Mukhopadhyay, Transformation of third order mock theta functions and new q-series
     identities, arXiv:2510.21157.
[W]  G. N. Watson, The final problem: an account of the mock theta functions, J. London Math. Soc. 11 (1936),
     55-80.
[Z]  S. P. Zwegers, Mock theta-functions and real analytic modular forms, in: q-series with applications to
     combinatorics, number theory, and physics (Urbana, IL, 2000), Contemp. Math. 291, Amer. Math. Soc., 2001,
     269-277.
