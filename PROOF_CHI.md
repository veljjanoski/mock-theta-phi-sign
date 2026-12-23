# The signs of the coefficients of Ramanujan's third-order mock theta function chi(q)

Daniel Veljjanoski. Version of 2026-12-23. Claude (Anthropic) was used as assistant.

This text continues [PROOF.md](PROOF.md), the proof of the sign law for phi(q), cited below as [PHI]. It uses
the notation and several results of [PHI]; they are listed in section 1.1.

## 0. Result

Let

    chi(q) = Sum_{n>=0} q^(n^2) / Prod_{k=1..n} (1 - q^k + q^(2k)) = Sum_{n>=0} chi_n q^n          (OEIS A053252).

**Theorem 1 (sign law).** For every n >= 0: chi_n > 0 if n = 0, 1 or 2 (mod 6), and chi_n < 0 if n = 3, 4 or 5
(mod 6), with exactly 21 exceptions: chi_n = 0 for

    n = 3, 4, 5, 8, 9, 11, 16, 17, 18, 20, 21, 23, 27, 32, 35, 41, 44, 47, 68, 71, 80.

**Theorem 2 (asymptotic formula with explicit error).** For n >= 1 put

    X = pi sqrt(24n-1)/36,    beta = pi^2/(108 X),
    Main(n) = (2 pi/3) cos(pi n/3 - 5 pi/18) (24n-1)^(-1/4) I_{-1/2}(X),      I_{-1/2}(X) = sqrt(2/(pi X)) cosh X,
    Err(n)  = (1/4) [ 5.96 beta^(1/2) e^(3X/4)/X + (25/pi) beta^(1/2) e^(X/2 + beta/24)
                      + ( sqrt(2 pi/beta) (1.39 e^(X/4) + 27.2) + 8 ) e^(X/2 + beta/24) ].

Then |chi_n - Main(n)| <= Err(n) for every n >= 1, and Err(n) < |Main(n)| for every n >= 7091.

cos(pi n/3 - 5 pi/18) equals cos(5 pi/18), cos(pi/18), cos(7 pi/18) for n = 0, 1, 2 (mod 6) and the negatives of
these for n = 3, 4, 5 (mod 6). So Theorem 2 gives the sign law for n >= 7091, and the finitely many n <= 7090
are checked by exact computation.

The weak form of the sign law (chi_n >= 0, resp. chi_n <= 0) was stated as a conjecture by M. Ghosh Dastidar
[GD, section 8].

**Prior work.** With N(r,m,n) the number of partitions of n with rank congruent to r modulo m, chi(q) is Dyson's
rank generating function at a primitive sixth root of unity, so chi_n = N(0,6,n) + N(1,6,n) - N(2,6,n) - N(3,6,n).
The analogous sign laws for moduli 2, 3 and 4 are known: modulus 2 (the function f(q)) is [AL, (1.6)];
modulus 4 (the function phi(q) of [PHI]) is [AL, Theorem 2]; modulus 3 (the sixth-order function gamma(q)) is
[AL, Conjecture 1], proved by Bringmann [B]. We did not find the modulus 6 statement in the literature, but our search was not complete.

**Idea.** Watson's identity writes 4 chi(q) as f(q) + 3 E3(q) with an eta quotient E3 of level 6. After
Zwegers' completion of f, the sum h = f~ + 3 e3 transforms like a modular form of weight 1/2 on Gamma_0(6)
(Proposition 3.1; this is the new point compared with [PHI]). The dominant singularities are at the two
primitive sixth roots of unity, where both parts add. At the cusps of denominator 2 the two parts cancel
exactly. Everything else is as in [PHI]: the circle method with every constant explicit.

## 1. Set-up

### 1.1 Notation and imported results

e(t) = exp(2 pi i t); tau = x + i y with y > 0; q = e(tau); all square roots are principal;
T = (1 1; 0 1), S = (0 -1; 1 0), and U = (1 0; 2 1), so U t = t/(2t+1). A matrix (a b; c d) is written row by
row.

From [PHI] we use, with the same names:
- f(q) = Sum q^(n^2)/(-q;q)_n^2, the functions V_a, D = 2 V_1 - 2 V_5 and f~(tau) = q^(-1/24) f(q) + D(tau), the
  vector g and the matrices M_T, M_S; Theorem Z (Zwegers): g(tau+1) = M_T g(tau), g(-1/tau) = sqrt(-i tau) M_S g(tau).
- The eta rule [PHI, (1.4)]: eta( t/(m t + 1) ) = e(-m/24) (m t + 1)^(1/2) eta(t) for integers m >= 1, and its
  analogue [PHI, (1.5)] for g: g( t/(m t + 1) ) = (m t + 1)^(1/2) M_S M_T^(-m) M_S g(t).
- [PHI, (1.6), (1.7)]: f~(U t) = e(1/3) (2t+1)^(1/2) f~(t) and e1(U t) = e(-1/6) (2t+1)^(1/2) e1(t), where
  e1(t) = eta(t)^3/eta(2t)^2.
- The bounds (B1) |f(Q) - 1| <= c_f(r) |Q| for |Q| <= r, 0 < r < 1/4, c_f(r) = 1/((1-r)(1-r-r^2)^2), and (B3), in the form
  |D(tau)| <= B(y) := 2 Sum_{b in {1,5,7,11}} e^(-pi b^2 y/12) + (2/sqrt 3) y^(-1/2) <= 8 + 1.155 y^(-1/2).
- [PHI, Lemma 3(a),(b)]: for gamma = (a b; c d) in SL2(Z), g(gamma t) = J M g(t) with J = J(gamma,t) holomorphic in t (implicit in [PHI]: J is a
  product of the factors sqrt(-i .) of Theorem Z at holomorphic arguments, and of their inverses), |J| = |c t + d|^(1/2), and M a signed permutation matrix times a diagonal unitary matrix; M fixes the first coordinate axis if c is even;
  and |f~(tau)| <= 2.49 j for c odd, in the notation of section 3.2 below. Also from there: for Im t >= sqrt(3)/2,
  |f(e(t)) - 1| <= 1.02 |e(t)| and |D(t)| <= 2.85.
- [PHI, Lemma 4] (Bessel extraction), restated in section 4.

### 1.2 Watson's identity

Watson [W]:

    4 chi(q) = f(q) + 3 E3(q),      E3(q) := theta_4(0,q^3)^2 / (q;q)_oo = (q^3;q^3)_oo^4 / ( (q^6;q^6)_oo^2 (q;q)_oo ).

Put e3(tau) := eta(3 tau)^4 / ( eta(6 tau)^2 eta(tau) ) = q^(-1/24) E3(q) (the exponent is (12 - 12 - 1)/24) and

    h(tau) := f~(tau) + 3 e3(tau).        Then    q^(-1/24) * 4 chi(q) = h(tau) - D(tau).            (1.1)

### 1.3 Three transformations of h

**Translation.** f~(t+1) = e(-1/24) f~(t) by Theorem Z, and e3(t+1) = e((12 - 12 - 1)/24) e3(t). So

    h(t+1) = e(-1/24) h(t).                                                                 (1.2)

**Denominator 6: the two parts add.**

    f~( t/(6t+1) ) = (6t+1)^(1/2) f~(t),        e3( t/(6t+1) ) = (6t+1)^(1/2) e3(t).              (1.3)

Proof. f~: by [PHI, (1.5)], g(t/(6t+1)) = (6t+1)^(1/2) M_S M_T^(-6) M_S g(t). Here M_T^2 = diag(zeta_12^(-1),
zeta_3^2, zeta_3^2), so M_T^(-6) = diag(i, 1, 1) and M_S M_T^(-6) M_S = diag(1, i, 1); read the first component.
e3: with u = t/(6t+1) we have 3u = (3t)/(2(3t)+1), 6u = (6t)/((6t)+1), so by the eta rule
eta(3u) = e(-2/24) (6t+1)^(1/2) eta(3t), eta(6u) = e(-1/24) (6t+1)^(1/2) eta(6t), eta(u) = e(-6/24) (6t+1)^(1/2) eta(t).
The phase is e(-8/24 + 2/24 + 6/24) = 1 and the power of (6t+1)^(1/2) is 4 - 2 - 1 = 1.   QED

**Denominator 2: the two parts cancel.** Let

    Delta(w) := eta((w+2)/3)^4 / ( eta((2w+1)/3)^2 eta(w) ).

Then

    3 e3(U w) = e(-1/4) (2w+1)^(1/2) Delta(w),                                                 (1.4)
    h(U w) = e(1/3) (2w+1)^(1/2) [ f~(w) - e(-1/12) Delta(w) ].                               (1.5)

Proof of (1.4). Three eta factors.
- eta(U w) = e(-2/24) (2w+1)^(1/2) eta(w) by the eta rule.
- 3 U w = gamma'(s) with s = (w+2)/3 and gamma' = (3 -2; 2 -1) = T U T^(-1). So
  gamma'(s) = U(s-1) + 1 and eta(3 U w) = e(1/24) eta(U(s-1)) = e(1/24) e(-2/24) (2s-1)^(1/2) eta(s-1)
  = e(1/24 - 2/24 - 1/24) (2s-1)^(1/2) eta(s) = e(-1/12) ((2w+1)/3)^(1/2) eta((w+2)/3).
- 6 U w = gamma''(s) with s = (2w+1)/3 and gamma'' = (3 -1; 1 0) = T^3 S. So
  eta(6 U w) = e(3/24) (-i s)^(1/2) eta(s) = e(1/8) (-i (2w+1)/3)^(1/2) eta((2w+1)/3).
Together: e3(U w) = e(-4/12 - 2/8 + 2/24) ((2w+1)/3)^2 (-i (2w+1)/3)^(-1) (2w+1)^(-1/2) Delta(w)
= (1/3) e(-1/3 - 1/4 + 1/12 + 1/4) (2w+1)^(1/2) Delta(w) = (1/3) e(-1/4) (2w+1)^(1/2) Delta(w).
Only the 4th and the 2nd power of the two new roots occur, so no choice of branch matters.
Proof of (1.5). By [PHI, (1.6)], f~(U w) = e(1/3) (2w+1)^(1/2) f~(w); add (1.4) and use
e(-1/4) = e(1/3) e(-7/12) = - e(1/3) e(-1/12).   QED

Write eta(t) = e(t/24) P(e(t)), P(x) = (x;x)_oo. Then, since (4(w+2)/3 - 2(2w+1)/3 - w)/24 = -w/24 + 1/12,

    e(-1/12) Delta(w) = e(-w/24) Delta0(w),    Delta0(w) := P(e((w+2)/3))^4 / ( P(e((2w+1)/3))^2 P(e(w)) ),      (1.6)

and Delta0(w) -> 1 as Im w -> oo. So in the bracket of (1.5) the polar terms e(-w/24) of f~(w) and of
e(-1/12) Delta(w) cancel exactly.

### 1.4 The major-arc identity

For z with Re z > 0 put tau = -1/6 + i z/(2 pi). Then q = e(tau) = e(-1/6) e^(-z), 6 tau + 1 = 3 i z/pi, and

    tau' := tau/(6 tau + 1) = 1/6 + i pi/(18 z),      Q := e(tau') = e(1/6) exp(-pi^2/(9 z)).

Let K6 := sqrt(pi/3) e(-5/36) and mu6(z) := z^(-1/2) exp( pi^2/(216 z) - z/24 ). Then

    4 chi(q) = K6 mu6(z) [ f(Q) + 3 E3(Q) ] + K6 e(1/144) z^(-1/2) e^(-z/24) D(tau') - e(-1/144) e^(-z/24) D(tau).   (1.7)

Proof. By (1.3), h(tau') = (6 tau + 1)^(1/2) h(tau), so h(tau) = (3 i z/pi)^(-1/2) h(tau'). Insert (1.1) on both
sides, with e(tau/24) = e(-1/144) e^(-z/24), e(-tau'/24) = e(-1/144) exp(pi^2/(216 z)) and
(3 i z/pi)^(-1/2) = sqrt(pi/3) e(-1/8) z^(-1/2). The phase of the first term is e(-1/144 - 1/8 - 1/144) = e(-5/36).   QED

## 2. The major arcs: q near e(-1/6) and e(+1/6)

Let S6 = { z : 0 < |z| <= 0.31, |arg z| <= pi/4 }. On S6: R := Re(1/z) >= 1/(sqrt(2) |z|) >= R0 := 1/(0.31 sqrt 2) > 2.28.

**Proposition 2.** For z in S6:

    | 4 chi(e(-1/6) e^(-z)) - 4 K6 mu6(z) | <= 12.5 |z|^(-1/2),
    | 4 chi(e(+1/6) e^(-z)) - 4 conj(K6) mu6(z) | <= 12.5 |z|^(-1/2).

Proof. chi has real coefficients, so chi(e(1/6) e^(-z)) = conj( chi(e(-1/6) e^(-conj z)) ); S6 is symmetric under
conjugation and mu6(conj z) = conj(mu6(z)). So the second bound follows from the first. For the first, by (1.7),

    4 chi(q) - 4 K6 mu6(z) = K6 mu6(z) [ (f(Q) - 1) + 3 (E3(Q) - 1) ] + K6 e(1/144) z^(-1/2) e^(-z/24) D(tau')
                             - e(-1/144) e^(-z/24) D(tau)  =:  T1 + T2 - T3,

with |Q| = exp(-pi^2 R/9) <= r6 := exp(-pi^2 R0/9) < 0.0820.

(B2') If |Q| <= r < 1 then |E3(Q) - 1| <= c_E3(r) |Q|, where c_E3(r) = (e^(Lambda(r)) - 1)/r and
Lambda(t) = t/(1-t)^2 + 4 t^3/(1-t^3)^2 + 2 t^6/(1-t^6)^2.
Proof. |log (x;x)_oo| <= Sum_k |x|^k/(1-|x|^k) <= |x|/(1-|x|)^2, applied to the three products,
gives |log E3(Q)| <= Lambda(|Q|). Lambda has non-negative Taylor coefficients, so e^(Lambda(t)) - 1 is convex on
[0,1) and vanishes at 0; hence it is at most (t/r)(e^(Lambda(r)) - 1) for 0 <= t <= r, and |E3 - 1| <= e^|log E3| - 1.

T1. c_f(r6) < 1.32 and c_E3(r6) < 1.28, so the bracket is at most (1.32 + 3 * 1.28) |Q| = 5.16 |Q|. Further
    |K6 mu6(z)| |Q| <= sqrt(pi/3) |z|^(-1/2) exp(pi^2 R/216 - pi^2 R/9) <= 1.0234 * exp(-23 pi^2 R0/216) |z|^(-1/2)
    <= 1.0234 * 0.0910 |z|^(-1/2). So |T1| <= 0.5 |z|^(-1/2).
T2. Im tau' = pi R/18 >= pi R0/18 > 0.3981, and (Im tau')^(-1/2) <= (18 sqrt 2/pi)^(1/2) |z|^(1/2) <= 2.847 |z|^(1/2) <= 1.586.
    In B(Im tau') the four exponentials sum to at most 0.981. So |D(tau')| <= 1.962 + 1.155 * 1.586 <= 3.80 and
    |T2| <= 1.0234 * 3.80 |z|^(-1/2) <= 3.9 |z|^(-1/2).
T3. Im tau = Re z/(2 pi) >= |z|/(2 pi sqrt 2), so |D(tau)| <= 8 + 1.155 (2 pi sqrt 2)^(1/2) |z|^(-1/2)
    <= 8 + 3.45 |z|^(-1/2) <= (8 * 0.31^(1/2) + 3.45) |z|^(-1/2) <= 7.91 |z|^(-1/2).
Total: 0.5 + 3.9 + 7.91 = 12.31 <= 12.5.   QED

## 3. All other arcs

### 3.1 h is modular on Gamma_0(6)

**Proposition 3.1.** For every gamma = (a b; c d) in Gamma_0(6) there is a constant nu(gamma) with |nu(gamma)| = 1 and

    h(gamma t) = nu(gamma) (c t + d)^(1/2) h(t)      (Im t > 0).                                    (3.1)

The proof is in four steps.

**(C1) Gamma_0(2) is generated by T, U and -I.** Let (a b; c d) have c even; then d is odd. Right multiplication
by T^k replaces d by d + k c, and right multiplication by U^k replaces c by c + 2 k d. If c is not 0, first
choose k with |d + k c| <= |c|/2 (then d is not 0, being odd, and |d| < |c|), then k with |c + 2 k d| <= |d|
(strictly less, since c + 2 k d is even and d is odd). Repeating, |c| decreases strictly until c = 0, where the
matrix is +-T^b.

**(C2) f~ against e1 on Gamma_0(2).** Let Phi := f~/e1 (e1 has no zeros). For gamma in Gamma_0(2):

    Phi(gamma t) = (-1)^(c/2) Phi(t).                                                           (3.2)

Proof. By [PHI, Lemma 3(a)], as c is even: f~(gamma t) = J' f~(t) with J' holomorphic in t and
|J'| = |c t + d|^(1/2); so J'/(c t + d)^(1/2) is holomorphic of modulus 1, hence constant. The same holds for e1, because
2 gamma t = gamma_2(2t) with gamma_2 = (a, 2b; c/2, d) in SL2(Z) and (c/2)(2t) + d = c t + d. So
Phi(gamma t) = chi_2(gamma) Phi(t) with a constant chi_2(gamma). Phi is not identically 0
(q^(-1/24) f(q) is unbounded as Im t -> oo, while D is bounded there by (B3)), so chi_2 is well defined
and multiplicative on Gamma_0(2). Its values on the generators: chi_2(T) = 1 (both functions are multiplied by
e(-1/24)), chi_2(U) = e(1/3)/e(-1/6) = -1 by [PHI, (1.6), (1.7)], chi_2(-I) = 1. The map gamma -> (-1)^(c/2) is also a
homomorphism on Gamma_0(2) (the lower-left entry of a product is c a' + d c' with a' and d odd) and has the same
values on T, U, -I. By (C1) the two agree.

**(C3) e1 against e3 on Gamma_0(6).** Let r(t) := e1(t)/e3(t) = eta(t)^4 eta(6t)^2 / ( eta(2t)^2 eta(3t)^4 ). For
gamma in Gamma_0(6):

    r(gamma t) = (-1)^(c/2) r(t).                                                               (3.3)

Proof. For delta | 6: delta gamma t = gamma_delta(delta t) with gamma_delta = (a, delta b; c/delta, d) in SL2(Z), and
(c/delta)(delta t) + d = c t + d. The exponents of r sum to 4 + 2 - 2 - 4 = 0, so the automorphy factors cancel and
psi(gamma) := r(gamma t)/r(t) is a constant; psi is multiplicative on Gamma_0(6) and psi(-I) = 1. As (-1)^(c/2) is
a homomorphism too, it suffices to compare the two on a generating set of Gamma_0(6).

Generators. Left multiplication by Gamma_0(6) does not change the point (c : d) of the projective line over
F_3, and Gamma_0(6) is the set of elements of Gamma_0(2) with (c : d) = (0 : 1). So the cosets Gamma_0(6) x in
Gamma_0(2) correspond to the points of that line, and I, U, UT, UT^2, with bottom rows (0 1), (2 1), (2 3),
(2 5), that is the points (0:1), (2:1), (2:0), (2:2), represent all four. By (C1) and Schreier's lemma,
Gamma_0(6) is generated by -I and the elements x s rep(x s)^(-1), x a representative, s in {T, U}. These are
trivial for (I,U), (U,T), (UT,T), equal to T for (I,T), and otherwise

    A1 = U^2 (U T^2)^(-1) = (5 -2; 18 -7),       A2 = (UT) U (UT)^(-1) = (7 -2; 18 -5),
    A3 = (UT^2) U = (5 2; 12 5),                 A4 = (UT^2) T U^(-1) = (-5 3; -12 7).

Values of psi. For c > 0, [DLMF, 27.14.14] says eta(gamma t) = eps(gamma) (-i (c t + d))^(1/2) eta(t) with
eps(gamma) = exp( pi i ( (a+d)/(12 c) - s(d,c) ) ), where s(d,c) = Sum_{k=1..c-1} (k/c) ( d k/c - floor(d k/c) - 1/2 )
is the Dedekind sum [DLMF, 27.14.11] (s(d,1) = 0). Applying this to the four matrices gamma_delta, the terms
(a+d)/(12 c/delta) cancel because 4 x 1 - 2 x 2 - 4 x 3 + 2 x 6 = 0, and

    psi(gamma) = exp( - pi i [ 4 s(d,c) - 2 s(d,c/2) - 4 s(d,c/3) + 2 s(d,c/6) ] ).

| matrix | c, d | s(d,c), s(d,c/2), s(d,c/3), s(d,c/6) | bracket | psi | (-1)^(c/2) |
| --- | --- | --- | --- | --- | --- |
| A1 | 18, -7 | 2/27, 4/27, -5/18, -1/18 | 1 | -1 | -1 |
| A2 | 18, -5 | -2/27, -4/27, 5/18, 1/18 | -1 | -1 | -1 |
| A3 | 12, 5 | -1/72, -5/18, 1/8, 0 | 0 | 1 | 1 |
| -A4 | 12, -7 | -1/72, -5/18, 1/8, 0 | 0 | 1 | 1 |

(For A4 we use -A4, which has c > 0; psi(-I) = 1.) Finally psi(T) = 1, since r(t+1) = e((4 + 12 - 4 - 12)/24) r(t).
So psi(gamma) = (-1)^(c/2) on the generators, hence on Gamma_0(6).

**(C4) Conclusion.** Let gamma be in Gamma_0(6). By (C2), f~(gamma t) = nu(gamma) (c t + d)^(1/2) f~(t) with a constant
nu(gamma) of modulus 1. By the argument used for e1 in (C2) and for r in (C3), e3 is an eta quotient with
exponents summing to 4 - 2 - 1 = 1, so e3(gamma t) = kappa(gamma) (c t + d)^(1/2) e3(t) with a constant kappa(gamma)
(for each factor, eta(gamma_delta u)/((c t + d)^(1/2) eta(u)), u = delta t, is holomorphic of modulus 1, hence constant). By (3.2)
and (3.3), f~/e3 = Phi r is invariant under gamma (e3 has no zeros); hence (nu(gamma) - kappa(gamma)) f~(t) = 0 for all t.
As f~ is not identically 0, kappa(gamma) = nu(gamma), and h = f~ + 3 e3 satisfies (3.1).   QED

### 3.2 The reduction lemma

For 0 < y < sqrt(3)/2 let gamma = (a b; c d) in SL2(Z) with c >= 1 be such that tau* := gamma tau lies in the standard
fundamental domain (|Re tau*| <= 1/2, |tau*| >= 1). Put y* = Im tau* >= sqrt(3)/2, q* = e(tau*),
j = |c tau + d|^(-1/2) = (y*/y)^(1/4), r2 = e^(-pi sqrt 3) < 0.00434, as in [PHI, section 3].

**Lemma 3.**
 (i)   c odd:            |h(tau)| <= 26 j.
 (ii)  gcd(c,6) = 2:     |h(tau)| <= 5 j.
 (iii) 6 | c:            |h(tau)| <= j ( 4.02 e^(pi y*/12) + 2.85 ).

Proof. Two tools.
(T1) For m | 6 the integer matrix diag(m,1) gamma^(-1) = (m d, -m b; -c, a) has determinant m, and the gcd of its
first column is g_m := gcd(m,c). By the Hermite normal form it equals gamma_m (g_m, l; 0, m/g_m) with gamma_m in
SL2(Z) and an integer l. So m tau = gamma_m(tau_m) with tau_m = (g_m tau* + l)/(m/g_m), Im tau_m = g_m^2 y*/m. As
(Im t)^(1/4) |eta(t)| is invariant under SL2(Z):

    |eta(m tau)| = (Im tau_m/(m y))^(1/4) |eta(tau_m)| = (g_m/m)^(1/2) j |eta(tau_m)|.

(T2) |eta(t)| = e^(-pi Im t/12) |P(e(t))|, and (rho;rho)_oo <= |P(e(t))| <= 1/(rho;rho)_oo for rho = e^(-2 pi Im t).

(i) |f~(tau)| <= 2.49 j by [PHI, Lemma 3]. For e3 there are two cases.
gcd(c,6) = 1: g_3 = g_6 = 1; for m = 1 simply tau = gamma^(-1) tau* and |eta(tau)| = j |eta(tau*)|. By (T1), |e3(tau)| = (1/3)^2 (1/6)^(-1) j
|eta(tau_3)|^4 / ( |eta(tau_6)|^2 |eta(tau*)| ). By (T2) the exponential factors cancel (4/3 - 2/6 - 1 = 0), and
with rho_3 = e^(-2 pi y*/3) <= 0.1631, rho_6 = e^(-pi y*/3) <= 0.4038:

    |e3(tau)| <= (2/3) j / ( (rho_3;rho_3)_oo^4 (rho_6;rho_6)_oo^2 (r2;r2)_oo ) <= 7.82 j.

gcd(c,6) = 3: g_3 = g_6 = 3, Im tau_3 = 3 y*, Im tau_6 = 3 y*/2. The constant is (3/3)^2 (3/6)^(-1) = 2, the
exponential factor is e^(-(pi y*/12)(12 - 3 - 1)) = e^(-2 pi y*/3) <= 0.1631, and the three products are taken at
e^(-6 pi y*), e^(-3 pi y*), r2. This gives |e3(tau)| <= 0.33 j.
In both cases |h(tau)| <= (2.49 + 3 * 7.82) j <= 26 j.

(iii) gamma is in Gamma_0(6), so |h(tau*)| = |c tau + d|^(1/2) |h(tau)| by (3.1), that is |h(tau)| = j |h(tau*)|. By (1.1),
(B1), (B2') with r = r2 (c_f(r2) <= 1.02, c_E3(r2) <= 1.012) and |D(tau*)| <= 2.85:
|h(tau*)| <= e^(pi y*/12) |f(q*) + 3 E3(q*)| + 2.85 <= e^(pi y*/12) (4 + 4.06 r2) + 2.85 <= 4.02 e^(pi y*/12) + 2.85.

(ii) gamma^(-1) has lower-left entry -c, so it lies in Gamma_0(2) and not in Gamma_0(6). By the coset description
in (C3), gamma^(-1) = gamma_6 U T^m with gamma_6 in Gamma_0(6) and m in {0, 1, 2} (the coset Gamma_0(6) U T^m). Put
w := tau* + m. Then tau = gamma^(-1) tau* = gamma_6(U w). By (3.1) and (1.5), and since the moduli of the two automorphy
factors multiply to (Im w/Im tau)^(1/4) = j:

    |h(tau)| = j | f~(w) - e(-1/12) Delta(w) |.

By (1.6), e(-1/12) Delta(w) = e(-w/24) Delta0(w), and the three arguments of P in Delta0 have moduli s, s^2, s^3 with
s := e^(-2 pi y*/3) <= s1 := e^(-pi/sqrt 3) < 0.16304. As in (B2'):

    |Delta0(w) - 1| <= c_Delta s,     c_Delta := (e^(Lambda_2(s1)) - 1)/s1 < 10.4,
    Lambda_2(s) := 4 s/(1-s)^2 + 2 s^2/(1-s^2)^2 + s^3/(1-s^3)^2.

Hence, using only Im w = y* >= sqrt(3)/2 (the imported bounds depend only on the imaginary part):

    | f~(w) - e(-1/12) Delta(w) | <= e^(pi y*/12) ( |f(e(w)) - 1| + |Delta0(w) - 1| ) + |D(w)|
                                  <= 1.02 e^(-23 pi y*/12) + 10.4 e^(-7 pi y*/12) + 2.85 <= 0.01 + 2.13 + 2.85 <= 5.   QED

### 3.3 Minor arcs

**Proposition 3.3.** Let 0 < y <= 0.035 and let x satisfy |x - 1/6| > y and |x + 1/6| > y (distances mod 1). Then

    |4 chi(e(x + i y))| <= y^(-1/2) ( 1.39 e^(pi/(864 y)) + 27.2 ) + 8.

Proof. By (1.1), |4 chi(q)| <= e^(-pi y/12) ( |h(tau)| + |D(tau)| ) <= |h(tau)| + 8 + 1.155 y^(-1/2). We may take
|x| <= 1/2 and apply Lemma 3. Here |c tau + d| >= c y, so j <= (c y)^(-1/2) and y* = y/|c tau + d|^2 <= 1/(c^2 y).
- c odd: 26 j <= 26 y^(-1/2).
- gcd(c,6) = 2: 5 j <= 5 (2y)^(-1/2) <= 3.54 y^(-1/2).
- 6 | c, c >= 12: y* <= 1/(144 y), j <= (12 y)^(-1/2): at most y^(-1/2) (1.17 e^(pi/(1728 y)) + 0.83).
- c = 6: d is prime to 6, so d/6 = +-1/6 mod 1 and |x + d/6| > y. Hence |6 tau + d|^2 = 36 ((x + d/6)^2 + y^2) > 72 y^2,
  j <= (72 y^2)^(-1/4) <= 0.3433 y^(-1/2) and y* < 1/(72 y): at most y^(-1/2) (1.39 e^(pi/(864 y)) + 0.98).
In every case |h(tau)| <= y^(-1/2) (1.39 e^(pi/(864 y)) + 26). Add 1.155 y^(-1/2) + 8.   QED

## 4. The coefficient formula

For n >= 1 let a = pi^2/216, N = n - 1/24, X = 2 sqrt(a N) = pi sqrt(24n-1)/36, beta = sqrt(a/N) = pi^2/(108 X)
= pi/(3 sqrt(24n-1)) and y = beta/(2 pi). Then a/beta = N beta = X/2 and n beta = X/2 + beta/24. For every n >= 1:
sqrt(2) beta <= sqrt(2) pi/(3 sqrt 23) < 0.3089 and y < 0.0348.

**Lemma 4 (Bessel extraction, [PHI, Lemma 4]).** For a, N > 0 with X = 2 sqrt(a N) and beta = sqrt(a/N) let
P := (1/(2 pi i)) Int_{beta - i beta}^{beta + i beta} z^(-1/2) exp(a/z + N z) dz. Then P is real and

    | P - beta^(1/2) I_{-1/2}(X) | <= beta^(1/2) (16/(7 pi)) e^(3X/4)/X.

([PHI] states this for a = pi^2/96; the proof there uses only a/beta = N beta = X/2.)

**Proof of the first part of Theorem 2.** By Cauchy's formula on the circle |q| = e^(-beta),

    4 chi_n = Int_{-1/2}^{1/2} 4 chi(e(x + i y)) e(-n(x + i y)) dx,        |e(-n(x + i y))| = e^(n beta).

Major arc |x + 1/6| <= y. Put z = beta - i theta with theta = 2 pi (x + 1/6), |theta| <= beta. Then tau = -1/6 + i z/(2 pi),
q = e(-1/6) e^(-z), e(-n tau) = e(n/6) e^(n z), beta <= |z| <= sqrt(2) beta <= 0.31 and |arg z| <= pi/4, so z is in S6.
By Proposition 2, replacing 4 chi by 4 K6 mu6(z) changes the integral over this arc by at most
2 y * 12.5 beta^(-1/2) e^(n beta) = (12.5/pi) beta^(1/2) e^(n beta). Since mu6(z) e^(n z) = z^(-1/2) exp(a/z + N z) and
dx = -dz/(2 pi i), the model integral is 4 K6 e(n/6) P.
The arc |x - 1/6| <= y gives, in the same way, the complex conjugate 4 conj(K6) e(-n/6) P (P is real) with
the same error. The two model terms sum to

    8 Re( K6 e(n/6) ) P = 8 sqrt(pi/3) cos(pi n/3 - 5 pi/18) P.

By Lemma 4, replacing P by beta^(1/2) I_{-1/2}(X) costs at most 8 sqrt(pi/3) (16/(7 pi)) beta^(1/2) e^(3X/4)/X
<= 5.96 beta^(1/2) e^(3X/4)/X.
Minor arcs. The rest has length less than 1, and by Proposition 3.3 (y <= 0.035), with y^(-1/2) = sqrt(2 pi/beta) and
pi/(864 y) = pi^2/(432 beta) = X/4, the integrand is at most ( sqrt(2 pi/beta) (1.39 e^(X/4) + 27.2) + 8 ) e^(n beta).
Altogether | 4 chi_n - 8 sqrt(pi/3) cos(pi n/3 - 5 pi/18) beta^(1/2) I_{-1/2}(X) | <= 4 Err(n). Divide by 4 and use
2 sqrt(pi/3) beta^(1/2) = (2 pi/3) (24n-1)^(-1/4).   QED

## 5. The sign law

**Proof of the second part of Theorem 2.** n >= 7091 holds if and only if X >= 36, because
(1296/pi)^2 < 170182 and 24 * 7091 - 1 = 170183, 24 * 7090 - 1 = 170159. Let X >= 36; then beta <= pi^2/3888 < 0.00254.
For every n, |cos(pi n/3 - 5 pi/18)| >= cos(7 pi/18) > 0.34202. Divide both sides by (1/4) beta^(-1/2) e^(3X/4) and use
cosh X >= e^X/2, beta = pi^2/(108 X):

    4 |Main(n)| / (beta^(-1/2) e^(3X/4)) >= 8 sqrt(pi/3) * 0.34202 * beta sqrt(2/(pi X)) e^(X/4)/2 >= 0.10207 X^(-3/2) e^(X/4),
    4 Err(n) / (beta^(-1/2) e^(3X/4))  = 5.96 beta/X + e^(beta/24) [ (25/pi) beta e^(-X/4) + sqrt(2 pi) (1.39 + 27.2 e^(-X/4))
                                        + 8 beta^(1/2) e^(-X/4) ] <= 3.50.

X^(-3/2) e^(X/4) is increasing for X > 6 and equals e^9/216 > 37.51 at X = 36. So the first quantity is at least
3.82 > 3.50.   QED

**Proof of Theorem 1.** For n >= 7091, chi_n has the sign of Main(n) by Theorem 2, that is the sign of
cos(pi n/3 - 5 pi/18): positive for n = 0, 1, 2 (mod 6), negative for n = 3, 4, 5 (mod 6); in particular chi_n is
not 0. For n <= 7090 the integers chi_n are computed exactly from the defining series (chi_exact.py): the signs
are as stated, and chi_n = 0 exactly for the 21 listed values.   QED

## Appendix. Computations

Python 3 with mpmath. Only chi_exact.py is part of the proof; the others are tests of the formulas above.

| program | what it checks | result |
| --- | --- | --- |
| chi_exact.py | exact chi_n from the defining series (integers); Watson's identity | to n = 100000: zeros exactly the 21 listed; no sign violation; Watson's identity exact for n <= 3000 |
| chi_exact2.py | the same by a second, different method | agrees for all n <= 20000 |
| check_chi_section1.py | (1.1) to (1.7) | hold to 1e-37 at five points tau and four points z |
| check_chi_section2.py | (1.7), (B1), (B2'), T1-T3, Proposition 2 | identity to 1e-28; true constant 1.23 (bound 12.5) |
| check_chi_section3.py | the table of (C3) in exact rational arithmetic; (3.1)-(3.3); Lemma 3 | psi = (-1)^(c/2) exactly for all 772 pairs (c,d) with 6 \| c <= 120; identities to 5e-35; worst ratios 0.17, 0.28, 0.89 |
| check_chi_section4_5.py | Proposition 3.3, Theorem 2 against the exact chi_n, the threshold | worst ratio 0.14; \|chi_n - Main\|/Err <= 0.0098 for all 1 <= n <= 100000; Err < \|Main\| for all n in [7091, 100000] |

Numerically Err(n) < |Main(n)| holds permanently from n = 6918, so the proved threshold 7091 is close to what
these constants allow.

Source note. Watson's identity of section 1.2 was read in the form 4 chi(q) - f(q) = 3 theta_4^2(0,q^3) Prod_{r>0} (1-q^r)^(-1)
in a secondary source (the list of third-order relations in the Wikipedia article "Mock modular form"), not in
[W] itself.

## References

[AL] G. E. Andrews, R. Lewis, The ranks and cranks of partitions moduli 2, 3, and 4, J. Number Theory 85 (2000),
     74-84.
[B]  K. Bringmann, Asymptotics for rank partition functions, Trans. Amer. Math. Soc. 361 (2009), no. 7.
[DLMF] NIST Digital Library of Mathematical Functions, https://dlmf.nist.gov/, formulas 27.14.11 and 27.14.14.
[GD] M. Ghosh Dastidar, Sign laws and mock theta functions, arXiv:2606.31606.
[PHI] PROOF.md in this repository: The signs of the coefficients of Ramanujan's third-order mock theta
     function phi(q).
[W]  G. N. Watson, The final problem: an account of the mock theta functions, J. London Math. Soc. 11 (1936),
     55-80.
