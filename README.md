# Sign laws for Ramanujan's third-order mock theta functions phi(q) and chi(q)

Two proofs: [PROOF.md](PROOF.md) for phi(q) and [PROOF_CHI.md](PROOF_CHI.md) for chi(q). The second builds on the
first.

## phi(q)

Let phi_n be the coefficients (OEIS A053250) of

    phi(q) = Sum_{n>=0} q^(n^2) / ((1+q^2)(1+q^4)...(1+q^(2n))) = Sum_{n>=0} phi_n q^n.

**Theorem.** phi_n > 0 if n = 0 or 1 (mod 4), and phi_n < 0 if n = 2 or 3 (mod 4), for every n >= 0, with
exactly four exceptions: phi_n = 0 for n = 2, 8, 10, 26.

**This theorem is not new.** It is Theorem 2 of G. E. Andrews and R. Lewis, The ranks and cranks of partitions
moduli 2, 3, and 4, J. Number Theory 85 (2000), 74-84: phi_n = N(0,4,n) - N(2,4,n), where N(r,m,n) is the number
of partitions of n with rank congruent to r modulo m, and they prove the sign law by an elementary argument.
It was stated again as a conjecture by M. Ghosh Dastidar (arXiv:2606.31606, section 8). We learned of the
Andrews-Lewis theorem only after writing our proof. [PROOF.md](PROOF.md) gives a second, analytic proof, and an
asymptotic formula for phi_n with an explicit error bound.

### How the proof works

- Watson's identity: 2 phi(-q) = f(q) + (q;q)^3/(q^2;q^2)^2, where f is the third-order mock theta function.
- Zwegers' completion makes f modular. The circle method with explicit constants then gives

      | phi_n - Main(n) | <= Err(n)   for every n >= 1,      Err(n) < |Main(n)|   for every n >= 2491,

  where Main(n) = 2 pi kappa_n (24n-1)^(-1/4) I_{-1/2}(pi sqrt(24n-1)/24) and
  kappa_n = cos(pi n/2 - 3 pi/8)/2 has the stated sign.
- The n <= 2490 are checked by exact integer computation.

## chi(q)

Let chi_n be the coefficients (OEIS A053252) of

    chi(q) = Sum_{n>=0} q^(n^2) / ((1-q+q^2)(1-q^2+q^4)...(1-q^n+q^(2n)))
           = Sum_{n>=0} chi_n q^n.

**Theorem.** chi_n > 0 if n = 0, 1 or 2 (mod 6), and chi_n < 0 if n = 3, 4 or 5 (mod 6), for every n >= 0, with
exactly 21 exceptions: chi_n = 0 for n = 3, 4, 5, 8, 9, 11, 16, 17, 18, 20, 21, 23, 27, 32, 35, 41, 44, 47, 68, 71, 80.

The weak form (chi_n >= 0, resp. <= 0) was stated as a conjecture in the same paper (arXiv:2606.31606,
section 8). The proof is in [PROOF_CHI.md](PROOF_CHI.md).

In terms of partition ranks, chi_n = N(0,6,n) + N(1,6,n) - N(2,6,n) - N(3,6,n). We did not find this sign law in
the literature on rank differences, but our search was not complete; if you know a reference, please open an
issue.

### How the proof works

- Watson's identity: 4 chi(q) = f(q) + 3 (q^3;q^3)^4/((q^6;q^6)^2 (q;q)).
- After Zwegers' completion of f, the right-hand side transforms like a modular form of weight 1/2 on
  Gamma_0(6). This is proved on explicit generators of Gamma_0(6) with exact Dedekind sums.
- The circle method with explicit constants then gives

      | chi_n - Main(n) | <= Err(n)   for every n >= 1,      Err(n) < |Main(n)|   for every n >= 7091,

  where Main(n) = (2 pi/3) cos(pi n/3 - 5 pi/18) (24n-1)^(-1/4) I_{-1/2}(pi sqrt(24n-1)/36).
- The n <= 7090 are checked by exact integer computation.

## Status

Neither proof has been refereed. Every formula in them was tested numerically, and each text was checked
twice by an independent AI review. Four things a reader should know:

- The sign law for phi(q) is a theorem of Andrews and Lewis (2000); see above. For chi(q) we found no earlier
  proof, but cannot exclude one.
- Zwegers' theorem is cited from his 2001 paper but was read in the form quoted in full by Garvan and
  Mukhopadhyay (arXiv:2510.21157), who also give a second proof of it.
- Two papers print the completion of omega(q) with one sign reversed. Appendix A of PROOF.md shows which
  sign follows from Zwegers' statement.
- Watson's identity for chi(q) was read in a secondary source, not in Watson's 1936 paper. It is verified
  exactly for n <= 3000 by `chi_exact.py`.

Corrections are welcome (open an issue).

## Programs

Python 3 with `mpmath`. Run each from this folder, for example `python phi_exact.py`.
Only `phi_exact.py` and `chi_exact.py` are part of the proofs; the others are tests.

| Program | What it does | Run time |
| --- | --- | --- |
| `phi_exact.py` | exact phi_n for n <= 100000: zeros and signs | 5 s |
| `phi_exact2.py` | the same by a second method (n <= 20000), compared with the first | 1 s |
| `check_watson.py` | Watson's identity, exact, n <= 3000 | 2 s |
| `mock_theta.py` | the transformation law (1.3) at four points; functions used by the other checks | 1 s |
| `check_law_variants.py` | the four sign choices for the completion of omega | 1 s |
| `check_zwegers.py` | Appendix A: Zwegers' period integrals against the error-function sums | 6 s |
| `check_section2.py` | identities and bounds of section 2 (major arcs) | 11 s |
| `check_section3.py` | Lemma 3 and Proposition 3 (all other arcs) | 1 min |
| `check_section4_5.py` | Lemma 4, Theorem 2 against the exact phi_n for all n <= 100000, and the threshold 2491 | 40 s |
| `chi_exact.py` | exact chi_n for n <= 100000: zeros and signs; Watson's identity for chi, n <= 3000 | 10 s |
| `chi_exact2.py` | the same by a second method (n <= 20000), compared with the first | 2 s |
| `chi_lib.py` | functions used by the chi checks | - |
| `check_chi_section1.py` | identities of section 1 of PROOF_CHI.md | 2 s |
| `check_chi_section2.py` | identities and bounds of section 2 (major arcs) | 11 s |
| `check_chi_section3.py` | the multiplier on Gamma_0(6) (exact Dedekind sums) and Lemma 3 | 35 s |
| `check_chi_section4_5.py` | minor arcs, Theorem 2 against the exact chi_n for all n <= 100000, and the threshold 7091 | 35 s |

## Licence

MIT. Claude (Anthropic) was used as assistant.
