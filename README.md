# Sign law for Ramanujan's third-order mock theta function phi(q)

Let

    phi(q) = Sum_{n>=0} q^(n^2) / ((1+q^2)(1+q^4)...(1+q^(2n))) = Sum_{n>=0} phi_n q^n      (OEIS A053250).

**Theorem.** phi_n > 0 if n = 0 or 1 (mod 4), and phi_n < 0 if n = 2 or 3 (mod 4), for every n >= 0, with
exactly four exceptions: phi_n = 0 for n = 2, 8, 10, 26.

This was stated as a conjecture by M. Ghosh Dastidar (arXiv:2606.31606, section 8). The proof is in
[PROOF.md](PROOF.md).

## How the proof works

- Watson's identity: 2 phi(-q) = f(q) + (q;q)^3/(q^2;q^2)^2, where f is the third-order mock theta function.
- Zwegers' completion makes f modular. The circle method with explicit constants then gives

      | phi_n - Main(n) | <= Err(n)   for every n >= 1,      Err(n) < |Main(n)|   for every n >= 2491,

  where Main(n) = 2 pi kappa_n (24n-1)^(-1/4) I_{-1/2}(pi sqrt(24n-1)/24) and
  kappa_n = cos(pi n/2 - 3 pi/8)/2 has the stated sign.
- The n <= 2490 are checked by exact integer computation.

## Status

The proof has not been refereed. Every formula in it was tested numerically, and the text was checked twice
by an independent AI review. Two things a reader should know:

- Zwegers' theorem is cited from his 2001 paper but was read in the form quoted in full by Garvan and
  Mukhopadhyay (arXiv:2510.21157), who also give a second proof of it.
- Two papers print the completion of omega(q) with one sign reversed. Appendix A of the proof shows which
  sign follows from Zwegers' statement.

Corrections are welcome (open an issue).

## Programs

Python 3 with `mpmath`. Run each from this folder, for example `python phi_exact.py`.
Only `phi_exact.py` is part of the proof; the others are tests.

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

## Licence

MIT. Claude (Anthropic) was used as assistant.
