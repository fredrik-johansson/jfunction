# Response to the referee

We thank the referee for the careful report.  The paper has been revised
substantially; besides the points below, it now contains a second method,
an evaluation of Kaneko's formula for c_n in terms of traces of singular
moduli (Section 5), which computes c_n for every n in time n^{1+o(1)} and
memory n^{1/2+o(1)}, with no residue and no truncation bound.  This removes
the main limitation of the hybrid method (n^{1+o(1)} memory for n of
general form) and answers the remark that the paper was mathematically
too straightforward in a different way from the one the referee suggested
(see point 3).

**1. Kloosterman sums must be explicitly defined.**
Done (Definition 3.1), together with the twisted multiplicativity, the
evaluation at prime powers (the sum is −1 or 0 when p | n, and given by a
closed formula for odd p^e, e ≥ 2, p ∤ n), and the way the remaining sums
modulo primes are computed.

**2. Skipping the terms with a large prime factor P(k) > Q.**
Implemented and measured (Section 4.2, Lemma 4.1, Table 2).  We use a
variant of the suggestion in which the decision is made term by term: a
term whose Kloosterman sum is expensive (a prime p > Q with p ∤ n,
p ∥ k) is replaced by the bound of Lemma 4.1, which uses the Weil bound
for the prime factor and the exact value of the cheap cofactor, whenever
that bound is below a fixed share M/(4K_1) of the error budget.  The
summation then continues until the skipped terms plus the tail bound
(3) are below M/2; in practice it stops at essentially the same k as
before.  This reduces the cost of the Kloosterman sums by a factor 3 to 5
and the cost of the series by a factor 1.4 to 2.  As the referee
expected, the total saving is modest when the residue comes from a power
series (about 15% at n = 10^7 + 19), because the power series then
dominates; the Bessel functions dominate the series afterwards.

**3. [15] is for mn > 0; Kiral's paper is the relevant one.**
We agree, and Section 3.2 now discusses this.  Kiral's bound for
Σ_{ℓ ≤ X} S(m,−n;ℓ)/ℓ has the term X^ε (mn)^{1/4+ε}; with mn = n and the
relevant range X ≍ √n this is n^{1/4+ε} ≍ X^{1/2+2ε}, which is what the
Weil bound gives for the sum of absolute values, so it yields nothing
beyond the trivial estimate here.  Moreover all bounds of this kind have
inexplicit implied constants; explicit versions exist only in other
settings (e.g. half-integral weight, used for the smallest parts function),
and we know of none for S(m,−n;k) uniform in n.  We have therefore not
been able to derive and use cancellation between Kloosterman sums, and we
state an explicit bound of Linnik–Selberg type for Σ S(n,−1;k)/k, uniform
in n, as the first open problem in Section 8; such a bound would make the
Petersson–Rademacher series usable without a residue.

**Other changes.**  The code has been ported to FLINT 3 (where Arb is now
included) and made available with tests; all timings were redone on one
machine; the Kloosterman sums are much cheaper than in the first version
(prime powers by closed formulas, prime moduli by counting residues), the
choice of the residue modulus is documented (Table 1), and the
computations include c_n for n = 10^8 + 7 and 10^9 by Kaneko's formula,
checked against the values computed by the hybrid method.
