# jfunction

Computing isolated coefficients c(n) of the modular invariant

    j(τ) = 1/q + 744 + 196884 q + 21493760 q² + …

Created to answer https://mathoverflow.net/q/377061.

Paper: *Computing isolated coefficients of the j-function*,
https://arxiv.org/abs/2011.14671 (first version) and [`paper/`](paper/)
(revised version).

## Programs

* `jseries.c`: the power series (over Z, or modulo word-size primes and
  the CRT) and the hybrid numerical-modular method: the high digits of
  c(n) from the Petersson–Rademacher series, the low digits from the
  congruences for 2, 3, 5, 7 or from a power series modulo a prime of
  about 10 bits.  Time n^(1+o(1)); memory n^(1/2+o(1)) when a congruence
  applies (n divisible by 2, 3, …), otherwise O(n) for the power series.
  With `-s Q`, the terms whose Kloosterman sums are expensive (a prime
  factor p > Q of k, p ∤ n, p ∥ k) are bounded instead of computed,
  whenever the bound fits in the error budget; this reduces the cost of
  the series by up to a factor of two.
* `jcoeff.c`: Kaneko's formula

      n c(n) = Σ_{r∈Z} t(n − r²) + Σ_{r≥1 odd} ((−1)ⁿ t(4n − r²) − t(16n − r²)),

  with the traces t(d) of j − 744 over the quadratic forms of discriminant
  −d evaluated numerically in ball arithmetic (the singular moduli and the
  tails of their q-series, with a rigorous truncation bound; nothing
  depends on the accuracy of the C library's math functions).  c(n) for
  every n in time
  n^(1+o(1)) and memory O(√n log n) bits, with no residue and no
  truncation bound; multithreaded.

## Build and use

Requires [FLINT](https://flintlib.org) 3.x with GMP and MPFR; `jcoeff`
uses the `mp_real` and `dfloat` modules of the development version
(3.7-dev).

    make FLINT=/path/to/flint
    make FLINT=/path/to/flint check

    ./jseries 1000000000 -v            # special n: congruence + series
    ./jseries 10000019 -s 30 -v        # general n: power series mod p + series
    ./jcoeff 100000007 -t 2 -m 1000000007

`jseries n [-a hybrid|ps|psz] [-b bits] [-s Q] [-N N -Q Q] [-m p] [-c] [-v] [-q]`;
`jcoeff n [-t threads] [-m p] [-c] [-q]`.  `-c` checks against the power
series over Z (small n), `-m p` prints c(n) mod p, `-v` prints statistics.

The test suite (`test/check.sh`) checks the Kloosterman sums against
direct summation, both programs against the power series for small n, and
both against the stored values in `data/` up to n = 10⁶ + 3.

## Timings

Two cores of a cloud VM (Intel Xeon, 2.1 GHz, 7 GB), FLINT 3.7-dev; see
the paper for more.

| n | jseries (hybrid, 1 thread) | jcoeff (Kaneko, 2 threads) |
|---|---|---|
| 10⁸ | 3.7 s, 31 MB | — |
| 10⁹ | 34 s, 34 MB | 3057 s, 39 MB |
| 10⁷ + 19 | 3.8 s, 860 MB | 9.0 s, 48 MB |
| 10⁸ + 7 | more than 7 GB | 148 s, 39 MB |

## Data

* `data/` - some interesting coefficients in the Fourier series of j(τ)
  (`j_n.txt` holds c(n) in decimal).
* `paper/` - the paper.

## Earlier version

The 2020 version of `jseries.c` (FLINT 2 and Arb) is in the git history
(commit d5302a3).

