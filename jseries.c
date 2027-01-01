/*
    jseries: isolated coefficients c(n) of

        j(tau) = 1/q + 744 + sum_{n >= 1} c(n) q^n

    by the power series (over Z or modulo primes) or by the hybrid
    numerical-modular algorithm: a residue r = c(n) mod M from congruences
    (or a power series modulo a prime) together with the
    Petersson-Rademacher series

        c(n) = (2 pi / sqrt(n)) sum_{k >= 1} S(n, -1; k)/k I_1(4 pi sqrt(n)/k),

    summed until the truncation error is below M/2.

    Optionally (referee's suggestion) the terms k > N whose largest prime
    factor exceeds Q are not computed but bounded, term by term, with the
    Weil bound for the prime part; the summation then continues past the
    usual cutoff until the skipped terms plus the tail bound are below M/2.

    Requires FLINT 3.x (with arb).
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "flint/flint.h"
#include "flint/ulong_extras.h"
#include "flint/fmpz.h"
#include "flint/fmpq.h"
#include "flint/fmpz_vec.h"
#include "flint/fmpz_poly.h"
#include "flint/nmod_vec.h"
#include "flint/nmod_poly.h"
#include "flint/arb.h"
#include "flint/acb.h"
#include "flint/arb_hypgeom.h"

static double
now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* ---------------------------------------------------------------------- */
/* Power series                                                           */
/* ---------------------------------------------------------------------- */

/* the first N coefficients of prod (1 - q^k)^4 = P R, with the pentagonal
   series P and Jacobi's series R = sum (-1)^k (2k+1) q^{k(k+1)/2} */
static void
_eta_four(nn_ptr c, slong N, nmod_t mod)
{
    slong k1, n1, k2, n2;
    ulong v, two;

    _nmod_vec_zero(c, N);
    two = 2 % mod.n;

    /* the terms of P with exponent k(3k-1)/2, k >= 0, times R */
    for (k1 = 0, n1 = 0; n1 < N; n1 += 3 * k1 + 1, k1++)
    {
        for (k2 = 0, n2 = 0, v = 1 % mod.n; n1 + n2 < N; )
        {
            if ((k1 + k2) % 2)
                c[n1 + n2] = nmod_sub(c[n1 + n2], v, mod);
            else
                c[n1 + n2] = nmod_add(c[n1 + n2], v, mod);

            n2 += k2 + 1;
            k2++;
            v = nmod_add(v, two, mod);
        }
    }

    /* the terms with exponent k(3k+1)/2, k >= 1, times R */
    for (k1 = 1, n1 = 2; n1 < N; n1 += 3 * k1 + 2, k1++)
    {
        for (k2 = 0, n2 = 0, v = 1 % mod.n; n1 + n2 < N; )
        {
            if ((k1 + k2) % 2)
                c[n1 + n2] = nmod_sub(c[n1 + n2], v, mod);
            else
                c[n1 + n2] = nmod_add(c[n1 + n2], v, mod);

            n2 += k2 + 1;
            k2++;
            v = nmod_add(v, two, mod);
        }
    }
}

/* the coefficients of q j(tau) = (E4 / phi^8)^3 modulo mod.n, phi = prod (1 - q^k);
   a[i] = c(i - 1).  With last_only, only a[len - 1] is computed. */
void
_nmod_poly_j_series(nn_ptr a, slong len, int last_only, nmod_t mod)
{
    nn_ptr t, u;
    slong i, j;
    ulong d, d2, d3;

    t = _nmod_vec_init(len);

    /* t = phi^-8 */
    _eta_four(t, len, mod);
    _nmod_poly_mullow(a, t, len, t, len, len, mod);
    _nmod_poly_inv_series(t, a, len, len, mod);

    /* a = E4 */
    _nmod_vec_zero(a, len);
    for (i = 1; i < len; i++)
    {
        d = ((ulong) i) % mod.n;
        d2 = nmod_mul(d, d, mod);
        d3 = nmod_mul(d2, d, mod);

        for (j = i; j < len; j += i)
            a[j] = nmod_add(a[j], d3, mod);
    }
    a[0] = 1 % mod.n;
    _nmod_vec_scalar_mul_nmod(a + 1, a + 1, len - 1, 240 % mod.n, mod);

    u = _nmod_vec_init(len);

    /* u = E4 phi^-8 */
    _nmod_poly_mullow(u, t, len, a, len, len, mod);

    /* t = u^2 */
    _nmod_poly_mullow(t, u, len, u, len, len, mod);

    /* a = u^3 */
    if (last_only)
    {
        dot_params_t params = _nmod_vec_dot_params(len, mod);
        a[len - 1] = _nmod_vec_dot_rev(t, u, len, mod, params);
    }
    else
    {
        _nmod_poly_mullow(a, t, len, u, len, len, mod);
    }

    _nmod_vec_clear(t);
    _nmod_vec_clear(u);
}

/* the same over Z */
void
_fmpz_poly_j_series(fmpz * a, slong len, int last_only)
{
    fmpz * t, * u;
    slong i, j;
    fmpz_t d;

    t = _fmpz_vec_init(len);
    fmpz_init(d);

    /* t = phi^-8 */
    _fmpz_poly_eta_qexp(t, 4, len);
    _fmpz_poly_mullow(a, t, len, t, len, len);
    _fmpz_poly_inv_series(t, a, len, len);

    /* a = E4 */
    _fmpz_vec_zero(a, len);
    for (i = 1; i < len; i++)
    {
        fmpz_set_ui(d, i);
        fmpz_pow_ui(d, d, 3);
        for (j = i; j < len; j += i)
            fmpz_add(a + j, a + j, d);
    }
    fmpz_one(a + 0);
    _fmpz_vec_scalar_mul_ui(a + 1, a + 1, len - 1, 240);

    u = _fmpz_vec_init(len);

    _fmpz_poly_mullow(u, t, len, a, len, len);
    _fmpz_poly_mullow(t, u, len, u, len, len);

    if (last_only)
    {
        fmpz_zero(d);
        for (i = 0; i < len; i++)
            fmpz_addmul(d, t + i, u + len - 1 - i);
        fmpz_set(a + len - 1, d);
    }
    else
    {
        _fmpz_poly_mullow(a, t, len, u, len, len);
    }

    _fmpz_vec_clear(t, len);
    _fmpz_vec_clear(u, len);
    fmpz_clear(d);
}

/* an upper bound for the number of bits of c(n), n >= 1:
   c(n) < e^{4 pi sqrt(n)} and 4 pi / log 2 = 18.1294405673... */
static slong
cn_size_bits(ulong n)
{
    return (slong) (18.129440567309 * sqrt((double) n)) + 2;
}

/* c(n) over Z by the power series modulo word-size primes and the CRT */
void
jcoeff_ps_multi_mod(fmpz_t res, ulong n)
{
    slong bits = cn_size_bits(n) + 1;
    nn_ptr t;
    ulong p;
    fmpz_t mod;
    nmod_t nmod;

    t = _nmod_vec_init(n + 2);
    fmpz_init(mod);
    fmpz_zero(res);
    fmpz_one(mod);
    p = UWORD(1) << (FLINT_BITS - 1);

    while (fmpz_bits(mod) <= bits)
    {
        p = n_nextprime(p, 1);
        nmod_init(&nmod, p);
        _nmod_poly_j_series(t, n + 2, 1, nmod);
        fmpz_CRT_ui(res, res, mod, t[n + 1], p, 0);
        fmpz_mul_ui(mod, mod, p);
    }

    fmpz_clear(mod);
    _nmod_vec_clear(t);
}

/* c(n) over Z by one power series over Z */
void
jcoeff_ps_fmpz(fmpz_t res, ulong n)
{
    fmpz * t = _fmpz_vec_init(n + 2);
    _fmpz_poly_j_series(t, n + 2, 1);
    fmpz_set(res, t + n + 1);
    _fmpz_vec_clear(t, n + 2);
}

/* ---------------------------------------------------------------------- */
/* Kloosterman sums                                                       */
/* ---------------------------------------------------------------------- */

/*
    S(a, b; m) = sum_{x mod m, gcd(x, m) = 1} e((a x + b x^-1)/m), real.

    By the twisted multiplicativity
        S(a, b; m1 m2) = S(a u, b u; m1) S(a v, b v; m2),
        u = m2^-1 mod m1, v = m1^-1 mod m2,
    it is a product over the prime powers p^e || m, and for these:

    * p | a, p does not divide b (the case of S(n, -1; k) with p | n):
      S = -1 for e = 1 (a Ramanujan sum) and S = 0 for e >= 2 (replace x by
      x (1 + p^(e-1) t): the sum over t of e(-b x^-1 t / p) vanishes).
    * p odd, p does not divide ab, e >= 2 (Salie):
        S = p^(e/2) sum_{y^2 = ab mod p^e} (y/p^e) eps_{p^e} e(2y/p^e),
      eps = 1 or i according as p^e = 1 or 3 mod 4; so S = 0 if ab is not
      a square mod p, and otherwise, with y one of the two roots,
        e even:            2 p^(e/2) cos(4 pi y/p^e),
        e odd, p = 1 (4):  2 (y/p) p^(e/2) cos(4 pi y/p^e),
        e odd, p = 3 (4): -2 (y/p) p^(e/2) sin(4 pi y/p^e).
    * otherwise (e = 1, or p = 2): summed directly.

    The direct sum counts x by the value of a x + b x^-1 mod m with integer
    arithmetic, so that it costs m word operations and about m/2 products
    of roots of unity at the working precision (the powers of e(1/m) are
    formed by repeated multiplication, whose error grows linearly).
*/

typedef struct
{
    slong nterms_direct;   /* prime power moduli summed directly */
    double cost_direct;    /* the sum of those moduli */
}
kloos_stats_t;

static kloos_stats_t KS;

static int * kl_count = NULL;
static ulong * kl_inv = NULL;
static slong kl_alloc = 0;

static void
kl_reserve(slong m)
{
    if (m > kl_alloc)
    {
        kl_alloc = FLINT_MAX(m, 2 * kl_alloc);
        kl_count = flint_realloc(kl_count, kl_alloc * sizeof(int));
        kl_inv = flint_realloc(kl_inv, kl_alloc * sizeof(ulong));
    }
}

/* S(a, b; m) by direct summation, m >= 1 */
static void
kloosterman_direct(arb_t res, ulong a, ulong b, ulong m, slong prec)
{
    ulong x, y, r, half;
    slong wp;
    acb_t z, w;
    arb_t t;
    nmod_t mod;

    if (m == 1)
    {
        arb_one(res);
        return;
    }

    KS.nterms_direct++;
    KS.cost_direct += m;

    nmod_init(&mod, m);
    a %= m;
    b %= m;
    kl_reserve(m);
    memset(kl_count, 0, m * sizeof(int));

    if (n_is_prime(m))
    {
        /* inverses by inv(x) = -(m div x) inv(m mod x) */
        kl_inv[1] = 1;
        for (x = 2; x < m; x++)
            kl_inv[x] = nmod_mul(m - m / x, kl_inv[m % x], mod);
        for (x = 1; x < m; x++)
        {
            r = nmod_add(nmod_mul(a, x, mod), nmod_mul(b, kl_inv[x], mod), mod);
            kl_count[r]++;
        }
    }
    else
    {
        for (x = 1; x < m; x++)
        {
            if (n_gcd(m, x) != 1)
                continue;
            y = n_invmod(x, m);
            r = nmod_add(nmod_mul(a, x, mod), nmod_mul(b, y, mod), mod);
            kl_count[r]++;
        }
    }

    /* S = N_0 + sum_{1 <= r <= m/2} (N_r + N_{m-r}) cos(2 pi r/m), the r = m/2
       term counted once */
    wp = prec + 2 * FLINT_BIT_COUNT(m) + 10;
    acb_init(z);
    acb_init(w);
    arb_init(t);
    {
        fmpq_t f;
        fmpq_init(f);
        fmpq_set_si(f, 2, m);
        arb_sin_cos_pi_fmpq(acb_imagref(z), acb_realref(z), f, wp);
        fmpq_clear(f);
    }
    acb_one(w);
    arb_set_si(res, kl_count[0]);
    half = m / 2;
    for (r = 1; r <= half; r++)
    {
        slong c;
        acb_mul(w, w, z, wp);
        c = kl_count[r];
        if (2 * r != m)
            c += kl_count[m - r];
        if (c != 0)
        {
            arb_mul_si(t, acb_realref(w), c, wp);
            arb_add(res, res, t, wp);
        }
    }
    arb_set_round(res, res, prec);

    acb_clear(z);
    acb_clear(w);
    arb_clear(t);
}

/* S(a, b; p^e) for one prime power q = p^e */
static void
kloosterman_prime_power(arb_t res, ulong a, ulong b, ulong p, ulong e, ulong q, slong prec)
{
    ulong ab;
    a %= q;
    b %= q;

    if (b % p == 0 && a % p != 0)
    {
        ulong s = a; a = b; b = s;          /* S(a, b) = S(b, a) */
    }

    if (a % p == 0 && b % p != 0)
    {
        if (e == 1)
            arb_set_si(res, -1);
        else
            arb_zero(res);
        return;
    }

    if (p != 2 && e >= 2 && (a % p) != 0 && (b % p) != 0)
    {
        ulong * roots;
        slong nr;
        fmpq_t f;
        arb_t s, c;

        ab = n_mulmod2_preinv(a, b, q, n_preinvert_limb(q));
        nr = n_sqrtmod_primepow(&roots, ab, p, e);
        if (nr == 0)
        {
            arb_zero(res);
            flint_free(roots);
            return;
        }
        {
            ulong y = roots[0];
            int leg = (e % 2 == 1) ? n_jacobi((slong) (y % p), p) : 1;
            fmpq_init(f);
            arb_init(s);
            arb_init(c);
            /* 4 pi y / q = pi (4y/q) */
            fmpz_set_ui(fmpq_numref(f), 4 * (y % q));
            fmpz_set_ui(fmpq_denref(f), q);
            fmpq_canonicalise(f);
            arb_sin_cos_pi_fmpq(s, c, f, prec + 10);
            /* p^(e/2) */
            arb_set_ui(res, p);
            arb_sqrt(res, res, prec + 10);
            arb_pow_ui(res, res, e, prec + 10);
            if (e % 2 == 0 || p % 4 == 1)
                arb_mul(res, res, c, prec);
            else
            {
                arb_mul(res, res, s, prec);
                arb_neg(res, res);
            }
            arb_mul_si(res, res, 2 * leg, prec);
            fmpq_clear(f);
            arb_clear(s);
            arb_clear(c);
        }
        flint_free(roots);
        return;
    }

    kloosterman_direct(res, a, b, q, prec);
}

/* S(a, b; m) by the factorisation of m */
void
kloosterman_sum(arb_t res, ulong a, ulong b, ulong m, slong prec)
{
    n_factor_t fac;
    ulong m1, m2, u, v, p, e;
    slong i;
    arb_t t;

    if (m == 1)
    {
        arb_one(res);
        return;
    }

    arb_init(t);
    n_factor_init(&fac);
    n_factor(&fac, m, 1);

    arb_one(res);
    a %= m;
    b %= m;

    for (i = 0; i < fac.num; i++)
    {
        p = fac.p[i];
        e = fac.exp[i];
        m1 = n_pow(p, e);
        m2 = m / m1;

        u = n_invmod(m2 % m1, m1);
        v = (m2 == 1) ? 0 : n_invmod(m1 % m2, m2);

        kloosterman_prime_power(t, n_mulmod2(a, u, m1), n_mulmod2(b, u, m1), p, e, m1, prec);
        arb_mul(res, res, t, prec);

        if (m2 > 1)
        {
            a = n_mulmod2(a, v, m2);
            b = n_mulmod2(b, v, m2);
        }
        m = m2;
    }

    arb_clear(t);
}

/* the naive sum, for testing */
void
kloosterman_sum_naive(arb_t res, ulong a, ulong b, ulong m, slong prec)
{
    ulong x;
    fmpq_t u;
    arb_t t;
    nmod_t mod;

    arb_zero(res);
    fmpq_init(u);
    arb_init(t);
    nmod_init(&mod, m);
    a %= m;
    b %= m;
    for (x = 0; x < m; x++)
    {
        if (n_gcd(m, x) == 1)
        {
            ulong y = (m == 1) ? 0 : n_invmod(x, m);
            fmpq_set_si(u, 2 * nmod_add(nmod_mul(a, x, mod), nmod_mul(b, y, mod), mod), m);
            arb_cos_pi_fmpq(t, u, prec);
            arb_add(res, res, t, prec);
        }
    }
    fmpq_clear(u);
    arb_clear(t);
}

/* the largest prime factor of m that is prime to n and exactly divides m
   (the prime moduli that are summed directly), or 1 */
static ulong
direct_cost_prime(ulong m, ulong n)
{
    n_factor_t fac;
    ulong P = 1;
    n_factor_init(&fac);
    n_factor(&fac, m, 1);
    for (slong i = 0; i < fac.num; i++)
        if (fac.exp[i] == 1 && n % fac.p[i] != 0 && fac.p[i] > P)
            P = fac.p[i];
    return P;
}

/* ---------------------------------------------------------------------- */
/* Congruences                                                            */
/* ---------------------------------------------------------------------- */

/* res = c(n) mod `mod`, with `mod` at least 2^bits, from the congruences
   for p = 2, 3, 5, 7 (Lehner, Aas) and, if these do not reach 2^bits,
   the power series modulo primes above 2^bits.  Returns the number of
   power series used. */
int
jcoeff_residue(fmpz_t res, fmpz_t mod, ulong n, slong bits)
{
    fmpz_t d, e, f;
    ulong a, m, p;
    int nps = 0;

    fmpz_init(d);
    fmpz_init(e);
    fmpz_init(f);
    fmpz_zero(res);
    fmpz_one(mod);

    if (n % 2 == 0)
    {
        /* c(2^a m) = -2^(3a+8) 3^(a-1) sigma_7(m) mod 2^(3a+13), m odd */
        for (a = 0, m = n; m % 2 == 0; m /= 2)
            a++;
        fmpz_one(e);
        fmpz_mul_2exp(e, e, 3 * a + 13);
        fmpz_set_ui(f, m);
        fmpz_divisor_sigma(d, 7, f);
        fmpz_set_ui(f, 3);
        fmpz_pow_ui(f, f, a - 1);
        fmpz_mul(d, d, f);
        fmpz_mul_2exp(d, d, 3 * a + 8);
        fmpz_neg(d, d);
        fmpz_mod(d, d, e);
        fmpz_CRT(res, res, mod, d, e, 0);
        fmpz_mul(mod, mod, e);
    }

    if (n % 3 == 0)
    {
        /* c(3^a m) = -+ 3^(2a+3) 10^(a-1) sigma(m)/m mod 3^(2a+6), m = +-1 mod 3 */
        for (a = 0, m = n; m % 3 == 0; m /= 3)
            a++;
        fmpz_set_ui(f, m);
        fmpz_divisor_sigma(d, 1, f);
        fmpz_set_ui(f, 10);
        fmpz_pow_ui(f, f, a - 1);
        fmpz_mul(d, d, f);
        fmpz_set_ui(f, 3);
        fmpz_pow_ui(f, f, 2 * a + 3);
        fmpz_mul(d, d, f);
        if (m % 3 == 1)
            fmpz_neg(d, d);
        fmpz_set_ui(e, 3);
        fmpz_pow_ui(e, e, 2 * a + 6);
        fmpz_set_ui(f, m);
        fmpz_invmod(f, f, e);
        fmpz_mul(d, d, f);
        fmpz_mod(d, d, e);
        fmpz_CRT(res, res, mod, d, e, 0);
        fmpz_mul(mod, mod, e);
    }

    if (n % 5 == 0)
    {
        /* c(5^a m) = -5^(a+1) 3^(a-1) m sigma(m) mod 5^(a+2) */
        for (a = 0, m = n; m % 5 == 0; m /= 5)
            a++;
        fmpz_set_ui(f, m);
        fmpz_divisor_sigma(d, 1, f);
        fmpz_mul_ui(d, d, m);
        fmpz_set_ui(f, 3);
        fmpz_pow_ui(f, f, a - 1);
        fmpz_mul(d, d, f);
        fmpz_set_ui(f, 5);
        fmpz_pow_ui(f, f, a + 1);
        fmpz_mul(d, d, f);
        fmpz_neg(d, d);
        fmpz_set_ui(e, 5);
        fmpz_pow_ui(e, e, a + 2);
        fmpz_mod(d, d, e);
        fmpz_CRT(res, res, mod, d, e, 0);
        fmpz_mul(mod, mod, e);
    }

    if (n % 7 == 0)
    {
        /* c(7^a m) = -7^a 5^(a-1) m sigma_3(m) mod 7^(a+1) */
        for (a = 0, m = n; m % 7 == 0; m /= 7)
            a++;
        fmpz_set_ui(f, m);
        fmpz_divisor_sigma(d, 3, f);
        fmpz_mul_ui(d, d, m);
        fmpz_set_ui(f, 5);
        fmpz_pow_ui(f, f, a - 1);
        fmpz_mul(d, d, f);
        fmpz_set_ui(f, 7);
        fmpz_pow_ui(f, f, a);
        fmpz_mul(d, d, f);
        fmpz_neg(d, d);
        fmpz_set_ui(e, 7);
        fmpz_pow_ui(e, e, a + 1);
        fmpz_mod(d, d, e);
        fmpz_CRT(res, res, mod, d, e, 0);
        fmpz_mul(mod, mod, e);
    }

    p = UWORD(1) << FLINT_MIN(FLINT_BITS - 2, FLINT_MAX(bits, 4));
    while (fmpz_bits(mod) < bits + 1)
    {
        nn_ptr t;
        nmod_t nmod;
        p = n_nextprime(p, 1);
        nmod_init(&nmod, p);
        t = _nmod_vec_init(n + 2);
        _nmod_poly_j_series(t, n + 2, 1, nmod);
        fmpz_CRT_ui(res, res, mod, t[n + 1], p, 0);
        _nmod_vec_clear(t);
        fmpz_mul_ui(mod, mod, p);
        nps++;
    }

    fmpz_clear(d);
    fmpz_clear(e);
    fmpz_clear(f);
    return nps;
}

/* ---------------------------------------------------------------------- */
/* The Petersson-Rademacher series                                        */
/* ---------------------------------------------------------------------- */

/* an upper bound for I_1(x), x >= 0:
   x < 4:  (x/2)(1 + x^2/4) (the series (x/2) sum u^k/(k!(k+1)!), u = x^2/4, is below (x/2)(1 + u) for u < 4);
   x >= 4: e^x / sqrt(2 pi x) */
static void
mag_bessel_i1(mag_t res, const mag_t x)
{
    mag_t t, u;
    mag_init(t);
    mag_init(u);
    if (mag_cmp_2exp_si(x, 2) < 0)
    {
        mag_mul(t, x, x);
        mag_mul_2exp_si(t, t, -2);
        mag_add_ui(t, t, 1);
        mag_mul(t, t, x);
        mag_mul_2exp_si(res, t, -1);
    }
    else
    {
        mag_rsqrt(t, x);
        mag_exp(u, x);
        mag_mul(res, t, u);
        mag_mul_ui(res, res, 26146);         /* 26146/2^16 > 1/sqrt(2 pi) */
        mag_mul_2exp_si(res, res, -16);
    }
    mag_clear(t);
    mag_clear(u);
}

/* the argument 4 pi sqrt(n) / k, as an upper bound */
static void
mag_bessel_arg(mag_t x, ulong n, ulong k)
{
    mag_t u;
    mag_init(u);
    mag_const_pi(x);
    mag_mul_2exp_si(x, x, 2);
    mag_set_ui(u, n);
    mag_sqrt(u, u);
    mag_mul(x, x, u);
    mag_set_ui_lower(u, k);
    mag_div(x, x, u);
    mag_clear(u);
}

/* Brisebarre-Philibert: |R_N(n)| <= 72 pi / sqrt(n) N^(3/4) I_1(4 pi sqrt(n)/N),
   R_N the tail after the terms k <= N */
static void
tail_bound(mag_t bound, ulong n, ulong N)
{
    mag_t t, u;
    mag_init(t);
    mag_init(u);
    mag_bessel_arg(t, n, N);
    mag_bessel_i1(t, t);
    mag_set_ui(u, N);
    mag_root(u, u, 4);
    mag_pow_ui(u, u, 3);
    mag_mul(t, t, u);
    mag_mul_ui(t, t, 72);
    mag_const_pi(u);
    mag_mul(t, t, u);
    mag_set_ui_lower(u, n);
    mag_rsqrt(u, u);
    mag_mul(bound, t, u);
    mag_clear(t);
    mag_clear(u);
}

/* a bound for the term k = P m with P > Q prime, P || m, P prime to n:
   |S(n, -1; k)| <= 2 sqrt(P) |S(n u, -u; m)| (Weil for the prime part),
   |term| <= (2 pi / sqrt(n)) |S| / k I_1(4 pi sqrt(n)/k) */
static void
skipped_term_bound(mag_t res, ulong n, ulong k, ulong P)
{
    ulong m = k / P, u, a, b;
    arb_t s;
    mag_t t, x;
    arb_init(s);
    mag_init(t);
    mag_init(x);

    /* S(n, -1; k) = S(n v, -v; P) S(n u, -u; m), u = P^-1 mod m */
    if (m == 1)
        mag_one(t);
    else
    {
        u = n_invmod(P % m, m);
        a = n_mulmod2(n % m, u, m);
        b = n_mulmod2(m - 1, u, m);
        kloosterman_sum(s, a, b, m, 30);
        arb_get_mag(t, s);
    }
    mag_set_ui(x, P);
    mag_sqrt(x, x);
    mag_mul_2exp_si(x, x, 1);
    mag_mul(t, t, x);                   /* bound for |S(n, -1; k)| */

    mag_bessel_arg(x, n, k);
    mag_bessel_i1(x, x);
    mag_mul(t, t, x);
    mag_const_pi(x);
    mag_mul_2exp_si(x, x, 1);
    mag_mul(t, t, x);
    mag_set_ui_lower(x, n);
    mag_rsqrt(x, x);
    mag_mul(t, t, x);
    mag_set_ui_lower(x, k);
    mag_div(res, t, x);

    arb_clear(s);
    mag_clear(t);
    mag_clear(x);
}

typedef struct
{
    ulong N;          /* all terms k <= N are computed */
    ulong Q;          /* beyond N, terms whose direct prime part exceeds Q are skipped (0: none) */
    ulong autoQ;      /* automatic mode: skip a term whose direct prime part exceeds autoQ
                         when its bound is at most M/(4 K1), K1 the cutoff for a tail below M/4 */
    int verbose;
}
rad_opts_t;

typedef struct
{
    ulong kmax;           /* the last k */
    ulong nterms;         /* terms computed */
    ulong nskipped;
    double cost;          /* the sum of the directly summed moduli */
    double t_kloos, t_bessel;
    double skipped_log2;  /* log2 of the bound for the skipped terms */
    ulong k1;             /* automatic mode: the cutoff for a tail below M/4 */
    double tail_log2;
}
rad_stats_t;

/* c(n) given r = c(n) mod M, 0 <= r < M; returns 0 if the sum does not
   isolate an integer (it always should). */
int
jcoeff_given_residue(fmpz_t res, ulong n, const fmpz_t r, const fmpz_t M,
                     const rad_opts_t * opts, rad_stats_t * st)
{
    arb_t s, s2, t, u, v, one;
    fmpz_t d;
    mag_t err, skip, mhalf, tb;
    double term_bits, t0;
    ulong k;
    slong prec, prec2 = 30, prec3;
    int ok = 0;

    arb_init(one);
    arb_init(s);
    arb_init(s2);
    arb_init(t);
    arb_init(u);
    arb_init(v);
    mag_init(err);
    mag_init(skip);
    mag_init(mhalf);
    mag_init(tb);
    fmpz_init(d);
    memset(st, 0, sizeof(rad_stats_t));
    KS.nterms_direct = 0;
    KS.cost_direct = 0;

    prec = cn_size_bits(n) + 20;
    prec3 = prec;
    arb_one(one);
    mag_set_fmpz_lower(mhalf, M);
    mag_mul_2exp_si(mhalf, mhalf, -1);

    /* automatic skipping: the per-term budget M/(4 K1) */
    mag_t beta;
    mag_init(beta);
    if (opts->autoQ != 0)
    {
        mag_t q4;
        ulong lo = 1, hi = 1;
        mag_init(q4);
        mag_mul_2exp_si(q4, mhalf, -1);             /* M/4 */
        tail_bound(tb, n, hi);
        while (mag_cmp(tb, q4) >= 0)
        {
            lo = hi;
            hi *= 2;
            tail_bound(tb, n, hi);
        }
        while (hi - lo > 1)                          /* the bound decreases with N */
        {
            ulong mid = lo + (hi - lo) / 2;
            tail_bound(tb, n, mid);
            if (mag_cmp(tb, q4) < 0) hi = mid; else lo = mid;
        }
        mag_div_ui(beta, q4, hi);
        st->k1 = hi;
        mag_clear(q4);
    }

    for (k = 1; ; k++)
    {
        /* the term is below 2^term_bits; compute it to absolute error about
           2^-(10 + log2 n) */
        term_bits = 18.129440567309 * sqrt((double) n) / k;

        if (opts->autoQ != 0)
        {
            ulong P = direct_cost_prime(k, n);
            if (P > opts->autoQ)
            {
                mag_t b;
                mag_init(b);
                skipped_term_bound(b, n, k, P);
                if (mag_cmp(b, beta) <= 0)
                {
                    mag_add(skip, skip, b);
                    st->nskipped++;
                    mag_clear(b);
                    goto check;
                }
                mag_clear(b);
            }
        }
        else if (opts->Q != 0 && k > opts->N)
        {
            ulong P = direct_cost_prime(k, n);
            if (P > opts->Q)
            {
                mag_t b;
                mag_init(b);
                skipped_term_bound(b, n, k, P);
                mag_add(skip, skip, b);
                mag_clear(b);
                st->nskipped++;
                /* the skipped terms alone exceed the budget: give up */
                if (mag_cmp(skip, mhalf) >= 0)
                {
                    st->kmax = k;
                    st->skipped_log2 = log2(mag_get_d(skip));
                    ok = -1;
                    break;
                }
                goto check;
            }
        }

        prec2 = (slong) term_bits + 10 + FLINT_BIT_COUNT(n);
        prec2 = FLINT_MAX(prec2, 30);

        t0 = now();
        kloosterman_sum(u, n % k, k - 1, k, prec2);
        st->t_kloos += now() - t0;

        /* skip the Bessel function when the sum vanishes exactly */
        if (arb_is_zero(u))
            goto counted;

        arb_div_ui(u, u, k, prec2);

        t0 = now();
        arb_sqrt_ui(t, n, prec2);
        arb_const_pi(v, prec2);
        arb_mul(t, t, v, prec2);
        arb_mul_2exp_si(t, t, 2);
        arb_div_ui(t, t, k, prec2);
        arb_hypgeom_bessel_i(t, one, t, prec2);
        st->t_bessel += now() - t0;

        arb_mul(u, u, t, prec2);
        arb_add(s2, s2, u, prec3);
counted:
        st->nterms++;

check:
        /* check for convergence for a sparse subset of k */
        if ((k < 300 && (k % 4 == 0)) || (k % 64 == 0))
        {
            arb_add(s, s, s2, prec);
            arb_zero(s2);
            prec3 = prec2 + 100;

            tail_bound(tb, n, k);
            mag_add(err, tb, skip);

            if (mag_cmp(err, mhalf) < 0)
            {
                /* c(n) = (2 pi / sqrt(n)) s + error */
                arb_const_pi(t, prec);
                arb_mul(v, s, t, prec);
                arb_sqrt_ui(t, n, prec);
                arb_div(v, v, t, prec);
                arb_mul_2exp_si(v, v, 1);
                arb_add_error_mag(v, err);

                arb_sub_fmpz(v, v, r, prec);
                arb_div_fmpz(v, v, M, prec);

                if (arb_get_unique_fmpz(d, v))
                {
                    fmpz_mul(d, d, M);
                    fmpz_add(res, d, r);
                    ok = 1;
                    st->kmax = k;
                    st->skipped_log2 = mag_is_zero(skip) ? -HUGE_VAL : log2(mag_get_d(skip));
                    st->tail_log2 = log2(mag_get_d(tb));
                    break;
                }
            }
        }
    }

    st->cost = KS.cost_direct;

    fmpz_clear(d);
    arb_clear(one);
    arb_clear(s);
    arb_clear(s2);
    arb_clear(t);
    arb_clear(u);
    arb_clear(v);
    mag_clear(err);
    mag_clear(skip);
    mag_clear(mhalf);
    mag_clear(tb);
    mag_clear(beta);
    return ok;
}

/* ---------------------------------------------------------------------- */
/* Driver                                                                 */
/* ---------------------------------------------------------------------- */

static int
test_kloosterman(void)
{
    flint_rand_t state;
    arb_t t, u;
    slong iter;
    int ok = 1;

    flint_rand_init(state);
    arb_init(t);
    arb_init(u);
    for (iter = 0; iter < 20000 && ok; iter++)
    {
        ulong a = n_randint(state, 3000);
        ulong b = n_randint(state, 3000);
        ulong m = 1 + n_randint(state, (iter % 10 == 0) ? 3000 : 400);
        if (iter % 3 == 0)
            m = n_pow(n_nth_prime(1 + n_randint(state, 6)), 2 + n_randint(state, 3));
        kloosterman_sum_naive(t, a, b, m, 100);
        kloosterman_sum(u, a, b, m, 100);
        if (!arb_overlaps(t, u) || mag_cmp_2exp_si(arb_radref(u), -60) > 0)
        {
            flint_printf("Kloosterman mismatch: S(%wu, %wu; %wu)\n", a, b, m);
            arb_printd(t, 20); flint_printf("\n");
            arb_printd(u, 20); flint_printf("\n");
            ok = 0;
        }
    }
    arb_clear(t);
    arb_clear(u);
    flint_rand_clear(state);
    return ok;
}

static void
usage(void)
{
    fprintf(stderr,
        "usage: jseries n [options]\n"
        "  compute c(n), the coefficient of q^n in j(tau)\n"
        "  -a hybrid | ps | psz   algorithm: hybrid (default), power series modulo\n"
        "                         word-size primes and CRT, or one power series over Z\n"
        "  -b bits                hybrid: the residue modulus must have at least this many\n"
        "                         bits (default 10); a power series modulo a prime is used\n"
        "                         if the congruences for 2, 3, 5, 7 give fewer\n"
        "  -N N -Q Q              hybrid: beyond k = N, bound instead of computing the terms\n"
        "                         whose prime part (summed directly) exceeds Q\n"
        "  -s Q                   hybrid: skip, anywhere, a term whose prime part exceeds Q\n"
        "                         and whose Weil bound is at most M/(4 K1), K1 the cutoff for\n"
        "                         a tail below M/4 (so that the skipped terms add to < M/4)\n"
        "  -m p                   print c(n) mod p instead of c(n)\n"
        "  -c                     check against the power series over Z (small n)\n"
        "  -v                     statistics\n"
        "  -q                     print only the value\n"
        "  -test                  test the Kloosterman sums\n");
}

int
main(int argc, char ** argv)
{
    ulong n, pmod = 0;
    int alg = 0, check = 0, verbose = 0, quiet = 0;
    slong bits = 10;
    rad_opts_t opts = { 0, 0, 0 };
    fmpz_t c;
    double t0;

    if (argc >= 2 && !strcmp(argv[1], "-test"))
    {
        int ok = test_kloosterman();
        flint_printf("Kloosterman sums: %s\n", ok ? "PASS" : "FAIL");
        return ok ? 0 : 1;
    }
    if (argc < 2)
    {
        usage();
        return 1;
    }
    n = strtoul(argv[1], NULL, 10);
    for (int i = 2; i < argc; i++)
    {
        if (!strcmp(argv[i], "-a") && i + 1 < argc)
        {
            i++;
            alg = !strcmp(argv[i], "ps") ? 1 : !strcmp(argv[i], "psz") ? 2 : 0;
        }
        else if (!strcmp(argv[i], "-b") && i + 1 < argc) bits = atol(argv[++i]);
        else if (!strcmp(argv[i], "-N") && i + 1 < argc) opts.N = strtoul(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-Q") && i + 1 < argc) opts.Q = strtoul(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-s") && i + 1 < argc) opts.autoQ = strtoul(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-m") && i + 1 < argc) pmod = strtoul(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-c")) check = 1;
        else if (!strcmp(argv[i], "-v")) verbose = 1;
        else if (!strcmp(argv[i], "-q")) quiet = 1;
        else { usage(); return 1; }
    }
    if (n < 1 || n > (UWORD(1) << 50))
    {
        fprintf(stderr, "jseries: need 1 <= n <= 2^50\n");
        return 1;
    }
    opts.verbose = verbose;

    fmpz_init(c);
    t0 = now();
    if (alg == 1)
        jcoeff_ps_multi_mod(c, n);
    else if (alg == 2)
        jcoeff_ps_fmpz(c, n);
    else
    {
        fmpz_t r, M;
        rad_stats_t st;
        double t1;
        int nps;
        fmpz_init(r);
        fmpz_init(M);
        nps = jcoeff_residue(r, M, n, bits);
        t1 = now();
        if (verbose)
            flint_printf("  residue modulo a %wd-bit M (%d power series), %.3f s\n",
                         fmpz_bits(M), nps, t1 - t0);
        int ok = jcoeff_given_residue(c, n, r, M, &opts, &st);
        if (ok == -1)
        {
            flint_fprintf(stderr, "jseries: the terms skipped up to k = %wu already exceed M/2 (2^%.1f); take a larger N\n",
                          st.kmax, st.skipped_log2);
            return 3;
        }
        if (!ok)
        {
            fprintf(stderr, "jseries: the series did not isolate an integer\n");
            return 2;
        }
        if (verbose)
        {
            flint_printf("  series: k <= %wu, %wu terms computed, %wu skipped (bound 2^%.1f), tail bound 2^%.1f\n",
                         st.kmax, st.nterms, st.nskipped, st.skipped_log2, st.tail_log2);
            flint_printf("  directly summed moduli: total %.4g; Kloosterman %.3f s, Bessel %.3f s; series %.3f s\n",
                         st.cost, st.t_kloos, st.t_bessel, now() - t1);
        }
        fmpz_clear(r);
        fmpz_clear(M);
    }
    if (verbose)
        flint_printf("  c(%wu): %.3f s\n", n, now() - t0);

    if (pmod)
        flint_printf("c(%wu) mod %wu = %wu\n", n, pmod, fmpz_fdiv_ui(c, pmod));
    else if (quiet || fmpz_sizeinbase(c, 10) < 200)
        fmpz_print(c), flint_printf("\n");
    else
        flint_printf("c(%wu) has %wd digits\n", n, (slong) fmpz_sizeinbase(c, 10));

    if (check)
    {
        fmpz_t d;
        fmpz_init(d);
        jcoeff_ps_fmpz(d, n);
        flint_printf("check against the power series: %s\n", fmpz_equal(c, d) ? "ok" : "MISMATCH");
        fmpz_clear(d);
    }

    fmpz_clear(c);
    flint_free(kl_count);
    flint_free(kl_inv);
    flint_cleanup();
    return 0;
}
