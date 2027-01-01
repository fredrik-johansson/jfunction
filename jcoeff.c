/*
    jcoeff: the coefficient c(n) of j(tau) = 1/q + 744 + sum c(n) q^n by
    Kaneko's formula, in O~(n) time and O~(sqrt(n)) memory.

        n c(n) = sum_{r in Z} t(n - r^2)
                 + sum_{r >= 1 odd} ((-1)^n t(4n - r^2) - t(16n - r^2)),

    t(d) = sum over the SL2(Z)-classes of forms [a,b,c] of discriminant -d
    (primitive or not) of (j(alpha) - 744)/w, alpha = (-b + i sqrt(d))/(2a),
    w = 3 for m[1,1,1], 2 for m[1,0,1], else 1; t(0) = 2, t(-1) = -1 and
    t(d) = 0 for d < -1 (M. Kaneko, 1996).

    All the forms are visited by their first coefficient a: a reduced form
    of discriminant -d has 3a^2 <= d, and b^2 = -d (mod 4a), so for each a a
    table of the square roots b in [0, a] of the residues mod 4a gives the
    forms of all the discriminants K - r^2 at once.

    Re (j(alpha) - 744) = e^X cos(theta) + Re sum_{k>=1} c(k) q^k,
    X = pi sqrt(d)/a >= pi sqrt(3), theta = pi b/a, q = e^{-X - i theta}.
    The first term is evaluated in balls: in batches of 1- to 4-double
    balls (the gr dfloat contexts, as in FLINT's HRR) when it fits, else in
    arb; the tail (|tail| < 1000) in double precision, accumulated in fixed
    point with an error bound.  The sum of everything is a ball whose
    radius is checked to leave a unique integer after the division by n.

    Threads take ranges of a.
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <pthread.h>
#include "flint/flint.h"
#include "flint/ulong_extras.h"
#include "flint/fmpz.h"
#include "flint/fmpq.h"
#include "flint/fmpz_poly.h"
#include "flint/fmpz_vec.h"
#include "flint/arb.h"
#include "flint/gr.h"
#include "flint/gr_vec.h"
#include "flint/dfloat.h"
#include "flint/gr_special.h"
#include "flint/mp_real.h"

static double
now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* --- the first coefficients of j, for the tail ------------------------ */

#define NJ 24
static double jc[NJ + 1];
static double jlog2[NJ + 1];    /* log2 c(k) */

/* c(1..L) by power series: j = E4^3 / (q prod (1 - q^k)^24) */
static void
jcoeffs(fmpz * c, slong L)
{
    fmpz_poly_t E, P;
    slong N = L + 2, k, d;
    fmpz_poly_init(E);
    fmpz_poly_init(P);
    for (k = 0; k < N; k++)
    {
        fmpz_t s;
        fmpz_init(s);
        if (k == 0)
            fmpz_one(s);
        else
        {
            for (d = 1; d <= k; d++)
                if (k % d == 0)
                    fmpz_add_ui(s, s, (ulong) d * d * d);
            fmpz_mul_ui(s, s, 240);
        }
        fmpz_poly_set_coeff_fmpz(E, k, s);
        fmpz_clear(s);
    }
    fmpz_poly_pow_trunc(E, E, 3, N);
    for (k = 0;; k++)
    {
        slong g1 = k * (3 * k - 1) / 2, g2 = k * (3 * k + 1) / 2;
        int sg = (k & 1) ? -1 : 1;
        if (g1 >= N)
            break;
        fmpz_poly_set_coeff_si(P, g1, sg);
        if (k > 0 && g2 < N)
            fmpz_poly_set_coeff_si(P, g2, sg);
    }
    fmpz_poly_pow_trunc(P, P, 24, N);
    fmpz_poly_div_series(E, E, P, N);
    for (k = 1; k <= L; k++)
        fmpz_poly_get_coeff_fmpz(c + k, E, k + 1);
    fmpz_poly_clear(E);
    fmpz_poly_clear(P);
}

/* Re sum_{k>=1} c(k) q^k, q = e^{-X} e^{-i theta}, theta = pi b/a; X >= pi sqrt(3).
   Terms are added while c(k) e^{-kX} >= 2^-40; with |q| <= e^{-pi sqrt 3} < 0.0044
   the remainder is below 2^-40 too, and the rounding errors of at most 3 NJ
   operations on terms below 900 are below 2^-36.  So |error| < 2^-35. */
#define TAIL_ERR_LOG2 (-35)
static inline double
tail(double X, double b, double a)
{
    double r = exp(-X), th = M_PI * b / a;
    double cr = cos(th), sr = sin(th);
    /* q = r (cos th - i sin th) */
    double qr = r * cr, qi = -r * sr, pr = qr, pi_ = qi, s = 0.0;
    double lr = -X * 1.4426950408889634;
    for (int k = 1; k <= NJ; k++)
    {
        if (jlog2[k] + k * lr < -40)
            break;
        s += jc[k] * pr;
        double t = pr * qr - pi_ * qi;
        pi_ = pr * qi + pi_ * qr;
        pr = t;
    }
    return s;
}

/* --- per-thread state ------------------------------------------------- */

#define LEVELS 4
#define CHUNK 512
static const double df_slack[LEVELS + 1] = { 0, 5.1, 7.6, 9.1, 10.0 };

typedef struct
{
    /* the batches: X, theta numerators and denominators, coefficients */
    double * x[LEVELS + 1], * bn[LEVELS + 1], * an[LEVELS + 1], * cf[LEVELS + 1];
    slong m[LEVELS + 1];
    gr_ctx_t ctx[LEVELS + 1];
    gr_ctx_t dctx;
    gr_ptr V[LEVELS + 1];       /* work vectors: 4 CHUNK + 2 elements */
    arb_t acc;                  /* the dfloat batches */
    mp_real_struct accs[48];    /* large terms by precision class 64 2^k */
    mp_real_t mt, mu;
    mp_real_struct * costab;    /* cos(pi b/a), b = 0..a/2, for the current a */
    slong costab_a, costab_alloc, costab_n;
    slong nmax;                 /* the largest discriminant, 16 n */
    __int128 tailfix;           /* the tail, times 2^40, rounded */
    long nforms, nlevel[LEVELS + 2];
    double tailerr;             /* bound on |error| of tailfix / 2^40, in units of 2^-35 */
    arb_t t, u;
    fmpq_t f;
}
worker_t;

static void
worker_init(worker_t * W)
{
    memset(W, 0, sizeof(worker_t));
    GR_MUST_SUCCEED(gr_ctx_init_dfloat(W->dctx, 1, 0));
    for (int L = 1; L <= LEVELS; L++)
    {
        GR_MUST_SUCCEED(gr_ctx_init_dfloat(W->ctx[L], L, DFLOAT_BALL));
        W->x[L] = flint_malloc(CHUNK * sizeof(double));
        W->bn[L] = flint_malloc(CHUNK * sizeof(double));
        W->an[L] = flint_malloc(CHUNK * sizeof(double));
        W->cf[L] = flint_malloc(CHUNK * sizeof(double));
        W->V[L] = gr_heap_init_vec(4 * CHUNK + 2, W->ctx[L]);
    }
    arb_init(W->acc);
    for (int k = 0; k < 48; k++) mp_real_init(W->accs + k);
    mp_real_init(W->mt); mp_real_init(W->mu);
    arb_init(W->t);
    arb_init(W->u);
    fmpq_init(W->f);
}

static void
worker_clear(worker_t * W)
{
    for (int L = 1; L <= LEVELS; L++)
    {
        flint_free(W->x[L]); flint_free(W->bn[L]); flint_free(W->an[L]); flint_free(W->cf[L]);
        gr_heap_clear_vec(W->V[L], 4 * CHUNK + 2, W->ctx[L]);
        gr_ctx_clear(W->ctx[L]);
    }
    gr_ctx_clear(W->dctx);
    arb_clear(W->acc);
    for (int k = 0; k < 48; k++) mp_real_clear(W->accs + k);
    mp_real_clear(W->mt); mp_real_clear(W->mu);
    for (slong i = 0; i < W->costab_alloc; i++) mp_real_clear(W->costab + i);
    flint_free(W->costab);
    arb_clear(W->t);
    arb_clear(W->u);
    fmpq_clear(W->f);
}

/* a d<L>b ball into an arb (exactly, plus its radius) */
static void
arb_set_dfloat_ball(arb_t res, const double * v, int L)
{
    arf_t t;
    arf_init(t);
    arb_zero(res);
    for (int i = 0; i < L; i++)
    {
        arf_set_d(t, v[i]);
        arb_add_arf(res, res, t, ARF_PREC_EXACT);
    }
    mag_set_d(arb_radref(res), v[L]);
    arf_clear(t);
}

#define E(v, i) GR_ENTRY((v), (i), sz)

/* the batch of level L: sum cf e^X cos(pi bn/an), into W->acc */
static void
flush(worker_t * W, int L)
{
    slong m = W->m[L], sz;
    gr_ctx_struct * ctx = W->ctx[L];
    gr_ptr V = W->V[L], X, T, A, B, pi, tot;
    int status = GR_SUCCESS;
    if (m == 0)
        return;
    sz = ctx->sizeof_elem;
    X = V;
    T = E(V, CHUNK);
    A = E(V, 2 * CHUNK);
    B = E(V, 3 * CHUNK);
    pi = E(V, 4 * CHUNK);
    tot = E(V, 4 * CHUNK + 1);

    /* X = pi sqrt(d)/a: x[] holds d, exact */
    status |= gr_pi(pi, ctx);
    status |= _gr_vec_set_other(X, W->x[L], W->dctx, m, ctx);
    status |= _gr_vec_sqrt(X, X, m, ctx);
    status |= _gr_vec_mul_scalar(X, X, m, pi, ctx);
    status |= _gr_vec_set_other(A, W->an[L], W->dctx, m, ctx);
    status |= _gr_vec_div(X, X, A, m, ctx);
    status |= _gr_vec_exp(X, X, m, ctx);
    /* cos(pi bn/an), bn/an in [0, 1/2] (reduced when queued) */
    status |= _gr_vec_set_other(T, W->bn[L], W->dctx, m, ctx);
    status |= _gr_vec_div(T, T, A, m, ctx);
    status |= _gr_vec_mul_scalar(T, T, m, pi, ctx);
    status |= _gr_vec_cos(T, T, m, ctx);
    status |= _gr_vec_mul(X, X, T, m, ctx);
    /* the dot product with the coefficients */
    status |= _gr_vec_set_other(B, W->cf[L], W->dctx, m, ctx);
    status |= gr_zero(tot, ctx);
    status |= _gr_vec_dot(tot, tot, 0, X, B, m, ctx);
    if (status != GR_SUCCESS)
    {
        fprintf(stderr, "jcoeff: dfloat batch failed (level %d)\n", L);
        abort();
    }
    arb_set_dfloat_ball(W->t, (const double *) tot, L);
    arb_add(W->acc, W->acc, W->t, 2 * 53 * LEVELS + 64);
    W->m[L] = 0;
}

#undef E

/* the bits of e^X */
static inline int
level_for(double X, slong * prec)
{
    double bits = X * 1.4426950408889634;
    double need = bits + 8;     /* absolute error ~2^-8 per form: 2.25 n forms, budget n/2 */
    double l2x = log2(X);
    for (int L = 1; L <= LEVELS; L++)
        if (53.0 * L - l2x - df_slack[L] - 2 >= need)
            return L;
    *prec = (slong) need + 16;
    return 0;
}

/* queue the form [a, b, c] of discriminant -d with coefficient cf */
static inline void
add_form(worker_t * W, slong d, slong a, slong b, double cf)
{
    double X = M_PI * sqrt((double) d) / a;
    /* reduce theta = pi b/a to [0, pi/2]: cos(pi - t) = -cos(t) */
    slong bb = b;
    double s = cf;
    if (2 * bb > a)
    {
        bb = a - bb;
        s = -s;
    }
    /* the tail */
    {
        double tl = tail(X, (double) b, (double) a) * cf;
        double sc = ldexp(tl, 40);
        W->tailfix += (__int128) llround(sc);
        W->tailerr += fabs(cf);
    }
    slong prec = 0;
    int L = level_for(X, &prec);
    if (L > 0 && s != floor(s * 2 + 0.5) / 2)   /* thirds are not exact doubles */
    {
        prec = (slong) (X * 1.4426950408889634) + 40;
        L = 0;
    }
    W->nforms++;
    W->nlevel[L]++;
    if (L > 0)
    {
        slong i = W->m[L];
        W->x[L][i] = (double) d;
        W->bn[L][i] = (double) bb;
        W->an[L][i] = (double) a;
        W->cf[L][i] = s;
        W->m[L] = i + 1;
        if (i + 1 == CHUNK)
            flush(W, L);
    }
    else
    {
        /* arb: s e^X cos(pi bb/a), s a multiple of 1/6; added into the
           accumulator of its precision class (64 2^k bits, which bounds
           the class sum by 2^(64 2^k + 64)) */
        int k = 0;
        while ((64L << k) < prec) k++;
        slong cn = mp_real_prec_bits((64L << k) + 128);
        slong nn = mp_real_prec_bits(prec);
        /* X = pi sqrt(d)/a, e^X cos(pi bb/a), times s = (6 s)/6 */
        mp_real_set_ui(W->mt, (ulong) d);
        mp_real_sqrt(W->mt, W->mt, nn);
        mp_real_const_pi4(W->mu, nn, 1);
        mp_real_mul_2exp_si(W->mu, W->mu, 2);
        mp_real_mul(W->mt, W->mt, W->mu, nn);
        mp_real_div_ui(W->mt, W->mt, (ulong) a, nn);
        mp_real_exp_bits(W->mt, W->mt, prec);
        if (W->costab_a != a)
        {
            /* the table for this a, at the precision of the largest
               discriminant (the terms of the others need less) */
            double Xm = M_PI * sqrt((double) W->nmax) / a;
            slong tn = mp_real_prec_bits((slong) (Xm * 1.4426950408889634) + 8 + 32);
            slong len = a / 2 + 1;
            if (len > W->costab_alloc)
            {
                W->costab = flint_realloc(W->costab, len * sizeof(mp_real_struct));
                for (slong i = W->costab_alloc; i < len; i++)
                    mp_real_init(W->costab + i);
                W->costab_alloc = len;
            }
            mp_real_set_ui(W->costab, 1);
            for (slong i = 1; i < len; i++)
                mp_real_sin_cos_pi_ui_div_ui(NULL, W->costab + i, (ulong) i, (ulong) a, tn);
            W->costab_a = a;
            W->costab_n = tn;
        }
        if (bb != 0)
            mp_real_mul(W->mt, W->mt, W->costab + bb, nn);
        {
            slong c6 = (slong) llround(s * 6);
            mp_real_mul_ui(W->mt, W->mt, (ulong) FLINT_ABS(c6), nn);
            mp_real_div_ui(W->mt, W->mt, 6, nn);
            if (c6 < 0)
                mp_real_neg(W->mt, W->mt);
        }
        mp_real_add(W->accs + k, W->accs + k, W->mt, cn);

    }
}

/* --- the enumeration -------------------------------------------------- */

typedef struct
{
    slong n;
    slong A;                    /* largest a */
    slong next;                 /* next a to take */
    pthread_mutex_t lock;
    worker_t * W;
    double * tbusy;
}
job_t;

#define A_CHUNK 32

/* all forms with first coefficient a, of the discriminants in the formula */
static void
do_a(worker_t * W, slong n, slong a, int * head, int * nxt)
{
    slong m = 4 * a, b, fam;
    /* the square roots b in [0, a] of each residue mod 4a */
    for (slong i = 0; i < m; i++)
        head[i] = -1;
    for (b = a; b >= 0; b--)
    {
        slong r = (b * b) % m;
        nxt[b] = head[r];
        head[r] = (int) b;
    }
    for (fam = 0; fam < 3; fam++)
    {
        slong K = (fam == 0) ? n : (fam == 1) ? 4 * n : 16 * n;
        slong r0 = (fam == 0) ? 0 : 1, step = (fam == 0) ? 1 : 2;
        double fc = (fam == 0) ? 1.0 : (fam == 1) ? ((n & 1) ? -1.0 : 1.0) : -1.0;
        slong Km = K % m;
        /* r^2 <= K - 3a^2 */
        if (K < 3 * a * a)
            continue;
        slong rmax = (slong) sqrt((double) (K - 3 * a * a));
        while (rmax * rmax > K - 3 * a * a) rmax--;
        while ((rmax + 1) * (rmax + 1) <= K - 3 * a * a) rmax++;
        slong r2m = (r0 * r0) % m;
        for (slong r = r0; r <= rmax; r += step)
        {
            slong d = K - r * r;
            double cr = (fam == 0 && r > 0) ? 2.0 * fc : fc;
            if ((d & 3) == 0 || (d & 3) == 3)
            {
                slong res = r2m - Km;
                if (res < 0)
                    res += m;
                for (int bi = head[res]; bi >= 0; bi = nxt[bi])
                {
                    b = bi;
                    slong c = (b * b + d) / m;
                    if (c < a)
                        continue;
                    int both = (b != 0 && b != a && a != c);
                    double w = 1.0;
                    if (a == b && b == c)
                        w = 1.0 / 3;
                    else if (b == 0 && a == c)
                        w = 0.5;
                    add_form(W, d, a, b, cr * w * (both ? 2.0 : 1.0));
                }
            }
            /* (r + step)^2 mod m */
            r2m = (r2m + 2 * step * (r % m) + step * step) % m;
        }
    }
}

static void *
thread_main(void * arg)
{
    job_t * J = ((void **) arg)[0];
    worker_t * W = ((void **) arg)[1];
    int * head = flint_malloc(4 * (J->A + 1) * sizeof(int));
    int * nxt = flint_malloc((J->A + 1) * sizeof(int));
    while (1)
    {
        slong a0;
        slong len;
        pthread_mutex_lock(&J->lock);
        a0 = J->next;
        /* small a carry the large terms: one at a time there */
        len = FLINT_MAX(1, FLINT_MIN(A_CHUNK, a0 / 64));
        J->next += len;
        pthread_mutex_unlock(&J->lock);
        if (a0 > J->A)
            break;
        for (slong a = a0; a < a0 + len && a <= J->A; a++)
            do_a(W, J->n, a, head, nxt);
    }
    for (int L = 1; L <= LEVELS; L++)
        flush(W, L);
    flint_free(head);
    flint_free(nxt);
    return NULL;
}

/* c(n) as an integer; returns 0 if the sum does not isolate one */
int
jcoeff(fmpz_t res, slong n, int threads, int verbose)
{
    job_t J;
    worker_t * W = flint_malloc(threads * sizeof(worker_t));
    pthread_t * th = flint_malloc(threads * sizeof(pthread_t));
    void ** args = flint_malloc(2 * threads * sizeof(void *));
    arb_t S, t;
    double t0 = now();
    int ok;
    slong prec;

    J.n = n;
    J.A = (slong) sqrt(16.0 * n / 3.0) + 1;
    J.next = 1;
    pthread_mutex_init(&J.lock, NULL);
    for (int i = 0; i < threads; i++)
    {
        worker_init(W + i);
        W[i].nmax = 16 * n;
        args[2 * i] = &J;
        args[2 * i + 1] = W + i;
        pthread_create(th + i, NULL, thread_main, args + 2 * i);
    }
    for (int i = 0; i < threads; i++)
        pthread_join(th[i], NULL);

    prec = (slong) (4 * M_PI * sqrt((double) n) * 1.4427) + 128;
    arb_init(S);
    arb_init(t);
    {
        long nf = 0, nl[LEVELS + 2] = { 0 };
        __int128 tf = 0;
        double te = 0.0;
        for (int i = 0; i < threads; i++)
        {
            arb_add(S, S, W[i].acc, prec);
            for (int k = 0; k < 48; k++)
            {
                mp_real_get_arb(t, W[i].accs + k);
                arb_add(S, S, t, prec);
            }
            tf += W[i].tailfix;
            te += W[i].tailerr;
            nf += W[i].nforms;
            for (int L = 0; L <= LEVELS; L++)
                nl[L] += W[i].nlevel[L];
        }
        /* the tail: tf / 2^40, error (te 2^-35 + nforms 2^-41) */
        {
            fmpz_t z;
            fmpz_init(z);
            ulong lo = (ulong) tf, hi = (ulong) (tf >> 64);
            fmpz_set_signed_uiui(z, hi, lo);
            arb_set_fmpz(t, z);
            arb_mul_2exp_si(t, t, -40);
            arb_add_error_2exp_si(t, (slong) ceil(log2(te + 1.0)) + TAIL_ERR_LOG2);
            arb_add_error_2exp_si(t, (slong) ceil(log2(nf + 1.0)) - 41);
            arb_add(S, S, t, prec);
            fmpz_clear(z);
        }
        if (verbose)
            flint_printf("  forms: %ld (double %ld, 2-double %ld, 3-double %ld, 4-double %ld, arb %ld)\n",
                         nf, nl[1], nl[2], nl[3], nl[4], nl[0]);
    }
    /* the discriminants 0 and -1: t(0) = 2, t(-1) = -1 */
    {
        slong s, k;
        s = (slong) sqrt((double) n);
        while (s * s > n) s--;
        while ((s + 1) * (s + 1) <= n) s++;
        if (s * s == n)                       /* n - r^2 = 0 at r = +-s (or r = 0) */
            arb_add_si(S, S, 2 * (s > 0 ? 2 : 1), prec);
        if ((s + 1) * (s + 1) == n + 1)       /* n - r^2 = -1 */
            arb_add_si(S, S, -1 * 2, prec);
        for (k = 1; k <= 2; k++)
        {
            slong K = (k == 1) ? 4 * n : 16 * n;
            double fc = (k == 1) ? ((n & 1) ? -1.0 : 1.0) : -1.0;
            /* r odd, r^2 = K (impossible: K even) or K + 1 */
            s = (slong) sqrt((double) (K + 1));
            while (s * s > K + 1) s--;
            while ((s + 1) * (s + 1) <= K + 1) s++;
            if (s * s == K + 1 && (s & 1))
                arb_add_si(S, S, (slong) (-fc), prec);
        }
    }
    arb_div_si(S, S, n, prec);
    ok = arb_get_unique_fmpz(res, S);
    if (verbose)
        flint_printf("  c(%wd): %s, radius 2^%wd, %.3f s, %d threads\n", n, ok ? "unique integer" : "NOT UNIQUE",
                     (slong) (mag_is_zero(arb_radref(S)) ? -9999 : fmpz_get_si(MAG_EXPREF(arb_radref(S)))),
                     now() - t0, threads);
    arb_clear(S);
    arb_clear(t);
    for (int i = 0; i < threads; i++)
        worker_clear(W + i);
    flint_free(W);
    flint_free(th);
    flint_free(args);
    return ok;
}

int
main(int argc, char ** argv)
{
    if (argc < 2)
    {
        fprintf(stderr, "usage: jcoeff n [-t threads] [-c (check by power series)] [-m p (print c(n) mod p)] [-q]\n");
        return 1;
    }
    slong n = atol(argv[1]);
    int threads = 1, check = 0, quiet = 0;
    ulong pmod = 0;
    for (int i = 2; i < argc; i++)
    {
        if (!strcmp(argv[i], "-t") && i + 1 < argc) threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-c")) check = 1;
        else if (!strcmp(argv[i], "-m") && i + 1 < argc) pmod = strtoul(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-q")) quiet = 1;
    }
    if (n < 1 || 16.0 * n + 1 > 0x1p53)
    {
        fprintf(stderr, "jcoeff: need 1 <= n < 2^49\n");
        return 1;
    }
    {
        slong L = check ? FLINT_MAX(n, NJ) : NJ;
        fmpz * c = _fmpz_vec_init(L + 1);
        fmpz_t v;
        jcoeffs(c, L);
        for (int k = 1; k <= NJ; k++)
        {
            jc[k] = fmpz_get_d(c + k);
            jlog2[k] = log2(jc[k]);
        }
        fmpz_init(v);
        int ok = jcoeff(v, n, threads, !quiet);
        if (!ok)
            return 2;
        if (pmod)
            flint_printf("c(%wd) mod %wu = %wu\n", n, pmod, fmpz_fdiv_ui(v, pmod));
        else if (quiet || fmpz_sizeinbase(v, 10) < 200)
            fmpz_print(v), flint_printf("\n");
        else
            flint_printf("c(%wd) has %wd digits\n", n, (slong) fmpz_sizeinbase(v, 10));
        if (check)
            flint_printf("check against the power series: %s\n", fmpz_equal(v, c + n) ? "ok" : "MISMATCH");
        fmpz_clear(v);
        _fmpz_vec_clear(c, L + 1);
    }
    flint_cleanup();
    return 0;
}
