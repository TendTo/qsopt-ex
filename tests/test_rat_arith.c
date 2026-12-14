/*
 * This file is part of QSopt_ex.
 *
 * Differential test of the rat_t rational arithmetic against GMP mpq_t.
 *
 * Random operands are drawn from several regimes (small fractions, values
 * around the 32-bit/GMP representation boundary, large GMP-backed values and
 * +/-1e150) and every rat_* result is compared exactly with the mpq_* result.
 *
 * Usage: test_rat_arith [iterations]
 */

#ifdef HAVE_CONFIG_H
# include "config.h"
#endif

#include <stdio.h>
#include <stdlib.h>

#include "QSopt_ex.h"

#define TEST_COUNT 12
#define MAX_REPORTED 5

/* Deterministic xorshift64 generator, so failures are reproducible. */
static unsigned long long rng_state = 88172645463325252ULL;
static unsigned long long rnd (void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return rng_state;
}

/* rat32 values can hold numerators and denominators up to 2^30 - 1. */
#define RAT32_MAX ((1L << 30) - 1)

static void random_mpq (mpq_t q)
{
    long n, d;
    switch (rnd () % 8) {
    case 0:  /* small fraction */
        n = (long) (rnd () % 21) - 10;
        d = 1 + (long) (rnd () % 10);
        break;
    case 1:  /* small integer */
        n = (long) (rnd () % 2001) - 1000;
        d = 1;
        break;
    case 2:  /* numerator around the rat32 limit */
        n = RAT32_MAX - 2 + (long) (rnd () % 6);
        if (rnd () & 1) n = -n;
        d = (rnd () % 3) ? 1 : 1 + (long) (rnd () % 5);
        break;
    case 3:  /* denominator around the rat32 limit */
        n = (long) (rnd () % 2001) - 1000;
        d = RAT32_MAX - 2 + (long) (rnd () % 6);
        break;
    case 4:  /* large, GMP-backed (optionally squared) */
        n = (long) (rnd () >> 1) * ((rnd () & 1) ? 1 : -1);
        d = 1 + (long) (rnd () >> 2);
        mpq_set_si (q, n, (unsigned long) d);
        mpq_canonicalize (q);
        if (rnd () & 1) mpq_mul (q, q, q);
        return;
    case 5:  /* medium fraction */
        n = (long) (rnd () % 65536) - 32768;
        d = 1 + (long) (rnd () % 65536);
        break;
    case 6:  /* the finite "infinity" used for bounds */
        mpq_set (q, (rnd () & 1) ? mpq_ILL_MAXDOUBLE : mpq_ILL_MINDOUBLE);
        return;
    default:
        n = 0;
        d = 1;
        break;
    }
    mpq_set_si (q, n, (unsigned long) d);
    mpq_canonicalize (q);
}

/* Assign q to r, alternating between the two conversion entry points. */
static void set_rat (rat_t r, const mpq_t q)
{
    if (rnd () & 1)
        rat_set_mpq (r, q);
    else
        rat_set_mpq_prenormalize (r, q);
}

enum { OP_ADD, OP_SUB, OP_MUL, OP_DIV, OP_NEG, OP_ABS,
       OP_ADD_ALIAS, OP_SUB_ALIAS, OP_DIV_ALIAS, OP_COUNT };

static const char *op_name[OP_COUNT] = {
    "rat_add", "rat_sub", "rat_mul", "rat_div", "rat_neg", "rat_set_abs",
    "rat_add (result aliases 1st operand)",
    "rat_sub (result aliases 2nd operand)",
    "rat_div (result aliases 2nd operand)"
};

static long op_fail[OP_COUNT];

static void check (int op, rat_t got, mpq_t expect, mpq_t a, mpq_t b)
{
    mpq_t g;
    mpq_init (g);
    rat_to_mpq (got, g);
    if (!mpq_equal (g, expect)) {
        if (op_fail[op] < MAX_REPORTED)
            gmp_printf ("# %s: a=%Qd b=%Qd expected=%Qd got=%Qd\n",
                        op_name[op], a, b, expect, g);
        op_fail[op]++;
    }
    mpq_clear (g);
}

int main (int ac, char **av)
{
    long n_iter = 200000, i;
    long cmp_fail = 0, sgn_fail = 0, to_d_fail = 0, mpf_fail = 0, any_fail = 0;
    int t = 0, op;
    mpq_t a, b, e;
    rat_t ra, rb, rr;

    if (ac > 1) n_iter = atol (av[1]);
    if (n_iter <= 0) {
        fprintf (stderr, "Usage: %s [iterations]\n", av[0]);
        return EXIT_FAILURE;
    }

    QSexactStart ();
    printf ("1..%u\n", TEST_COUNT);

    mpq_init (a); mpq_init (b); mpq_init (e);
    rat_init (ra); rat_init (rb); rat_init (rr);

    for (i = 0; i < n_iter; i++) {
        random_mpq (a);
        random_mpq (b);
        set_rat (ra, a);
        set_rat (rb, b);

        rat_add (rr, ra, rb); mpq_add (e, a, b); check (OP_ADD, rr, e, a, b);
        rat_sub (rr, ra, rb); mpq_sub (e, a, b); check (OP_SUB, rr, e, a, b);
        rat_mul (rr, ra, rb); mpq_mul (e, a, b); check (OP_MUL, rr, e, a, b);
        if (mpq_sgn (b)) {
            rat_div (rr, ra, rb); mpq_div (e, a, b); check (OP_DIV, rr, e, a, b);
        }
        rat_neg (rr, ra); mpq_neg (e, a); check (OP_NEG, rr, e, a, b);
        rat_set_abs (rr, ra); mpq_abs (e, a); check (OP_ABS, rr, e, a, b);

        rat_set (rr, ra); rat_add (rr, rr, rb);
        mpq_add (e, a, b); check (OP_ADD_ALIAS, rr, e, a, b);
        rat_set (rr, rb); rat_sub (rr, ra, rr);
        mpq_sub (e, a, b); check (OP_SUB_ALIAS, rr, e, a, b);
        if (mpq_sgn (b)) {
            rat_set (rr, rb); rat_div (rr, ra, rr);
            mpq_div (e, a, b); check (OP_DIV_ALIAS, rr, e, a, b);
        }

        {
            int c1 = rat_cmp (ra, rb), c2 = mpq_cmp (a, b);
            if ((c1 > 0) != (c2 > 0) || (c1 < 0) != (c2 < 0)) {
                if (cmp_fail < MAX_REPORTED)
                    gmp_printf ("# rat_cmp: a=%Qd b=%Qd rat=%d mpq=%d\n", a, b, c1, c2);
                cmp_fail++;
            }
        }
        if (rat_sgn (ra) != mpq_sgn (a)) {
            if (sgn_fail < MAX_REPORTED) gmp_printf ("# rat_sgn: a=%Qd\n", a);
            sgn_fail++;
        }
        if (rat_to_d (ra) != mpq_get_d (a)) {
            if (to_d_fail < MAX_REPORTED) gmp_printf ("# rat_to_d: a=%Qd\n", a);
            to_d_fail++;
        }
    }

    for (op = 0; op < OP_COUNT; op++) {
        any_fail += op_fail[op];
        printf ("%s %d - %s matches mpq (%ld failures)\n",
                op_fail[op] ? "not ok" : "ok", ++t, op_name[op], op_fail[op]);
    }
    printf ("%s %d - rat_cmp/rat_sgn match mpq (%ld/%ld failures)\n",
            cmp_fail || sgn_fail ? "not ok" : "ok", ++t, cmp_fail, sgn_fail);
    printf ("%s %d - rat_to_d matches mpq_get_d (%ld failures)\n",
            to_d_fail ? "not ok" : "ok", ++t, to_d_fail);

    /* mpf_set_rat must produce the same mpf as mpf_set_q, so that the
     * floating-point subproblems built by the rat and mpq solvers agree. */
    {
        static const unsigned precs[] = { 64, 128, 192, 288, 432, 648 };
        mpf_t fa, fb;
        unsigned k;
        mpf_init (fa); mpf_init (fb);
        for (k = 0; k < sizeof (precs) / sizeof (precs[0]); k++) {
            QSexact_set_precision (precs[k]);
            mpf_set_prec (fa, precs[k]);
            mpf_set_prec (fb, precs[k]);
            for (i = 0; i < n_iter / 10 + 1; i++) {
                random_mpq (a);
                rat_set_mpq (ra, a);
                mpf_set_q (fa, a);
                mpf_set_rat (fb, ra);
                if (mpf_cmp (fa, fb)) {
                    if (mpf_fail < MAX_REPORTED)
                        gmp_printf ("# mpf_set_rat @%u bits: a=%Qd\n", precs[k], a);
                    mpf_fail++;
                }
            }
        }
        mpf_clear (fa); mpf_clear (fb);
    }
    printf ("%s %d - mpf_set_rat matches mpf_set_q (%ld failures)\n",
            mpf_fail ? "not ok" : "ok", ++t, mpf_fail);

    any_fail += cmp_fail + sgn_fail + to_d_fail + mpf_fail;

    mpq_clear (a); mpq_clear (b); mpq_clear (e);
    rat_clear (ra); rat_clear (rb); rat_clear (rr);
    QSexactClear ();
    return any_fail ? EXIT_FAILURE : EXIT_SUCCESS;
}
