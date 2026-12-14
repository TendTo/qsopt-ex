/*
 * This file is part of QSopt_ex.
 *
 * Tests for the rat_t infinity sentinel (rat_set_infinity/rat_set_ninfinity).
 *
 * The sentinel must behave exactly like the finite bound rat_INFTY/rat_NINFTY
 * (+/-1e150, identical to mpq_ILL_MAXDOUBLE/mpq_ILL_MINDOUBLE) in every
 * comparison and conversion, must not crash, and comparisons must not modify
 * their arguments. Also covers two memory-management fixes in rationals.c.
 */

#ifdef HAVE_CONFIG_H
# include "config.h"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "QSopt_ex.h"
#include "logging-private.h"

#define TEST_COUNT 12

static int t = 0, n_failed = 0;

static void report (int ok, const char *desc)
{
    if (!ok) n_failed++;
    printf ("%s %d - %s\n", ok ? "ok" : "not ok", ++t, desc);
}

int main (void)
{
    rat_t inf, ninf, r, big;
    mpq_t q, five;
    mpf_t f, f_ref;
    char *s, *s_ref;

    QSexactStart ();
    printf ("1..%u\n", TEST_COUNT);

    rat_init (inf); rat_init (ninf); rat_init (r); rat_init (big);
    mpq_init (q); mpq_init (five);
    mpf_init (f); mpf_init (f_ref);
    rat_set_infinity (inf);
    rat_set_ninfinity (ninf);
    mpq_set_si (five, 5, 1);

    /* 1 */
    rat_to_mpq (rat_INFTY, q);
    report (rat_is_gmp (rat_INFTY) && mpq_equal (q, mpq_ILL_MAXDOUBLE),
            "rat_INFTY equals mpq_ILL_MAXDOUBLE");

    /* 2 */
    {
        int ok;
        rat_to_mpq (inf, q);
        ok = mpq_equal (q, mpq_ILL_MAXDOUBLE);
        rat_to_mpq (ninf, q);
        ok = ok && mpq_equal (q, mpq_ILL_MINDOUBLE);
        report (ok, "rat_to_mpq maps the sentinels to +/-ILL_MAXDOUBLE");
    }

    /* 3 */
    /* mpq_ILL_MAXDOUBLE is slightly below the double 1e150, and mpq_get_d
     * truncates, so compare with the mpq conversion rather than 1e150. */
    report (rat_to_d (inf) == mpq_get_d (mpq_ILL_MAXDOUBLE) &&
            rat_to_d (ninf) == mpq_get_d (mpq_ILL_MINDOUBLE),
            "rat_to_d maps the sentinels like mpq_get_d(+/-ILL_MAXDOUBLE)");

    /* 4 */
    mpq_set_rat (q, inf);
    report (mpz_sgn (mpq_denref (q)) > 0 && mpq_equal (q, mpq_ILL_MAXDOUBLE),
            "mpq_set_rat maps the sentinel to a valid mpq equal to ILL_MAXDOUBLE");

    /* 5 */
    mpf_set_rat (f, inf);
    mpf_set_q (f_ref, mpq_ILL_MAXDOUBLE);
    report (mpf_cmp (f, f_ref) == 0, "mpf_set_rat maps the sentinel to ILL_MAXDOUBLE");

    /* 6 */
    s = rat_get_str (inf);
    s_ref = mpq_get_str (NULL, 10, mpq_ILL_MAXDOUBLE);
    report (strcmp (s, s_ref) == 0, "rat_get_str prints the sentinel as ILL_MAXDOUBLE");
    EGfree (s);
    free (s_ref);

    /* 7 */
    mpq_set_d (q, 2e150);
    rat_set_mpq (big, q);
    report (rat_cmp (inf, ninf) > 0 && rat_cmp (ninf, inf) < 0 &&
            rat_cmp (inf, rat_INFTY) == 0 && rat_cmp (ninf, rat_NINFTY) == 0 &&
            rat_cmp (inf, big) < 0,
            "rat_cmp orders the sentinels as +/-1e150");

    /* 8 */
    report (rat_cmp_si (inf, 0, 1) > 0 && rat_cmp_si (ninf, 0, 1) < 0 &&
            rat_cmp_int32 (inf, 7, 3) > 0 && rat_cmp_int32 (ninf, 7, 3) < 0,
            "rat_cmp_si/rat_cmp_int32 handle the sentinels");

    /* 9 */
    report (rat_cmp_mpq (inf, five) > 0 && rat_cmp_mpq (ninf, five) < 0 &&
            rat_cmp_mpq (inf, mpq_ILL_MAXDOUBLE) == 0 &&
            rat_cmp_mpq (ninf, mpq_ILL_MINDOUBLE) == 0 &&
            mpq_cmp_si (five, 5, 1) == 0,
            "rat_cmp_mpq handles the sentinels and leaves q unchanged");

    /* 10 */
    rat_set_infinity (r);
    (void) rat_cmp (r, rat_INFTY);
    (void) rat_cmp (rat_zeroLpNum, r);
    report (rat_is_infinity (r), "rat_cmp does not modify its arguments");

    /* 11: overwriting a GMP-backed value with a small one through
     * rat_set_mpq_prenormalize must release the GMP number. */
    {
        int ok;
        mpq_set_d (q, 1e100);
        rat_set_mpq_prenormalize (r, q);
        ok = rat_is_gmp (r);
        mpq_set_si (q, 3, 7);
        rat_set_mpq_prenormalize (r, q);
        ok = ok && rat_is_rat32 (r) && rat_cmp_si (r, 3, 7) == 0;
        report (ok, "rat_set_mpq_prenormalize switches from GMP to rat32 storage");
    }

    /* 12: the float parser allocates the internal string buffer, which
     * QSexactClear must then free (it used to call EGmalloc on it). */
    {
        int ok = rat_set_from_float_string (r, "1.25e3") == 0 &&
                 rat_cmp_si (r, 1250, 1) == 0;
        rat_clear (inf); rat_clear (ninf); rat_clear (r); rat_clear (big);
        mpq_clear (q); mpq_clear (five);
        mpf_clear (f); mpf_clear (f_ref);
        QSexactClear ();
        report (ok, "float string parser works and QSexactClear frees its buffer");
    }

    return n_failed ? EXIT_FAILURE : EXIT_SUCCESS;
}
