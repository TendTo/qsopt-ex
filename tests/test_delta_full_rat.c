/*
 * This file is part of QSopt_ex.
 *
 * Consistency test between the mpq_t and rat_t code paths:
 *
 *  - the rat_t LP/MPS readers must produce exactly the same problem data as
 *    the mpq_t readers (fractions, decimals and exponents included);
 *  - QSdelta_full_solver_rat must return exactly the same status, return
 *    code, objective bounds, primal and dual vectors and final precision as
 *    QSdelta_full_solver, both on a rat problem built through the API from
 *    the mpq one and on a rat problem read from file.
 *
 * A few small problems (optimal, unbounded, infeasible) are embedded below.
 * Additional LP or MPS files can be passed on the command line; the format is
 * chosen by the file extension (".mps" for MPS, anything else for LP).
 *
 * Usage: test_delta_full_rat [file.lp|file.mps ...]
 */

#ifdef HAVE_CONFIG_H
# include "config.h"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "QSopt_ex.h"
#include "logging-private.h"

typedef struct {
    const char *name;
    const char *lp;
    int expected_status;
} embedded_problem;

static const embedded_problem problems[] = {
  { "eg_sloan_s1_2_s2_2_k1_2_k2_2_t_2",
    "Problem\n"
    " OA_SL_2-2_2-2_t-2\n"
    "Minimize\n"
    " obj:   V_0_0 +  V_0_1 +  V_0_2 +  V_1_0 +  V_1_1 +  V_1_2 +  V_2_0 +  V_2_1 +  V_2_2\n"
    "Subject To\n"
    " C_0_0:  1/4 V_0_0 + 1/4 V_0_1 + 1/4 V_0_2 + 1/4 V_1_0 + 1/4 V_1_1 + 1/4 V_1_2 + 1/4 V_2_0 + 1/4 V_2_1 + 1/4 V_2_2 >= 0\n"
    " C_0_1:  1/2 V_0_0 - 1/2 V_0_2 + 1/2 V_1_0 - 1/2 V_1_2 + 1/2 V_2_0 - 1/2 V_2_2 = 0\n"
    " C_0_2:  1/4 V_0_0 - 1/4 V_0_1 + 1/4 V_0_2 + 1/4 V_1_0 - 1/4 V_1_1 + 1/4 V_1_2 + 1/4 V_2_0 - 1/4 V_2_1 + 1/4 V_2_2 = 0\n"
    " C_1_0:  1/2 V_0_0 + 1/2 V_0_1 + 1/2 V_0_2 - 1/2 V_2_0 - 1/2 V_2_1 - 1/2 V_2_2 = 0\n"
    " C_1_1:   V_0_0 -  V_0_2 -  V_2_0 +  V_2_2 = 0\n"
    " C_1_2:  1/2 V_0_0 - 1/2 V_0_1 + 1/2 V_0_2 - 1/2 V_2_0 + 1/2 V_2_1 - 1/2 V_2_2 >= 0\n"
    " C_2_0:  1/4 V_0_0 + 1/4 V_0_1 + 1/4 V_0_2 - 1/4 V_1_0 - 1/4 V_1_1 - 1/4 V_1_2 + 1/4 V_2_0 + 1/4 V_2_1 + 1/4 V_2_2 = 0\n"
    " C_2_1:  1/2 V_0_0 - 1/2 V_0_2 - 1/2 V_1_0 + 1/2 V_1_2 + 1/2 V_2_0 - 1/2 V_2_2 >= 0\n"
    " C_2_2:  1/4 V_0_0 - 1/4 V_0_1 + 1/4 V_0_2 - 1/4 V_1_0 + 1/4 V_1_1 - 1/4 V_1_2 + 1/4 V_2_0 - 1/4 V_2_1 + 1/4 V_2_2 >= 0\n"
    "Bounds\n"
    " 1 <= V_0_0\n"
    "End\n",
    QS_LP_OPTIMAL },

  /* Dual of the problem above: free variables and infinite bounds. The
   * solver runs through every mpf precision before trusting unboundedness. */
  { "eg_sloan_s1_2_s2_2_k1_2_k2_2_t_2_dual",
    "Minimize\n"
    " x10\n"
    "Subject To\n"
    " c1:  1/4 x1 + 1/2 x2 + 1/4 x3 + 1/2 x4 +  x5 + 1/2 x6 + 1/4 x7 + 1/2 x8 + 1/4 x9 +  x10 = 1\n"
    " c2:  1/4 x1 - 1/4 x3 + 1/2 x4 - 1/2 x6 + 1/4 x7 - 1/4 x9 <= 1\n"
    " c3:  1/4 x1 - 1/2 x2 + 1/4 x3 + 1/2 x4 -  x5 + 1/2 x6 + 1/4 x7 - 1/2 x8 + 1/4 x9 <= 1\n"
    " c4:  1/4 x1 + 1/2 x2 + 1/4 x3 - 1/4 x7 - 1/2 x8 - 1/4 x9 <= 1\n"
    " c5:  1/4 x1 - 1/4 x3 - 1/4 x7 + 1/4 x9 <= 1\n"
    " c6:  1/4 x1 - 1/2 x2 + 1/4 x3 - 1/4 x7 + 1/2 x8 - 1/4 x9 <= 1\n"
    " c7:  1/4 x1 + 1/2 x2 + 1/4 x3 - 1/2 x4 -  x5 - 1/2 x6 + 1/4 x7 + 1/2 x8 + 1/4 x9 <= 1\n"
    " c8:  1/4 x1 - 1/4 x3 - 1/2 x4 + 1/2 x6 + 1/4 x7 - 1/4 x9 <= 1\n"
    " c9:  1/4 x1 - 1/2 x2 + 1/4 x3 - 1/2 x4 +  x5 - 1/2 x6 + 1/4 x7 - 1/2 x8 + 1/4 x9 <= 1\n"
    "Bounds\n"
    " -inf  <= x1 <= 0\n"
    " x2 free\n"
    " x3 free\n"
    " x4 free\n"
    " x5 free\n"
    " -inf  <= x6 <= 0\n"
    " x7 free\n"
    " -inf  <= x8 <= 0\n"
    " -inf  <= x9 <= 0\n"
    " -inf  <= x10 <= 0\n"
    "End\n",
    QS_LP_UNBOUNDED },

  { "infeasible",
    "Problem\n"
    " infeasible\n"
    "Maximize\n"
    " obj: x + 2 y\n"
    "Subject To\n"
    " c1: x + y <= 1\n"
    " c2: x + y >= 3/2\n"
    " c3: x - y <= 1/3\n"
    "Bounds\n"
    " x free\n"
    " y <= 4\n"
    "End\n",
    QS_LP_INFEASIBLE },

  /* Decimal and exponent coefficients must be read exactly (e.g. 0.1 is
   * 1/10, not the nearest double), and coefficients written without a
   * number must be read as 1. */
  { "decimals",
    "Problem\n"
    " decimals\n"
    "Minimize\n"
    " obj: 0.1 x + y - 1/3 z + 2.5e-3 w\n"
    "Subject To\n"
    " c1: x + 0.3 y + 1/7 z >= 0.7\n"
    " c2: - x + y - w <= 1e2\n"
    " c3: x + y + z + w = 3.25\n"
    "Bounds\n"
    " 0 <= x <= 1.5\n"
    " -5 <= y <= 5\n"
    " -2/3 <= z <= 10\n"
    " -0.1 <= w\n"
    "End\n",
    QS_LP_OPTIMAL },
};

#define N_PROBLEMS ((int) (sizeof (problems) / sizeof (problems[0])))

static int n_tests = 0, n_failed = 0;

static void report (int ok, const char *fmt, const char *name, const char *detail)
{
    n_tests++;
    if (!ok) n_failed++;
    printf ("%s %d - ", ok ? "ok" : "not ok", n_tests);
    printf (fmt, name);
    if (detail && *detail) printf (" (%s)", detail);
    printf ("\n");
    fflush (stdout);
}

static const char *basename_of (const char *path)
{
    const char *s = strrchr (path, '/');
    return s ? s + 1 : path;
}

/* -------------------------------------------------------------------------
 * Problem data comparison
 * ------------------------------------------------------------------------- */

static int count_diff (mpq_t *a, rat_t *b, int n)
{
    int i, d = 0;
    mpq_t t;
    mpq_init (t);
    for (i = 0; i < n; i++) {
        rat_to_mpq (b[i], t);
        if (!mpq_equal (a[i], t)) d++;
    }
    mpq_clear (t);
    return d;
}

/* Number of entries (bounds, objective, matrix, rhs, ranges, senses) that
 * differ between the two problems; -1 if the dimensions differ. */
static int problem_diff (mpq_QSdata *p, rat_QSdata *q)
{
    int nc = mpq_QSget_colcount (p), nr = mpq_QSget_rowcount (p), bad = 0, i;
    int *c1 = 0, *b1 = 0, *i1 = 0, *c2 = 0, *b2 = 0, *i2 = 0;
    char *s1 = 0, *s2 = 0;
    mpq_t *v1 = 0, *h1 = 0, *g1 = 0;
    rat_t *v2 = 0, *h2 = 0, *g2 = 0;
    mpq_t *lb, *ub, *obj;
    rat_t *rlb, *rub, *robj;

    if (nc != rat_QSget_colcount (q) || nr != rat_QSget_rowcount (q))
        return -1;

    lb = mpq_EGlpNumAllocArray (nc); ub = mpq_EGlpNumAllocArray (nc);
    obj = mpq_EGlpNumAllocArray (nc);
    rlb = rat_EGlpNumAllocArray (nc); rub = rat_EGlpNumAllocArray (nc);
    robj = rat_EGlpNumAllocArray (nc);
    mpq_QSget_bounds (p, lb, ub);
    mpq_QSget_obj (p, obj);
    rat_QSget_bounds (q, rlb, rub);
    rat_QSget_obj (q, robj);
    bad += count_diff (lb, rlb, nc) + count_diff (ub, rub, nc) + count_diff (obj, robj, nc);

    mpq_QSget_ranged_rows (p, &c1, &b1, &i1, &v1, &h1, &s1, &g1, 0);
    rat_QSget_ranged_rows (q, &c2, &b2, &i2, &v2, &h2, &s2, &g2, 0);
    bad += count_diff (h1, h2, nr) + count_diff (g1, g2, nr);
    for (i = 0; i < nr; i++) {
        if (s1[i] != s2[i] || c1[i] != c2[i] || b1[i] != b2[i]) bad++;
    }
    if (nr > 0 && !bad) {
        int nz = b1[nr - 1] + c1[nr - 1];
        bad += count_diff (v1, v2, nz);
        for (i = 0; i < nz; i++)
            if (i1[i] != i2[i]) bad++;
    }

    mpq_EGlpNumFreeArray (lb); mpq_EGlpNumFreeArray (ub); mpq_EGlpNumFreeArray (obj);
    rat_EGlpNumFreeArray (rlb); rat_EGlpNumFreeArray (rub); rat_EGlpNumFreeArray (robj);
    mpq_EGlpNumFreeArray (v1); mpq_EGlpNumFreeArray (h1); mpq_EGlpNumFreeArray (g1);
    rat_EGlpNumFreeArray (v2); rat_EGlpNumFreeArray (h2); rat_EGlpNumFreeArray (g2);
    EGfree (c1); EGfree (b1); EGfree (i1); EGfree (s1);
    EGfree (c2); EGfree (b2); EGfree (i2); EGfree (s2);
    return bad;
}

static rat_t *mpq_array_to_rat (mpq_t *a)
{
    size_t i, n = a ? __EGlpNumArraySize (a) : 0;
    rat_t *r = rat_EGlpNumAllocArray (n);
    for (i = 0; i < n; i++) rat_set_mpq (r[i], a[i]);
    return r;
}

/* Exact rat copy of an mpq problem, built through the public API. */
static rat_QSdata *copy_mpq_to_rat (mpq_QSdata *p)
{
    int nc = mpq_QSget_colcount (p), nr = mpq_QSget_rowcount (p), objsense, i;
    int *rowcnt = 0, *rowbeg = 0, *rowind = 0;
    char *sense = 0;
    mpq_t *lb, *ub, *obj, *rowval = 0, *rhs = 0, *range = 0;
    rat_t *rlb, *rub, *robj, *rrowval, *rrhs, *rrange;
    rat_QSdata *q;

    mpq_QSget_objsense (p, &objsense);
    lb = mpq_EGlpNumAllocArray (nc); ub = mpq_EGlpNumAllocArray (nc);
    obj = mpq_EGlpNumAllocArray (nc);
    mpq_QSget_bounds (p, lb, ub);
    mpq_QSget_obj (p, obj);
    mpq_QSget_ranged_rows (p, &rowcnt, &rowbeg, &rowind, &rowval, &rhs, &sense, &range, 0);

    q = rat_QScreate_prob ("rat_copy", objsense);
    rlb = mpq_array_to_rat (lb); rub = mpq_array_to_rat (ub); robj = mpq_array_to_rat (obj);
    for (i = 0; i < nc; i++) rat_QSnew_col (q, robj[i], rlb[i], rub[i], 0);
    rrowval = mpq_array_to_rat (rowval);
    rrhs = mpq_array_to_rat (rhs);
    rrange = mpq_array_to_rat (range);
    rat_QSadd_ranged_rows (q, nr, rowcnt, rowbeg, rowind, (const rat_t *) rrowval,
                           (const rat_t *) rrhs, sense, (const rat_t *) rrange, 0);

    mpq_EGlpNumFreeArray (lb); mpq_EGlpNumFreeArray (ub); mpq_EGlpNumFreeArray (obj);
    mpq_EGlpNumFreeArray (rowval); mpq_EGlpNumFreeArray (rhs); mpq_EGlpNumFreeArray (range);
    rat_EGlpNumFreeArray (rlb); rat_EGlpNumFreeArray (rub); rat_EGlpNumFreeArray (robj);
    rat_EGlpNumFreeArray (rrowval); rat_EGlpNumFreeArray (rrhs); rat_EGlpNumFreeArray (rrange);
    EGfree (rowcnt); EGfree (rowbeg); EGfree (rowind); EGfree (sense);
    return q;
}

/* -------------------------------------------------------------------------
 * Solver comparison
 * ------------------------------------------------------------------------- */

typedef struct {
    int rval, status, nc, nr;
    unsigned precision;
    mpq_t lo, up;
    mpq_t *x, *y;
} solve_result;

static void result_init (solve_result *r, int nc, int nr)
{
    r->nc = nc; r->nr = nr;
    mpq_init (r->lo); mpq_init (r->up);
    r->x = mpq_EGlpNumAllocArray (nc);
    r->y = mpq_EGlpNumAllocArray (nr);
}

static void result_clear (solve_result *r)
{
    mpq_clear (r->lo); mpq_clear (r->up);
    mpq_EGlpNumFreeArray (r->x);
    mpq_EGlpNumFreeArray (r->y);
}

static void solve_mpq (mpq_QSdata *p, const mpq_t delta, solve_result *r)
{
    result_init (r, mpq_QSget_colcount (p), mpq_QSget_rowcount (p));
    QSexact_set_precision (128);
    r->status = 0; r->precision = 0;
    r->rval = QSdelta_full_solver (p, delta, r->x, r->y, r->lo, r->up, NULL,
                                   PRIMAL_SIMPLEX, &r->status, &r->precision, NULL, NULL);
}

static void solve_rat (rat_QSdata *p, const rat_t delta, solve_result *r)
{
    int nc = rat_QSget_colcount (p), nr = rat_QSget_rowcount (p), i;
    rat_t *x = rat_EGlpNumAllocArray (nc), *y = rat_EGlpNumAllocArray (nr);
    rat_t lo, up;

    rat_init (lo); rat_init (up);
    result_init (r, nc, nr);
    QSexact_set_precision (128);
    r->status = 0; r->precision = 0;
    r->rval = QSdelta_full_solver_rat (p, delta, x, y, lo, up, NULL,
                                       PRIMAL_SIMPLEX, &r->status, &r->precision, NULL, NULL);
    rat_to_mpq (lo, r->lo);
    rat_to_mpq (up, r->up);
    for (i = 0; i < nc; i++) rat_to_mpq (x[i], r->x[i]);
    for (i = 0; i < nr; i++) rat_to_mpq (y[i], r->y[i]);
    rat_clear (lo); rat_clear (up);
    rat_EGlpNumFreeArray (x); rat_EGlpNumFreeArray (y);
}

/* Returns 1 if identical; otherwise writes a short explanation to why. */
static int same_result (const solve_result *a, const solve_result *b, char *why, size_t len)
{
    int i, dx = 0, dy = 0;
    if (a->nc != b->nc || a->nr != b->nr) {
        snprintf (why, len, "dimension mismatch");
        return 0;
    }
    for (i = 0; i < a->nc; i++) dx += !mpq_equal (a->x[i], b->x[i]);
    for (i = 0; i < a->nr; i++) dy += !mpq_equal (a->y[i], b->y[i]);
    snprintf (why, len, "rval %d/%d, status %d/%d, precision %u/%u, obj_lo %s, obj_up %s, "
              "x %d/%d differ, y %d/%d differ",
              a->rval, b->rval, a->status, b->status, a->precision, b->precision,
              mpq_equal (a->lo, b->lo) ? "same" : "differs",
              mpq_equal (a->up, b->up) ? "same" : "differs", dx, a->nc, dy, a->nr);
    return a->rval == b->rval && a->status == b->status && a->precision == b->precision &&
           mpq_equal (a->lo, b->lo) && mpq_equal (a->up, b->up) && !dx && !dy;
}

/* -------------------------------------------------------------------------
 * Test drivers
 * ------------------------------------------------------------------------- */

static void test_reader (const char *name, const char *file, const char *fmt)
{
    char desc[512], detail[64] = "";
    mpq_QSdata *pm = mpq_QSread_prob (file, fmt);
    rat_QSdata *pr = rat_QSread_prob (file, fmt);
    int d = -2;

    if (pm && pr) d = problem_diff (pm, pr);
    if (!pm || !pr)
        snprintf (detail, sizeof detail, "read failed: mpq=%s rat=%s",
                  pm ? "ok" : "fail", pr ? "ok" : "fail");
    else if (d < 0)
        snprintf (detail, sizeof detail, "dimensions differ");
    else if (d > 0)
        snprintf (detail, sizeof detail, "%d entries differ", d);
    snprintf (desc, sizeof desc, "%%s: rat %s reader matches mpq reader", fmt);
    report (d == 0, desc, name, detail);

    if (pm) mpq_QSfree_prob (pm);
    if (pr) rat_QSfree_prob (pr);
}

/* Solve with mpq, then with rat on (a) an API copy of the mpq problem and
 * (b) the rat reader's problem, and compare. Each solve gets a fresh problem. */
static void test_solver (const char *name, const char *file, const char *fmt,
                         const char *delta_str, int expected_status)
{
    char desc[512], why[256];
    solve_result rm, rc, rr;
    mpq_t dq;
    rat_t dr;
    mpq_QSdata *pm, *pm_src;
    rat_QSdata *pc, *pr;

    mpq_init (dq);
    mpq_set_str (dq, delta_str, 10);
    mpq_canonicalize (dq);
    rat_init (dr);
    rat_set_mpq (dr, dq);

    pm = mpq_QSread_prob (file, fmt);
    pm_src = mpq_QSread_prob (file, fmt);
    pr = rat_QSread_prob (file, fmt);
    if (!pm || !pm_src || !pr) {
        snprintf (desc, sizeof desc, "%%s: solve with delta=%s", delta_str);
        report (0, desc, name, "could not read problem");
        report (0, desc, name, "could not read problem");
        goto CLEANUP;
    }
    pc = copy_mpq_to_rat (pm_src);

    solve_mpq (pm, dq, &rm);
    solve_rat (pc, dr, &rc);
    solve_rat (pr, dr, &rr);

    snprintf (desc, sizeof desc,
              "%%s: delta=%s, rat solver on API copy matches mpq solver", delta_str);
    report (same_result (&rm, &rc, why, sizeof why), desc, name, why);

    snprintf (desc, sizeof desc,
              "%%s: delta=%s, rat solver on rat-read problem matches mpq solver", delta_str);
    report (same_result (&rm, &rr, why, sizeof why), desc, name, why);

    if (expected_status) {
        snprintf (why, sizeof why, "expected %d, got %d", expected_status, rm.status);
        snprintf (desc, sizeof desc, "%%s: delta=%s, status is as expected", delta_str);
        report (rm.status == expected_status, desc, name, why);
    }

    result_clear (&rm); result_clear (&rc); result_clear (&rr);
    rat_QSfree_prob (pc);

CLEANUP:
    if (pm) mpq_QSfree_prob (pm);
    if (pm_src) mpq_QSfree_prob (pm_src);
    if (pr) rat_QSfree_prob (pr);
    mpq_clear (dq);
    rat_clear (dr);
}

static int write_temp (const char *contents, char *path, size_t len, const char *suffix)
{
    const char *dir = getenv ("TMPDIR");
    int fd;
    FILE *f;

    snprintf (path, len, "%s/qsopt_ex_test_XXXXXX%s", dir && *dir ? dir : "/tmp", suffix);
    fd = mkstemps (path, (int) strlen (suffix));
    if (fd < 0) return 1;
    f = fdopen (fd, "w");
    if (!f) { close (fd); return 1; }
    fputs (contents, f);
    fclose (f);
    return 0;
}

/* The "decimals" problem must be read exactly by the rat reader. */
static void test_exact_decimals (const char *file)
{
    rat_QSdata *pr = rat_QSread_prob (file, "LP");
    int ok = 0;
    char detail[128] = "";

    if (pr) {
        rat_t *obj = rat_EGlpNumAllocArray (4);
        rat_QSget_obj (pr, obj);
        /* objective: 0.1 x + y - 1/3 z + 2.5e-3 w */
        ok = rat_cmp_si (obj[0], 1, 10) == 0 && rat_cmp_si (obj[1], 1, 1) == 0 &&
             rat_cmp_si (obj[2], -1, 3) == 0 && rat_cmp_si (obj[3], 1, 400) == 0;
        if (!ok)
            snprintf (detail, sizeof detail, "got %.17g %.17g %.17g %.17g",
                      rat_to_d (obj[0]), rat_to_d (obj[1]), rat_to_d (obj[2]), rat_to_d (obj[3]));
        rat_EGlpNumFreeArray (obj);
        rat_QSfree_prob (pr);
    } else {
        snprintf (detail, sizeof detail, "read failed");
    }
    report (ok, "%s: rat reader parses 0.1, 1, -1/3 and 2.5e-3 exactly", "decimals", detail);
}

int main (int ac, char **av)
{
    static const char *deltas[] = { "0", "1/1000" };
    char lp_path[4096], mps_path[4096];
    int i, k;

    QSexactStart ();

    for (i = 0; i < N_PROBLEMS; i++) {
        const embedded_problem *pb = &problems[i];
        mpq_QSdata *pm;

        if (write_temp (pb->lp, lp_path, sizeof lp_path, ".lp")) {
            report (0, "%s: could not write temporary LP file", pb->name, NULL);
            continue;
        }
        test_reader (pb->name, lp_path, "LP");

        /* Round-trip through MPS to exercise the MPS reader too. */
        mps_path[0] = '\0';
        pm = mpq_QSread_prob (lp_path, "LP");
        if (pm && !write_temp ("", mps_path, sizeof mps_path, ".mps") &&
            !mpq_QSwrite_prob (pm, mps_path, "MPS")) {
            test_reader (pb->name, mps_path, "MPS");
        } else {
            report (0, "%s: could not write temporary MPS file", pb->name, NULL);
        }
        if (pm) mpq_QSfree_prob (pm);

        if (!strcmp (pb->name, "decimals")) test_exact_decimals (lp_path);

        for (k = 0; k < (int) (sizeof deltas / sizeof deltas[0]); k++)
            test_solver (pb->name, lp_path, "LP", deltas[k], pb->expected_status);

        unlink (lp_path);
        if (mps_path[0]) unlink (mps_path);
    }

    /* Extra problem files from the command line. */
    for (i = 1; i < ac; i++) {
        const char *ext = strrchr (av[i], '.');
        const char *fmt = ext && !strcmp (ext, ".mps") ? "MPS" : "LP";
        test_reader (basename_of (av[i]), av[i], fmt);
        test_solver (basename_of (av[i]), av[i], fmt, "0", 0);
    }

    printf ("1..%d\n", n_tests);
    QSexactClear ();
    return n_failed ? EXIT_FAILURE : EXIT_SUCCESS;
}
