/** @file
 *  @ingroup DeltaSolver */
/** @addtogroup DeltaSolver
 *  @{ */

#ifdef HAVE_CONFIG_H
# include "config.h"
#endif

#include "delta_full_rat.h"
#include "delta_rat.h"
#include "exact_basis_rat.h"

#include "qstruct_dbl.h"
#include "qstruct_mpf.h"

#include "basis_rat.h"
#include "exact.h"
#include "except.h"
#include "editor_dbl.h"
#include "editor_mpf.h"
#include "eg_macros.h"
#include "eg_timer.h"
#include "eg_numutil_rat.h"
#include "fct_rat.h"
#include "qsopt_mpf.h"
#include "qsopt_dbl.h"
#include "qsopt_rat.h"
#include "simplex_rat.h"
#include "dump.h"

#include <assert.h>

// Source size is known, because it was allocated using __EGlpNumAllocArray.
// Target size is not known - this must be part of the function contract.
static void copy_array (rat_t * const target,
                 const rat_t * const source)
{
  unsigned sz = __EGlpNumArraySize (source);
  while (sz--)
    rat_set (target[sz], source[sz]);
}

/* ========================================================================= */
/** @brief print into screen (if enable) a message indicating that we have
 * successfully prove infeasibility, and save (if y is non
 * NULL ) the dual ray solution provided in y_rat.
 * @param p_rat the problem data.
 * @param y where to store the optimal dual solution (if not null).
 * @param y_rat  the optimal dual solution.
 * */
/* ========================================================================= */
static void infeasible_output (rat_QSdata * p_rat,
                               rat_t * const y,
                               const rat_t * const y_rat)
{
  if (p_rat->simplex_display)
  {
    QSlog("Problem is infeasible");
  }
  if (y)
  {
    copy_array (y, y_rat);
  }
}

/* ========================================================================= */
/** @brief print into screen (if enable) a message indicating that we have
 * successfully proven unboundedness.
 * @param p_rat the problem data.
 * */
/* ========================================================================= */
static void unbounded_output (rat_QSdata * p_rat)
{
  if (p_rat->simplex_display)
  {
    QSlog("Problem is unbounded");
  }
}

/* ========================================================================= */
/** @brief print into screen (if enable) a message indicating that we have
 * successfully proven optimality.
 * @param p_rat the problem data.
 * */
/* ========================================================================= */
static void optimal_output (rat_QSdata * p_rat)
{
  if (p_rat->simplex_display)
  {
    QSlog("Found optimal solution");
  }
}

/* ========================================================================= */
/** @brief print into screen (if enable) a message indicating that we have
 * successfully proven delta-optimality.
 * @param p_rat the problem data.
 * */
/* ========================================================================= */
static void delta_optimal_output (rat_QSdata * p_rat)
{
  if (p_rat->simplex_display)
  {
    QSlog("Found delta-optimal solution");
  }
}

/* ========================================================================= */
/** @brief copy the dual solution out of p_rat.
 * @param y where to store the feasible dual solution.
 * @param p_rat the problem data.
 * */
/* ========================================================================= */
static int copy_y (rat_t * const y,
                   const rat_QSdata * p_rat)
{
  int rval = 0;
  int i, col;
  rat_lpinfo* lp = p_rat->lp;

  // QSexact_basis_status() has already been called, so we have the basis,
  // and the y value (piz).
  for (i = 0; i < lp->nrows; i++)
  {
    rat_EGlpNumCopy (y[i], lp->piz[i]);
  }

CLEANUP:

  EG_RETURN (rval);
}

// There is simply no way to use rat___EGlpNumInnProd, because it requires
// result to be an rat_t* (__rat_struct(*)[1]), which is impossible starting
// from an rat_t (__rat_struct[1]) parameter (__rat_struct*).
static void my_inner_prod (rat_t result, rat_t *const a, rat_t *const b, const size_t len)
{
  rat_EGlpNumZero(result);
  for (size_t i = len; i--;)
  {
    rat_EGlpNumAddInnProdTo(result, a[i], b[i]);
  }
}

static int QSdelta_full_basis_status (int *status_type,
                                      int retry_get_infeas_array,
                                      rat_QSdata * p_rat,
                                      int *status,
                                      QSbasis * const basis,
                                      const int msg_lvl,
                                      const rat_t delta,
                                      rat_t * const x,
                                      rat_t * const y,
                                      rat_t obj_lo,
                                      rat_t obj_up,
                                      rat_t *obj_coefs,
                                      rat_t *rhs_coefs,
                                      int *have_primal,
                                      int *have_dual,
                                      unsigned precision,
                                      delta_full_rat_callback_t delta_callback,
                                      void *callback_data)
{
  int rval = 0;
  rat_t *y_rat = 0;
  rat_t diff;

  rat_EGlpNumInitVar (diff);
  *status_type = 0;

  MESSAGE (msg_lvl, "Basis hash is 0x%016lX", QSexact_basis_hash(basis));
  EGcallD(QSexact_basis_status_rat (p_rat, status, basis, msg_lvl, NULL));
  if (QS_LP_INFEASIBLE == *status)
  {
    y_rat = rat_EGlpNumAllocArray (p_rat->qslp->nrows);
    int rat_QSget_infeas_array_rval = rat_QSget_infeas_array (p_rat, y_rat);
    if (rat_QSget_infeas_array_rval)
    {
      if (retry_get_infeas_array)
      {
        *status_type = 2;
        goto CLEANUP;
      }
      else
        EGcallD (rat_QSget_infeas_array_rval);
    }
    if (QSexact_infeasible_test_rat (p_rat, y_rat)) {
      infeasible_output (p_rat, y, y_rat);
      *status_type = 1;
      goto CLEANUP;
    } else {
      // TODO: If we know it is not infeasible, can't we use the current solution to capture a possible delta-optimal solution?
      *status_type = 0;
      goto CLEANUP;
    }
  }
  else if (QS_LP_UNBOUNDED == *status)
  {
    // TODO: return certificate of unboundedness?
    unbounded_output (p_rat);
    *status_type = 1;
    goto CLEANUP;
  }
  else
  {
    int changed = 0;
    if (QS_LP_OPTIMAL == *status || p_rat->lp->probstat.primal_feasible)
    {
      assert (p_rat->lp->basisstat.primal_feasible);
      EGcallD (QSdelta_copy_x_rat (x, NULL, p_rat));
      rat_t primal_obj;
      rat_init (primal_obj);
      my_inner_prod (primal_obj, obj_coefs, x, p_rat->qslp->nstruct);
#ifndef NDEBUG
      rat_ILLfct_compute_pobj (p_rat->lp);
      if (p_rat->qslp->objsense == QS_MAX) {
        rat_neg(p_rat->lp->pobjval, p_rat->lp->pobjval);
      }
      if (rat_cmp (p_rat->lp->pobjval, primal_obj) != 0)
      {
        MESSAGE (msg_lvl, "Oops: p_rat->lp->pobjval = %lf but primal_obj = %lf",
                 rat_get_d (p_rat->lp->pobjval),
                 rat_get_d (primal_obj));
      }
      assert (rat_cmp (p_rat->lp->pobjval, primal_obj) == 0);
#endif
      if (!*have_primal ||
          (p_rat->qslp->objsense == QS_MIN ? rat_cmp (primal_obj, obj_up) < 0
                                           : rat_cmp (primal_obj, obj_lo) > 0))
      {
        changed = 1;
        rat_set (p_rat->qslp->objsense == QS_MIN ? obj_up : obj_lo,
                 primal_obj);
        MESSAGE (msg_lvl, "Primal feasible: set %s to %lf",
                 p_rat->qslp->objsense == QS_MIN ? "obj_up" : "obj_lo",
                 rat_get_d (primal_obj));
      }
      rat_clear (primal_obj);
      *have_primal = 1;
    }
    if (QS_LP_OPTIMAL == *status || p_rat->lp->probstat.dual_feasible)
    {
      assert (p_rat->lp->basisstat.dual_feasible);
      EGcallD (copy_y (y, p_rat));
      rat_ILLfct_compute_dobj (p_rat->lp);
      if (p_rat->qslp->objsense == QS_MAX) {
        rat_neg(p_rat->lp->dobjval, p_rat->lp->dobjval);
      }
      if (!*have_dual ||
          (p_rat->qslp->objsense == QS_MIN
            ? rat_cmp (p_rat->lp->dobjval, obj_lo) > 0
            : rat_cmp (p_rat->lp->dobjval, obj_up) < 0))
      {
        changed = 1;
        rat_set (p_rat->qslp->objsense == QS_MIN ? obj_lo : obj_up,
                 p_rat->lp->dobjval);
        MESSAGE (msg_lvl, "Dual feasible: set %s to %lf",
                 p_rat->qslp->objsense == QS_MIN ? "obj_lo" : "obj_up",
                 rat_get_d (p_rat->lp->dobjval));
        // QSlog ("bz:");
        // rat_QSdump_bz (p_rat);
        // QSlog ("piz:");
        // rat_QSdump_piz (p_rat);
      }
      *have_dual = 1;
    }
#if 0
    if (QS_LP_OPTIMAL == *status)
    {
      // Shortcut: can avoid difference check
      optimal_output (p_rat);
      *status_type = 1;
      goto CLEANUP;
    }
#endif
    if (changed && *have_primal && *have_dual)
    {
      // Could be optimal or delta-optimal
      rat_sub (diff, obj_up, obj_lo);
      assert (rat_sgn (diff) >= 0);
      if (rat_sgn (diff) == 0)
      {
        // Optimal
        optimal_output (p_rat);
        *status = QS_LP_OPTIMAL;
        *status_type = 1;
        goto CLEANUP;
      }
      else if (rat_cmp (diff, delta) <= 0)
      {
        // Delta-optimal
        delta_optimal_output (p_rat);
        *status = QS_LP_DELTA_OPTIMAL;
        *status_type = 1;
        goto CLEANUP;
      }
      else if (NULL != delta_callback)
      {
        delta_callback (p_rat, x, y, obj_lo, obj_up, diff, delta, precision, callback_data);
      }
    }
  }

CLEANUP:
  rat_EGlpNumFreeArray (y_rat);
  rat_EGlpNumClearVar (diff);
  EG_RETURN (rval);  
}

/* ========================================================================= */
/** @brief Given an rat_QSdata problem, solve the corresponding
 * delta-optimality problem exactly.
 * @param p_rat problem for which to determine delta-optimality exactly.
 * @param delta the delta to use for determining delta-optimality; the maximum
 * distance to optimality.
 * @param x we store here a primal feasible solution to the problem (if primal
 * feasibility established).
 * @param y we store here a dual feasible solution to the problem (if dual
 * feasibility established), or a certificate of infeasibility for the problem
 * (if infeasibility established).
 * @param obj_lo we store here a lower bound on the objective (if established).
 * @param obj_up we store here an upper bound on the objective (if established).
 * @param ebasis if not null, use the given basis to start the iteration of
 * simplex, and store here the final basis (where applicable).
 * @param simplexalgo whether to use primal or dual simplex while solving the
 * delta-optimality problem.
 * @param status pointer to the integer where we will return the status of the
 * problem, either optimal, delta-optimal, unbounded, or infeasible (we could
 * also return time out).
 * @param delta_callback if not null, will be called if a delta-satisfying
 * result is found for some value greater than delta.
 * @param callback_data additional parameter to be passed to delta_callback.
 * @return zero on success, non-zero otherwise. */
int QSdelta_full_solver_rat (rat_QSdata * p_rat,
                         const rat_t delta,
                         rat_t * const x,
                         rat_t * const y,
                         rat_t obj_lo,
                         rat_t obj_up,
                         QSbasis * const ebasis,
                         int simplexalgo,
                         int *status,
                         unsigned * last_precision,
                         delta_full_rat_callback_t delta_callback,
                         void *callback_data)
{
  /* local variables */
  int last_status = 0, last_iter = 0;
  QSbasis *basis = 0;
  unsigned precision = EGLPNUM_PRECISION;
  if (last_precision) *last_precision = sizeof(double) * 8;
  int rval = 0,
    it = QS_EXACT_MAX_ITER;
  dbl_QSdata *p_dbl = 0;
  mpf_QSdata *p_mpf = 0;
  double *x_dbl = 0,
   *y_dbl = 0;
  mpf_t *x_mpf = 0,
   *y_mpf = 0;
  int have_primal = 0, have_dual = 0;
  rat_t *obj_coefs = 0,
        *rhs_coefs = 0;
  rat_t zero;

  *status = QS_LP_UNSOLVED;
  rat_EGlpNumInitVar (zero);  // Inits to zero

  if (!p_rat || !p_rat->qslp)
  {
    QSlog("LP data not available");
    rval = 1;
    goto CLEANUP;
  }
  int const msg_lvl = __QS_SB_VERB <= DEBUG ? 0: (1 - p_rat->simplex_display) * 10000;
  rat_set_si(obj_lo, 0, 1);  // Result is exact unless returning actual
  rat_set_si(obj_up, 0, 1);  // objective function value
  /* save the problem if we are really debugging */
  if(DEBUG >= __QS_SB_VERB)
  {
    EGcallD(rat_QSwrite_prob(p_rat, "qsxprob.lp","LP"));
  }
  /* Get objective function and RHS */
  obj_coefs = rat_EGlpNumAllocArray (p_rat->qslp->nstruct);
  EGcallD (rat_QSget_obj (p_rat, obj_coefs));
  rhs_coefs = rat_EGlpNumAllocArray (p_rat->qslp->nrows);
  EGcallD (rat_QSget_rhs (p_rat, rhs_coefs));
  /* try first with doubles */
  if (p_rat->simplex_display || DEBUG >= __QS_SB_VERB)
  {
    QSlog("Trying double precision");
  }
  p_dbl = QScopy_prob_rat_dbl (p_rat, "dbl_problem");
  if(__QS_SB_VERB <= DEBUG && !p_dbl->simplex_display) p_dbl->simplex_display = 1;
  if (ebasis && ebasis->nstruct)
    dbl_QSload_basis (p_dbl, ebasis);
  if (dbl_ILLeditor_solve (p_dbl, simplexalgo))
  {
    MESSAGE(p_rat->simplex_display ? 0: __QS_SB_VERB,
            "double approximation failed, code %d, "
            "continuing in extended precision", rval);
    goto MPF_PRECISION;
  }
  EGcallD(dbl_QSget_status (p_dbl, status));
  if ((*status == QS_LP_INFEASIBLE) &&
      (p_dbl->lp->final_phase != PRIMAL_PHASEI) &&
      (p_dbl->lp->final_phase != DUAL_PHASEII))
    dbl_QSopt_primal (p_dbl, status);
  EGcallD(dbl_QSget_status (p_dbl, status));
  last_status = *status;
  EGcallD(dbl_QSget_itcnt(p_dbl, 0, 0, 0, 0, &last_iter));
  /* deal with the problem depending on what status we got from our optimizer */
  if (QS_LP_OPTIMAL == *status || QS_LP_UNBOUNDED == *status || QS_LP_INFEASIBLE == *status)
  {
    basis = dbl_QSget_basis (p_dbl);
    int status_type = 0;
    EGcallD (QSdelta_full_basis_status (&status_type, 1, p_rat, status, basis, msg_lvl,
                                        delta, x, y, obj_lo, obj_up, obj_coefs, rhs_coefs,
                                        &have_primal, &have_dual, sizeof(double) * 8,
                                        delta_callback, callback_data));
    MESSAGE(msg_lvl, "QSdelta_full_basis_status returned with status_type = %d, *status = %d",
            status_type, *status);
    if (status_type == 2)
    {
      MESSAGE(p_rat->simplex_display ? 0 : __QS_SB_VERB, "double approximation"
              " failed, code %d, continuing in extended precision", rval);
      goto MPF_PRECISION;
    }
    else if (status_type)
    {
      MESSAGE(msg_lvl, "Basis status determination made, quitting");
      goto CLEANUP;
    }
  }
  else
  {
    MESSAGE (msg_lvl, "Floating-point solver reports failure; trying next precision");
  }
  IFMESSAGE(p_rat->simplex_display,"Retrying in extended precision");
  /* if we reach this point, then we have to keep going, we use the previous
   * basis ONLY if the previous precision thinks that it has the optimal
   * solution, otherwise we start from scratch. */
  precision = 128;
  MPF_PRECISION:
  dbl_QSfree_prob (p_dbl);
  p_dbl = 0;
  /* try with multiple precision floating points */
  for (; it--; precision = (unsigned) (precision * 1.5))
  {
    if (last_precision) *last_precision = precision;
    QSexact_set_precision (precision);
    if (p_rat->simplex_display || DEBUG >= __QS_SB_VERB)
    {
      QSlog("Trying mpf with %u bits", precision);
    }
    p_mpf = QScopy_prob_rat_mpf (p_rat, "mpf_problem");
    if(DEBUG >= __QS_SB_VERB)
    {
      EGcallD(mpf_QSwrite_prob(p_mpf, "qsxprob.mpf.lp","LP"));
    }
    if(__QS_SB_VERB <= DEBUG && !p_mpf->simplex_display) p_mpf->simplex_display = 1;
    simplexalgo = PRIMAL_SIMPLEX;
    if(!last_iter) last_status = QS_LP_UNSOLVED;
    if(last_status == QS_LP_OPTIMAL || last_status == QS_LP_INFEASIBLE)
    {
      if (p_rat->simplex_display || DEBUG >= __QS_SB_VERB)
      {
        QSlog("Reusing previous basis");
      }
      if (basis)
      {
        EGcallD(mpf_QSload_basis (p_mpf, basis));
        mpf_QSfree_basis (basis);
        simplexalgo = DUAL_SIMPLEX;
        basis = 0;
      }
      else if (ebasis && ebasis->nstruct)
      {
        mpf_QSload_basis (p_mpf, ebasis);
        simplexalgo = DUAL_SIMPLEX;
      }
    }
    else
    {
      if(p_mpf->basis)
      {
        mpf_ILLlp_basis_free(p_mpf->basis);
        p_mpf->lp->basisid = -1;
        p_mpf->factorok = 0;
      }
      if (p_rat->simplex_display || DEBUG >= __QS_SB_VERB)
      {
        QSlog("Not using previous basis");
      }
    }
    if (mpf_ILLeditor_solve (p_mpf, simplexalgo))
    {
      if (p_rat->simplex_display || DEBUG >= __QS_SB_VERB)
      {
        QSlog("mpf_%u precision failed, error code %d, continuing with "
                    "next precision", precision, rval);
       }
      goto NEXT_PRECISION;
    }
    EGcallD(mpf_QSget_status (p_mpf, status));
    if ((*status == QS_LP_INFEASIBLE) &&
        (p_mpf->lp->final_phase != PRIMAL_PHASEI) &&
        (p_mpf->lp->final_phase != DUAL_PHASEII))
      mpf_QSopt_primal (p_mpf, status);
    EGcallD(mpf_QSget_status (p_mpf, status));
    last_status = *status;
    EGcallD(mpf_QSget_itcnt(p_mpf, 0, 0, 0, 0, &last_iter));
    /* deal with the problem depending on status we got from our optimizer */
    if (QS_LP_OPTIMAL == *status || QS_LP_UNBOUNDED == *status || QS_LP_INFEASIBLE == *status)
    {
      mpf_QSfree_basis (basis);
      basis = mpf_QSget_basis (p_mpf);
      int status_type = 0;
      EGcallD (QSdelta_full_basis_status (&status_type, 0, p_rat, status, basis, msg_lvl,
                                          delta, x, y, obj_lo, obj_up, obj_coefs, rhs_coefs,
                                          &have_primal, &have_dual, precision,
                                          delta_callback, callback_data));
      MESSAGE(msg_lvl, "QSdelta_full_basis_status returned with status_type = %d, *status = %d",
              status_type, *status);
      if (status_type) {
        MESSAGE(msg_lvl, "Basis status determination made, quitting");
        goto CLEANUP;
      }
    }
    else
    {
      MESSAGE (msg_lvl, "Floating-point solver reports failure; trying next precision");
    }
  NEXT_PRECISION:
    mpf_QSfree_prob (p_mpf);
    p_mpf = 0;
  }

  // If we have gone all the way, with the last status being unbounded, then trust the unboundedness.
  if (last_status == QS_LP_UNBOUNDED && *status == QS_LP_UNSOLVED) {
    *status = QS_LP_UNBOUNDED;
  } else {
    MESSAGE(msg_lvl, "Iteration limit reached");
    *status = QS_LP_ITER_LIMIT;
  }

CLEANUP:
  dbl_EGlpNumFreeArray (x_dbl);
  dbl_EGlpNumFreeArray (y_dbl);
  rat_EGlpNumFreeArray (obj_coefs);
  rat_EGlpNumFreeArray (rhs_coefs);
  mpf_EGlpNumFreeArray (x_mpf);
  mpf_EGlpNumFreeArray (y_mpf);
  rat_EGlpNumClearVar (zero);
  if (ebasis && basis)
  {
    ILL_IFFREE (ebasis->cstat, char);
    ILL_IFFREE (ebasis->rstat, char);
    ebasis->nstruct = basis->nstruct;
    ebasis->nrows = basis->nrows;
    ebasis->cstat = basis->cstat;
    ebasis->rstat = basis->rstat;
    basis->cstat = basis->rstat = 0;
  }
  rat_QSfree_basis (basis);
  dbl_QSfree_prob (p_dbl);
  mpf_QSfree_prob (p_mpf);

  EG_RETURN (rval);
}


/** @} */
