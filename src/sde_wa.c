/*
 * sde_wa.c -- allocation, drift conversion and the step driver
 *
 * SPDX-License-Identifier: LGPL-2.1-only
 * Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation; version 2.1 of the License.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License version 2.1 for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * version 2.1 along with this program; if not, see
 * <https://www.gnu.org/licenses/old-licenses/lgpl-2.1.html>.
 */

#include <stdint.h>
#include <stdlib.h>

#include "sde_wa.h"
#include "sde_wa_em.h"
#include "sde_wa_nv.h"
#include "sde_wa_nn.h"
#include "sde_wa_internal.h"

SDE_WA_SYSTEM *alloc_SDE_WA_SYSTEM(int N, int d, void *par){
  SDE_WA_SYSTEM *sde;

  if (N < 1 || d < 1) return NULL;
  sde = (SDE_WA_SYSTEM *)calloc(1, sizeof(SDE_WA_SYSTEM));
  if (sde == NULL) return NULL;
  sde->V = (SDE_WA_VF *)calloc((size_t)(1+d), sizeof(SDE_WA_VF));
  sde->drift_corrector
    = (SDE_WA_JACOBIAN *)calloc((size_t)(1+d), sizeof(SDE_WA_JACOBIAN));
  sde->exp_sV = (SDE_WA_EXP_V *)calloc((size_t)(1+d), sizeof(SDE_WA_EXP_V));
  if (sde->V == NULL || sde->drift_corrector == NULL || sde->exp_sV == NULL){
    free_SDE_WA_SYSTEM(sde);
    return NULL;
  }
  sde->sde_type = ITO_SDE;
  sde->dim_y = N;
  sde->dim_BM = d;
  sde->params = par;
  return sde;
}

void free_SDE_WA_SYSTEM(SDE_WA_SYSTEM *sde){
  if (sde == NULL) return;
  free(sde->V);
  free(sde->drift_corrector);
  free(sde->exp_sV);
  free(sde);
}

static double *alloc_dvec(size_t n){
  return (double *)malloc(sizeof(double)*n);
}

SDE_WA_SLTN *alloc_SDE_WA_SLTN(enum ALG alg, int mth_is, SDE_WA_SYSTEM *sde){
  int j;
  size_t N, d, n_stage;
  SDE_WA_SLTN *sltn;

  if (sde == NULL || sde->dim_y < 1 || sde->dim_BM < 1) return NULL;
  if (alg != Euler_Maruyama && alg != Ninomiya_Victoir
      && alg != Ninomiya_Ninomiya) return NULL;
  if (alg != Euler_Maruyama && mth_is != 5 && mth_is != 7) return NULL;

  N = (size_t)sde->dim_y;
  d = (size_t)sde->dim_BM;
  /* stages Y_1..Y_{s-1} and f(Y_0)..f(Y_{s-1}) of the RK method */
  n_stage = (mth_is == 5) ? 11 : 17;
  /* the largest request is N*n_stage (or 2*d) doubles */
  if (N > SIZE_MAX/sizeof(double)/17 || d > SIZE_MAX/sizeof(double)/2)
    return NULL;

  sltn = (SDE_WA_SLTN *)calloc(1, sizeof(SDE_WA_SLTN));
  if (sltn == NULL) return NULL;
  sltn->mth_is = mth_is;
  sltn->alg = alg;
  sltn->sde = sde;
  sltn->dim_y = sde->dim_y;
  sltn->dim_BM = sde->dim_BM;
  sltn->fp_check = SDE_WA_FP_CHECK_STEP;
  sltn->initv = alloc_dvec(N);
  sltn->destv = alloc_dvec(N);
  sltn->drift_step_interv = alloc_dvec(N);
  sltn->drift_corrector_matrix = (double **)calloc(N, sizeof(double *));
  if (sltn->initv == NULL || sltn->destv == NULL
      || sltn->drift_step_interv == NULL
      || sltn->drift_corrector_matrix == NULL) goto nomem;
  for (j=0; j<sltn->dim_y; j++){
    sltn->drift_corrector_matrix[j] = alloc_dvec(N);
    if (sltn->drift_corrector_matrix[j] == NULL) goto nomem;
  }

  switch (alg){
  case Euler_Maruyama:
    sltn->one_step = sde_wa_em;
    sltn->sample_pt.em = alloc_dvec(d);
    if (sltn->sample_pt.em == NULL) goto nomem;
    break;
  case Ninomiya_Victoir:
    sltn->one_step = sde_wa_nv;
    sltn->rk_step_interv = alloc_dvec(N*n_stage);
    sltn->sample_pt.nv = (RV_NV *)calloc(1, sizeof(RV_NV));
    if (sltn->rk_step_interv == NULL || sltn->sample_pt.nv == NULL) goto nomem;
    sltn->sample_pt.nv->rv_nv_n = alloc_dvec(d);
    if (sltn->sample_pt.nv->rv_nv_n == NULL) goto nomem;
    break;
  case Ninomiya_Ninomiya:
    sltn->one_step = sde_wa_nn;
    sltn->rk_step_interv = alloc_dvec(N*n_stage);
    sltn->sample_pt.nn = alloc_dvec(2*d);
    sltn->nn_sample_pt_interv = alloc_dvec(2*d);
    if (sltn->rk_step_interv == NULL || sltn->sample_pt.nn == NULL
        || sltn->nn_sample_pt_interv == NULL) goto nomem;
    break;
  }
  return sltn;

 nomem:
  free_SDE_WA_SLTN(sltn);
  return NULL;
}

void free_SDE_WA_SLTN(SDE_WA_SLTN *sltn){
  int j;

  if (sltn == NULL) return;
  free(sltn->initv);
  free(sltn->drift_step_interv);
  free(sltn->destv);
  if (sltn->drift_corrector_matrix != NULL){
    for (j=0; j<sltn->dim_y; j++) free(sltn->drift_corrector_matrix[j]);
    free(sltn->drift_corrector_matrix);
  }
  switch (sltn->alg){
  case Euler_Maruyama:
    free(sltn->sample_pt.em);
    break;
  case Ninomiya_Victoir:
    free(sltn->rk_step_interv);
    if (sltn->sample_pt.nv != NULL) free(sltn->sample_pt.nv->rv_nv_n);
    free(sltn->sample_pt.nv);
    break;
  case Ninomiya_Ninomiya:
    free(sltn->rk_step_interv);
    free(sltn->sample_pt.nn);
    free(sltn->nn_sample_pt_interv);
    break;
  }
  free(sltn);
}

int set_SDE_WA_fp_check(SDE_WA_SLTN *sltn, int level){
  if (sltn == NULL || level < SDE_WA_FP_CHECK_NONE || level > SDE_WA_FP_CHECK_ALL)
    return SDE_WA_EINVAL;
  sltn->fp_check = level;
  return SDE_WA_SUCCESS;
}

/*
 * Stratonovich drift from Ito drift:
 *   V_0^{Str,j}(y) = V_0^{Ito,j}(y) - (1/2) sum_i sum_k V_i^k(y) dV_i^j/dy^k(y)
 * initv and destv must not overlap X->drift_step_interv.
 */
int Ito_to_Strt_drift(SDE_WA_SLTN *X, const double initv[], double destv[]){
  int i, j, k;
  double sum_tmp;

  SDE_WA_TRY(sde_wa_eval_V(X, 0, initv, destv));
  for (i=1; i<=X->dim_BM; i++){
    SDE_WA_TRY(sde_wa_eval_V(X, i, initv, X->drift_step_interv));
    SDE_WA_TRY(sde_wa_eval_J(X, i, initv));
    for (j=0; j<X->dim_y; j++){
      sum_tmp = 0.0;
      for (k=0; k<X->dim_y; k++)
        sum_tmp += X->drift_step_interv[k]*X->drift_corrector_matrix[j][k];
      destv[j] -= 0.5*sum_tmp;
    } /* for (j) */
  } /* for (i) */
  return SDE_WA_SUCCESS;
}

/* the SDE_WA_SYSTEM must still match the one used at allocation */
static int check_system(const SDE_WA_SLTN *X){
  int i;
  const SDE_WA_SYSTEM *sde = X->sde;
  if (sde->dim_y != X->dim_y || sde->dim_BM != X->dim_BM) return SDE_WA_EINVAL;
  if (sde->sde_type != ITO_SDE && sde->sde_type != STR_SDE) return SDE_WA_EINVAL;
  for (i=0; i<=sde->dim_BM; i++)
    if (sde->V[i] == NULL) return SDE_WA_EINVAL;
  return SDE_WA_SUCCESS;
}

int next_SDE_WA(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                const void *rv){
  int j, n_rv = 0;
  const double *sp_ptr = NULL;
  const RV_NV *nv_sp_ptr;

  if (X == NULL || y == NULL || dy == NULL || rv == NULL) return SDE_WA_EINVAL;
  if (isnan(s)) return SDE_WA_ENONFINITE;
  if (!(s >= 0.0)) return SDE_WA_EINVAL;
  SDE_WA_TRY(check_system(X));

  switch (X->alg){
  case Euler_Maruyama:
    sp_ptr = (const double *)rv;
    n_rv = X->dim_BM;
    for (j=0; j<n_rv; j++) X->sample_pt.em[j] = sp_ptr[j];
    break;
  case Ninomiya_Victoir:
    nv_sp_ptr = (const RV_NV *)rv;
    if (nv_sp_ptr->rv_nv_n == NULL) return SDE_WA_EINVAL;
    if (nv_sp_ptr->rv_nv_b != Coin_T && nv_sp_ptr->rv_nv_b != Coin_H)
      return SDE_WA_EINVAL;
    sp_ptr = nv_sp_ptr->rv_nv_n;
    n_rv = X->dim_BM;
    X->sample_pt.nv->rv_nv_b = nv_sp_ptr->rv_nv_b;
    for (j=0; j<n_rv; j++) X->sample_pt.nv->rv_nv_n[j] = sp_ptr[j];
    break;
  case Ninomiya_Ninomiya:
    sp_ptr = (const double *)rv;
    n_rv = 2*X->dim_BM;
    for (j=0; j<n_rv; j++) X->sample_pt.nn[j] = sp_ptr[j];
    break;
  }
  if (X->fp_check >= SDE_WA_FP_CHECK_STEP
      && !(isfinite(s) && sde_wa_all_finite(y, X->dim_y)
           && sde_wa_all_finite(sp_ptr, n_rv)))
    return SDE_WA_ENONFINITE;

  for (j=0; j<X->dim_y; j++) X->initv[j] = y[j];
  SDE_WA_TRY(X->one_step(X, s));
  if (X->fp_check >= SDE_WA_FP_CHECK_STEP
      && !sde_wa_all_finite(X->destv, X->dim_y))
    return SDE_WA_ENONFINITE;
  for (j=0; j<X->dim_y; j++) dy[j] = X->destv[j];
  return SDE_WA_SUCCESS;
}

int next_SDE_WA_EM(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const double z[]){
  if (X == NULL || X->alg != Euler_Maruyama) return SDE_WA_EINVAL;
  return next_SDE_WA(X, s, y, dy, z);
}

int next_SDE_WA_NV(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const RV_NV *rv){
  if (X == NULL || X->alg != Ninomiya_Victoir) return SDE_WA_EINVAL;
  return next_SDE_WA(X, s, y, dy, rv);
}

int next_SDE_WA_NN(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const double eta[]){
  if (X == NULL || X->alg != Ninomiya_Ninomiya) return SDE_WA_EINVAL;
  return next_SDE_WA(X, s, y, dy, eta);
}
