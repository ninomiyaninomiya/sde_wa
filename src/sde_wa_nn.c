/*
 * sde_wa_nn.c -- Ninomiya--Ninomiya scheme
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

#include <math.h>

#include "sde_wa.h"
#include "sde_wa_nn.h"
#include "sde_wa_butcher.h"
#include "sde_wa_internal.h"

/*
 * On entry X->sample_pt.nn[2d] = {eta^1_1, ..., eta^d_1,
 *                                 eta^1_2, ..., eta^d_2}  (i.i.d. N(0,1)).
 * On exit  X->sample_pt.nn[2d] = {S^1_1, ..., S^d_1, S^1_2, ..., S^d_2},
 *   S^i_1 = eta^i_1/2 + eta^i_2/sqrt(2),  S^i_2 = eta^i_1/2 - eta^i_2/sqrt(2).
 */
int std_distr_to_Gaussian(SDE_WA_SLTN *X){
  int i;
  int d = X->dim_BM;
  double sq_2 = sqrt(2.0);
  double *eta = X->sample_pt.nn;
  double *tmp = X->nn_sample_pt_interv;

  for (i=0; i<d; i++){
    tmp[i]   = eta[i]/2.0 + eta[i+d]/sq_2;
    tmp[i+d] = eta[i]/2.0 - eta[i+d]/sq_2;
    eta[i]   = tmp[i];
    eta[i+d] = tmp[i+d];
  }
  return SDE_WA_SUCCESS;
}

/*
 * step_destv := W_jth(step_initv), jth = 1 or 2, where
 *   W_j = (s/2) V_0 + sqrt(s) sum_i S^i_j V_i   (V_0: Stratonovich drift).
 */
int nn_vf_W(SDE_WA_SLTN *X, double s,
            const double *step_initv, double *step_destv, int jth){
  int i, j;
  double sq_s = sqrt(s);
  const double *S = X->sample_pt.nn + (jth-1)*X->dim_BM;

  if (X->sde->sde_type == ITO_SDE){
    SDE_WA_TRY(Ito_to_Strt_drift(X, step_initv, step_destv));
  }else{
    SDE_WA_TRY(sde_wa_eval_V(X, 0, step_initv, step_destv));
  }

  for (j=0; j<X->dim_y; j++)
    step_destv[j] = 0.5*s*step_destv[j];

  for (i=1; i<=X->dim_BM; i++){
    SDE_WA_TRY(sde_wa_eval_V(X, i, step_initv, X->drift_step_interv));
    for (j=0; j<X->dim_y; j++)
      step_destv[j] += sq_s*S[i-1]*X->drift_step_interv[j];
  }
  return SDE_WA_SUCCESS;
}

/* One step of the Ninomiya--Ninomiya scheme: exp(W_1) exp(W_2) (x). */
int sde_wa_nn(SDE_WA_SLTN *X, double s){
  double *tmp;

  std_distr_to_Gaussian(X);
  SDE_WA_TRY(sde_wa_butcher(X, s, 2));
  tmp = X->initv;
  X->initv = X->destv;
  X->destv = tmp;
  return sde_wa_butcher(X, s, 1);
}
