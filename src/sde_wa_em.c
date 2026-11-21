/*
 * sde_wa_em.c -- Euler--Maruyama scheme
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
#include "sde_wa_em.h"
#include "sde_wa_internal.h"

/*
 * X->destv := Ito drift at X->initv, computed from the Stratonovich drift:
 *   V_0^{Ito,j}(y) = V_0^{Str,j}(y) + (1/2) sum_i sum_k V_i^k(y) dV_i^j/dy^k(y)
 */
int Strt_to_Ito_drift(SDE_WA_SLTN *X){
  int i, j, k;
  double sum_tmp;

  SDE_WA_TRY(sde_wa_eval_V(X, 0, X->initv, X->destv));
  for (i=1; i<=X->dim_BM; i++){
    SDE_WA_TRY(sde_wa_eval_V(X, i, X->initv, X->drift_step_interv));
    SDE_WA_TRY(sde_wa_eval_J(X, i, X->initv));
    for (j=0; j<X->dim_y; j++){
      sum_tmp = 0.0;
      for (k=0; k<X->dim_y; k++)
        sum_tmp += X->drift_step_interv[k]*X->drift_corrector_matrix[j][k];
      X->destv[j] += 0.5*sum_tmp;
    } /* for (j) */
  } /* for (i) */
  return SDE_WA_SUCCESS;
}

int sde_wa_em(SDE_WA_SLTN *X, double s){
  int i, j;
  double sq_s = sqrt(s);

  if (X->sde->sde_type == ITO_SDE){ /* Ito type */
    SDE_WA_TRY(sde_wa_eval_V(X, 0, X->initv, X->destv));
  }else{                            /* Stratonovich type */
    SDE_WA_TRY(Strt_to_Ito_drift(X));
  }

  for (j=0; j<X->dim_y; j++)
    X->destv[j] = X->initv[j] + s*X->destv[j];

  for (i=1; i<=X->dim_BM; i++){
    SDE_WA_TRY(sde_wa_eval_V(X, i, X->initv, X->drift_step_interv));
    for (j=0; j<X->dim_y; j++)
      X->destv[j] += X->drift_step_interv[j]*sq_s*X->sample_pt.em[i-1];
  }
  return SDE_WA_SUCCESS;
}
