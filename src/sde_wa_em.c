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

/*
 * X->destv := Ito drift at X->initv, computed from the Stratonovich drift:
 *   V_0^{Ito,j}(y) = V_0^{Str,j}(y) + (1/2) sum_i sum_k V_i^k(y) dV_i^j/dy^k(y)
 */
int Strt_to_Ito_drift(SDE_WA_SLTN *X){
  int i, j, k;
  double sum_tmp;
  SDE_WA_SYSTEM *sde = X->sde;

  if (sde->V[0](X->initv, X->destv, sde->params)) return SDE_WA_EVF;
  for (i=1; i<=sde->dim_BM; i++){
    if (sde->drift_corrector[i] == NULL) return SDE_WA_EINVAL;
    if (sde->V[i](X->initv, X->drift_step_interv, sde->params))
      return SDE_WA_EVF;
    if (sde->drift_corrector[i](X->initv, X->drift_corrector_matrix,
                                sde->params)) return SDE_WA_EVF;
    for (j=0; j<sde->dim_y; j++){
      sum_tmp = 0.0;
      for (k=0; k<sde->dim_y; k++)
        sum_tmp += X->drift_step_interv[k]*X->drift_corrector_matrix[j][k];
      X->destv[j] += 0.5*sum_tmp;
    } /* for (j) */
  } /* for (i) */
  return SDE_WA_SUCCESS;
}

int sde_wa_em(SDE_WA_SLTN *X, double s){
  int i, j, status;
  double sq_s = sqrt(s);
  SDE_WA_SYSTEM *sde = X->sde;

  if (sde->sde_type == ITO_SDE){ /* Ito type */
    if (sde->V[0](X->initv, X->destv, sde->params)) return SDE_WA_EVF;
  }else{                         /* Stratonovich type */
    if ((status = Strt_to_Ito_drift(X)) != SDE_WA_SUCCESS) return status;
  }

  for (j=0; j<sde->dim_y; j++)
    X->destv[j] = X->initv[j] + s*X->destv[j];

  for (i=1; i<=sde->dim_BM; i++){
    if (sde->V[i](X->initv, X->drift_step_interv, sde->params))
      return SDE_WA_EVF;
    for (j=0; j<sde->dim_y; j++)
      X->destv[j] += X->drift_step_interv[j]*sq_s*X->sample_pt.em[i-1];
  }
  return SDE_WA_SUCCESS;
}
