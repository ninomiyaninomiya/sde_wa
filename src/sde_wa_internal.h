/*
 * sde_wa_internal.h -- calls of user functions with error checks (internal)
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

#ifndef SDE_WA_INTERNAL_H
#define SDE_WA_INTERNAL_H

#include <math.h>
#include "sde_wa.h"

#if defined(__FAST_MATH__)
#warning "SDE_WA: -ffast-math disables the NaN/infinity checks (isfinite)"
#endif

static inline int sde_wa_all_finite(const double v[], int n){
  int j;
  for (j=0; j<n; j++) if (!isfinite(v[j])) return 0;
  return 1;
}

/* dy := V_i(y) */
static inline int sde_wa_eval_V(const SDE_WA_SLTN *X, int i,
                                const double y[], double dy[]){
  if (X->sde->V[i](y, dy, X->sde->params)) return SDE_WA_EVF;
  if (X->fp_check >= SDE_WA_FP_CHECK_ALL && !sde_wa_all_finite(dy, X->dim_y))
    return SDE_WA_ENONFINITE;
  return SDE_WA_SUCCESS;
}

/* X->drift_corrector_matrix := Jacobian of V_i at y */
static inline int sde_wa_eval_J(const SDE_WA_SLTN *X, int i, const double y[]){
  int j;
  if (X->sde->drift_corrector[i] == NULL) return SDE_WA_EINVAL;
  if (X->sde->drift_corrector[i](y, X->drift_corrector_matrix, X->sde->params))
    return SDE_WA_EVF;
  if (X->fp_check >= SDE_WA_FP_CHECK_ALL)
    for (j=0; j<X->dim_y; j++)
      if (!sde_wa_all_finite(X->drift_corrector_matrix[j], X->dim_y))
        return SDE_WA_ENONFINITE;
  return SDE_WA_SUCCESS;
}

/* dy := exp(t V_i)(y) */
static inline int sde_wa_eval_exp(const SDE_WA_SLTN *X, int i, double t,
                                  const double y[], double dy[]){
  if (X->sde->exp_sV[i](t, y, dy, X->sde->params)) return SDE_WA_EVF;
  if (X->fp_check >= SDE_WA_FP_CHECK_ALL && !sde_wa_all_finite(dy, X->dim_y))
    return SDE_WA_ENONFINITE;
  return SDE_WA_SUCCESS;
}

/* Returns from the calling function on error. */
#define SDE_WA_TRY(call) do { int sde_wa_rc_ = (call); \
    if (sde_wa_rc_ != SDE_WA_SUCCESS) return sde_wa_rc_; } while (0)

#endif /* SDE_WA_INTERNAL_H */
