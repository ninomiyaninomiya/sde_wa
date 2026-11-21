/*
 * sde_wa_nv.c -- Ninomiya--Victoir scheme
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
#include "sde_wa_nv.h"
#include "sde_wa_butcher.h"

/* Swap X->initv and X->destv so that the result becomes the next input. */
static void swap_vec(SDE_WA_SLTN *X){
  double *tmp = X->initv;
  X->initv = X->destv;
  X->destv = tmp;
}

/* X->destv := exp(t V_i)(X->initv), exactly if exp_sV[i] is given. */
static int flow(SDE_WA_SLTN *X, double t, int i){
  if (X->sde->exp_sV[i] == NULL)
    return sde_wa_butcher(X, t, i);
  if (X->sde->exp_sV[i](t, X->initv, X->destv, X->sde->params))
    return SDE_WA_EVF;
  return SDE_WA_SUCCESS;
}

/*
 * One step of the Ninomiya--Victoir scheme:
 *   exp(s/2 V_0) exp(sqrt(s) Z^1 V_1) ... exp(sqrt(s) Z^d V_d) exp(s/2 V_0)
 * with V_1..V_d applied in reverse order when the coin shows tail.
 * Here V_0 is the Stratonovich drift.
 */
int sde_wa_nv(SDE_WA_SLTN *X, double s){
  int i, status;
  double sq_s = sqrt(s);
  const double *z = X->sample_pt.nv->rv_nv_n;
  int d = X->sde->dim_BM;

  if ((status = flow(X, s/2.0, 0)) != SDE_WA_SUCCESS) return status;
  swap_vec(X);

  if (X->sample_pt.nv->rv_nv_b == Coin_H){ /* head */
    for (i=1; i<=d; i++){
      if ((status = flow(X, sq_s*z[i-1], i)) != SDE_WA_SUCCESS) return status;
      swap_vec(X);
    }
  }else{                                   /* tail */
    for (i=d; i>=1; i--){
      if ((status = flow(X, sq_s*z[i-1], i)) != SDE_WA_SUCCESS) return status;
      swap_vec(X);
    }
  }
  return flow(X, s/2.0, 0);
}
