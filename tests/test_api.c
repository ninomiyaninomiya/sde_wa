/*
 * test_api.c -- argument checking and error reporting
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

#include <stdio.h>
#include <stdlib.h>

#include "sde_wa.h"

static int fails = 0;
#define CHECK(cond) do { if (!(cond)) { \
      printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); fails++; } \
  } while (0)

static int V0(const double y[], double dy[], void *p){
  (void)p; dy[0] = -y[0]; return 0;
}
static int V1(const double y[], double dy[], void *p){
  (void)p; dy[0] = 0.5*y[0]; return 0;
}
static int V_bad(const double y[], double dy[], void *p){
  (void)y; (void)dy; (void)p; return 42;
}

int main(void){
  SDE_WA_SYSTEM *sde;
  SDE_WA_SLTN *sl;
  double x = 1.0, y, z[2] = {0.3, -0.2};
  RV_NV rv;

  /* invalid dimensions and parameters */
  CHECK(alloc_SDE_WA_SYSTEM(0, 1, NULL) == NULL);
  CHECK(alloc_SDE_WA_SYSTEM(1, 0, NULL) == NULL);
  sde = alloc_SDE_WA_SYSTEM(1, 1, NULL);
  CHECK(sde != NULL);
  CHECK(sde->sde_type == ITO_SDE);
  CHECK(sde->V[0] == NULL && sde->V[1] == NULL);
  CHECK(sde->exp_sV[0] == NULL && sde->exp_sV[1] == NULL);
  CHECK(sde->drift_corrector[1] == NULL);
  CHECK(alloc_SDE_WA_SLTN(Ninomiya_Victoir, 6, sde) == NULL);
  CHECK(alloc_SDE_WA_SLTN((enum ALG)7, 5, sde) == NULL);
  CHECK(alloc_SDE_WA_SLTN(Ninomiya_Victoir, 5, NULL) == NULL);

  /* missing vector fields */
  sl = alloc_SDE_WA_SLTN(Ninomiya_Ninomiya, 5, sde);
  CHECK(sl != NULL);
  CHECK(next_SDE_WA(sl, 0.1, &x, &y, z) == SDE_WA_EINVAL);

  /* Ito form with NV/NN needs the Jacobians of V_1..V_d */
  sde->V[0] = V0; sde->V[1] = V1;
  CHECK(next_SDE_WA(sl, 0.1, &x, &y, z) == SDE_WA_EINVAL);
  sde->sde_type = STR_SDE;
  CHECK(next_SDE_WA(sl, 0.1, &x, &y, z) == SDE_WA_SUCCESS);
  CHECK(next_SDE_WA(sl, -0.1, &x, &y, z) == SDE_WA_EINVAL);
  CHECK(next_SDE_WA(sl, 0.1, &x, &y, NULL) == SDE_WA_EINVAL);
  free_SDE_WA_SLTN(sl);

  /* Stratonovich form with EM needs them too */
  sl = alloc_SDE_WA_SLTN(Euler_Maruyama, 0, sde);
  CHECK(sl != NULL);
  CHECK(next_SDE_WA(sl, 0.1, &x, &y, z) == SDE_WA_EINVAL);
  sde->sde_type = ITO_SDE;
  CHECK(next_SDE_WA(sl, 0.1, &x, &y, z) == SDE_WA_SUCCESS);
  free_SDE_WA_SLTN(sl);

  /* errors of user functions are reported */
  sde->sde_type = STR_SDE;
  sde->V[1] = V_bad;
  sl = alloc_SDE_WA_SLTN(Ninomiya_Victoir, 7, sde);
  rv.rv_nv_b = Coin_H; rv.rv_nv_n = z;
  CHECK(next_SDE_WA(sl, 0.1, &x, &y, &rv) == SDE_WA_EVF);
  free_SDE_WA_SLTN(sl);

  /* version 1.0 names are still available */
  CHECK(STR == STR_SDE && N_V == Ninomiya_Victoir && H == Coin_H);

  free_SDE_WA_SLTN(NULL);
  free_SDE_WA_SYSTEM(NULL);
  free_SDE_WA_SYSTEM(sde);

  if (fails == 0) printf("ok   all API checks passed\n");
  return fails ? EXIT_FAILURE : EXIT_SUCCESS;
}
