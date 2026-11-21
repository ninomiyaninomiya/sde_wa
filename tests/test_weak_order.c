/*
 * test_weak_order.c -- deterministic check of the weak order of EM, NV, NN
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

/*
 * Affine one-dimensional SDE (Ito form)
 *     dX = (a + b X) dt + (e + c X) dB,   X(0) = x0,
 * whose vector fields V_0 = a + b x and V_1 = e + c x do not commute when
 * b e != a c.  The moments m_k(t) = E[X(t)^k] solve the closed linear ODE
 *     m_k' = k (a m_{k-1} + b m_k)
 *          + k(k-1)/2 (e^2 m_{k-2} + 2 e c m_{k-1} + c^2 m_k),
 * which is integrated accurately to obtain the exact E[f(X(T))] for
 * f(x) = x^4.
 *
 * Each N(0,1) input is replaced by the three-point Gauss--Hermite rule
 * (+-sqrt(3) with weight 1/6, 0 with weight 2/3), which matches the
 * Gaussian moments up to order 5, and the coin of NV is enumerated, so the
 * expectation of the scheme is computed exactly by visiting every path.
 * The weak error is then deterministic and its order can be estimated
 * from two step sizes.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "sde_wa.h"

typedef struct { double a, b, c, e; int ito; } PARAMS;

static int V0(const double y[], double dy[], void *p){
  PARAMS *q = (PARAMS *)p;
  dy[0] = q->a + q->b*y[0];
  if (!q->ito) dy[0] -= 0.5*q->c*(q->e + q->c*y[0]); /* Stratonovich drift */
  return 0;
}
static int V1(const double y[], double dy[], void *p){
  PARAMS *q = (PARAMS *)p;
  dy[0] = q->e + q->c*y[0];
  return 0;
}
static int J1(const double y[], double *dVdy[], void *p){
  (void)y;
  dVdy[0][0] = ((PARAMS *)p)->c;
  return 0;
}

#define KMAX 4
static double exact_moment(const PARAMS *q, double x0, double T, int K){
  /* RK4 with many steps on the moment ODE: error far below test tolerance */
  double m[KMAX+1], k1[KMAX+1], k2[KMAX+1], k3[KMAX+1], k4[KMAX+1], t[KMAX+1];
  int n = 20000, i, k;
  double h = T/n;
  for (k=0; k<=K; k++) m[k] = pow(x0, k);
#define RHS(out, mm) for (k=0; k<=K; k++){ \
    double r = 0.0; \
    if (k>=1) r += k*(q->a*mm[k-1] + q->b*mm[k]) \
                 + 0.5*k*(k-1)*(2*q->e*q->c*mm[k-1] + q->c*q->c*mm[k]); \
    if (k>=2) r += 0.5*k*(k-1)*q->e*q->e*mm[k-2]; \
    out[k] = r; }
  for (i=0; i<n; i++){
    RHS(k1, m);
    for (k=0; k<=K; k++) t[k] = m[k] + 0.5*h*k1[k];
    RHS(k2, t);
    for (k=0; k<=K; k++) t[k] = m[k] + 0.5*h*k2[k];
    RHS(k3, t);
    for (k=0; k<=K; k++) t[k] = m[k] + h*k3[k];
    RHS(k4, t);
    for (k=0; k<=K; k++) m[k] += h*(k1[k] + 2*k2[k] + 2*k3[k] + k4[k])/6.0;
  }
#undef RHS
  return m[K];
}

static const double gh_x[3] = {-1.7320508075688772, 0.0, 1.7320508075688772};
static const double gh_w[3] = {1.0/6.0, 2.0/3.0, 1.0/6.0};

static int n_fail = 0;

/* E[X(T)^4] of the scheme with n steps, by recursion over all paths */
static double expect(SDE_WA_SLTN *sl, double dt, int steps_left, double x){
  double y, sum = 0.0;
  int i, j, b;
  if (steps_left == 0) return x*x*x*x;
  switch (sl->alg){
  case Euler_Maruyama:
    for (i=0; i<3; i++){
      double z = gh_x[i];
      if (next_SDE_WA(sl, dt, &x, &y, &z) != SDE_WA_SUCCESS) n_fail++;
      sum += gh_w[i]*expect(sl, dt, steps_left-1, y);
    }
    break;
  case Ninomiya_Victoir:
    for (b=0; b<2; b++) for (i=0; i<3; i++){
      double z = gh_x[i];
      RV_NV rv;
      rv.rv_nv_b = b ? Coin_H : Coin_T;
      rv.rv_nv_n = &z;
      if (next_SDE_WA(sl, dt, &x, &y, &rv) != SDE_WA_SUCCESS) n_fail++;
      sum += 0.5*gh_w[i]*expect(sl, dt, steps_left-1, y);
    }
    break;
  case Ninomiya_Ninomiya:
    for (i=0; i<3; i++) for (j=0; j<3; j++){
      double z[2];
      z[0] = gh_x[i]; z[1] = gh_x[j];
      if (next_SDE_WA(sl, dt, &x, &y, z) != SDE_WA_SUCCESS) n_fail++;
      sum += gh_w[i]*gh_w[j]*expect(sl, dt, steps_left-1, y);
    }
    break;
  }
  return sum;
}

static int check(const char *name, enum ALG alg, int mth, int ito,
                 int n1, double lo, double hi){
  PARAMS q = {0.5, -1.0, 0.4, 0.3, 1};
  double x0 = 1.0, T = 0.25, ex, e1, e2, order;
  SDE_WA_SYSTEM *sde;
  SDE_WA_SLTN *sl;
  int ok;

  q.ito = ito;
  ex = exact_moment(&q, x0, T, 4);
  sde = alloc_SDE_WA_SYSTEM(1, 1, &q);
  sde->sde_type = ito ? ITO_SDE : STR_SDE;
  sde->V[0] = V0; sde->V[1] = V1; sde->drift_corrector[1] = J1;
  sl = alloc_SDE_WA_SLTN(alg, mth, sde);
  if (sl == NULL){ printf("FAIL %s: alloc\n", name); return 1; }
  e1 = fabs(expect(sl, T/n1, n1, x0) - ex);
  e2 = fabs(expect(sl, T/(2*n1), 2*n1, x0) - ex);
  order = log(e1/e2)/log(2.0);
  ok = (order >= lo && order <= hi && n_fail == 0);
  printf("%s %-28s err(n=%d)=%.3e err(n=%d)=%.3e order=%.2f (expected %.1f..%.1f)\n",
         ok ? "ok  " : "FAIL", name, n1, e1, 2*n1, e2, order, lo, hi);
  free_SDE_WA_SLTN(sl);
  free_SDE_WA_SYSTEM(sde);
  return !ok;
}

int main(void){
  int fails = 0;
  fails += check("EM, Ito",                 Euler_Maruyama,    5, 1, 4, 0.8, 1.3);
  fails += check("EM, Stratonovich",        Euler_Maruyama,    5, 0, 4, 0.8, 1.3);
  fails += check("NV, Ito, RK5",            Ninomiya_Victoir,  5, 1, 3, 1.8, 2.5);
  fails += check("NV, Stratonovich, RK5",   Ninomiya_Victoir,  5, 0, 3, 1.8, 2.5);
  fails += check("NV, Stratonovich, RK7",   Ninomiya_Victoir,  7, 0, 3, 1.8, 2.5);
  fails += check("NN, Ito, RK5",            Ninomiya_Ninomiya, 5, 1, 3, 1.8, 2.5);
  fails += check("NN, Stratonovich, RK7",   Ninomiya_Ninomiya, 7, 0, 3, 1.8, 2.5);
  return fails ? EXIT_FAILURE : EXIT_SUCCESS;
}
