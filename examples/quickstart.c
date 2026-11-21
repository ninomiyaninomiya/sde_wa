/*
 * quickstart.c -- minimal use of SDE_WA without external libraries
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
 * Two-dimensional Stratonovich SDE with non-commuting vector fields
 *
 *     dX^1 = X^2 o dB,     dX^2 = -X^2 dt - X^1 o dB,
 *
 * i.e. V_0 = (0, -y2) and the rotation V_1 = (y2, -y1), which do not
 * commute.  The second moments P = E[X X^T] solve the linear ODE
 *     P' = B P + P B^T + R P R^T,  B = diag(0,-1) - I/2,  R = [[0,1],[-1,0]],
 * which gives the reference value of E[(X^1_T)^2].  Plain Monte Carlo with a small
 * built-in random number generator is used to keep the example
 * self-contained; see doc/manual for quasi-Monte Carlo with GSL.
 */

#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>

#include "sde_wa.h"

static int V0(const double y[], double dy[], void *p){
  (void)p;
  dy[0] = 0.0;
  dy[1] = -y[1];
  return 0;
}
static int V1(const double y[], double dy[], void *p){
  (void)p;
  dy[0] =  y[1];
  dy[1] = -y[0];
  return 0;
}
/* exact flow of V_1: rotation by angle s (optional, used by NV) */
static int exp_V1(double s, const double y[], double dy[], void *p){
  (void)p;
  dy[0] =  cos(s)*y[0] + sin(s)*y[1];
  dy[1] = -sin(s)*y[0] + cos(s)*y[1];
  return 0;
}
/* Jacobian of V_1, needed by Euler--Maruyama for the Stratonovich form */
static int J1(const double y[], double *dVdy[], void *p){
  (void)y; (void)p;
  dVdy[0][0] = 0.0;  dVdy[0][1] = 1.0;
  dVdy[1][0] = -1.0; dVdy[1][1] = 0.0;
  return 0;
}

/* xorshift64* and Box--Muller: enough for an illustration */
static uint64_t rng_state = 88172645463325252ULL;
static double uniform01(void){
  rng_state ^= rng_state >> 12;
  rng_state ^= rng_state << 25;
  rng_state ^= rng_state >> 27;
  return ((rng_state*2685821657736338717ULL >> 11) + 0.5)*(1.0/9007199254740992.0);
}
static double gaussian(void){
  return sqrt(-2.0*log(uniform01()))*cos(6.283185307179586*uniform01());
}

static double run(enum ALG alg, int n, long M){
  SDE_WA_SYSTEM *sde = alloc_SDE_WA_SYSTEM(2, 1, NULL);
  SDE_WA_SLTN *sl;
  double T = 1.0, dt = T/n, sum = 0.0;
  long m;
  int k;

  sde->sde_type = STR_SDE;
  sde->V[0] = V0;
  sde->V[1] = V1;
  sde->drift_corrector[1] = J1;
  sde->exp_sV[1] = exp_V1;          /* exp_sV[0] left NULL: Runge--Kutta */
  sl = alloc_SDE_WA_SLTN(alg, 5, sde);
  if (sl == NULL){ fprintf(stderr, "allocation failed\n"); exit(1); }

  for (m=0; m<M; m++){
    double x[2] = {1.0, 0.0}, y[2];
    for (k=0; k<n; k++){
      double z[2];
      RV_NV rv;
      void *arg = z;
      z[0] = gaussian();
      z[1] = gaussian();
      if (alg == Ninomiya_Victoir){
        rv.rv_nv_b = (uniform01() < 0.5) ? Coin_H : Coin_T;
        rv.rv_nv_n = z;
        arg = &rv;
      }
      if (next_SDE_WA(sl, dt, x, y, arg) != SDE_WA_SUCCESS){
        fprintf(stderr, "step failed\n"); exit(1);
      }
      x[0] = y[0]; x[1] = y[1];
    }
    sum += x[0]*x[0];
  }
  free_SDE_WA_SLTN(sl);
  free_SDE_WA_SYSTEM(sde);
  return sum/(double)M;
}

/* E[(X^1_T)^2] from the moment ODE (p = P11, q = P12, r = P22) */
static double reference(double T){
  double p = 1.0, q = 0.0, r = 0.0, h = T/100000.0;
  int i;
  for (i=0; i<100000; i++){   /* RK4 */
    double k[4][3], a = p, b = q, c = r;
    int j;
    for (j=0; j<4; j++){
      k[j][0] = -a + c;            /* p' = -p + r        */
      k[j][1] = -2.0*b - b;        /* q' = -2q - q       */
      k[j][2] = -3.0*c + a;        /* r' = -3r + p       */
      if (j < 3){
        double w = (j < 2) ? 0.5*h : h;
        a = p + w*k[j][0]; b = q + w*k[j][1]; c = r + w*k[j][2];
      }
    }
    p += h*(k[0][0] + 2*k[1][0] + 2*k[2][0] + k[3][0])/6.0;
    q += h*(k[0][1] + 2*k[1][1] + 2*k[2][1] + k[3][1])/6.0;
    r += h*(k[0][2] + 2*k[1][2] + 2*k[2][2] + k[3][2])/6.0;
  }
  return p;
}

int main(void){
  const long M = 200000;
  const int n = 4;
  printf("reference         %.6f\n", reference(1.0));
  printf("Euler-Maruyama    %.6f\n", run(Euler_Maruyama, n, M));
  printf("Ninomiya-Victoir  %.6f\n", run(Ninomiya_Victoir, n, M));
  printf("Ninomiya-Ninomiya %.6f\n", run(Ninomiya_Ninomiya, n, M));
  return 0;
}
