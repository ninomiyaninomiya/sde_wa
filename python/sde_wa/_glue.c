/*
 * _glue.c -- C helpers for the Python binding of SDE_WA
 *
 * SPDX-License-Identifier: LGPL-2.1-only
 * Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
 *
 * This file is #included by the source that cffi generates (see
 * python/sde_wa_build.py), after the trampolines.
 */

#include <string.h>

int sde_wa_py_rv_per_step(const SDE_WA_SLTN *X){
  switch (X->alg){
  case Euler_Maruyama:    return X->dim_BM;
  case Ninomiya_Victoir:  return 1 + X->dim_BM;
  case Ninomiya_Ninomiya: return 2*X->dim_BM;
  }
  return -1;
}

int sde_wa_py_simulate(SDE_WA_SLTN *X, int n_paths, int n_steps, double h,
                       const double *y0, const double *rv, double *out,
                       double *traj, int *fail_path, int *fail_step){
  int p, n, k, N, st;
  RV_NV nv;
  const double *r;
  double *y;

  *fail_path = -1;
  *fail_step = -1;
  if (X == NULL || n_paths < 0 || n_steps < 0) return SDE_WA_EINVAL;
  N = X->dim_y;
  k = sde_wa_py_rv_per_step(X);
  for (p=0; p<n_paths; p++){
    y = out + (size_t)p*N;
    memcpy(y, y0 + (size_t)p*N, sizeof(double)*N);
    if (traj) memcpy(traj + (size_t)p*(n_steps+1)*N, y, sizeof(double)*N);
    for (n=0; n<n_steps; n++){
      r = rv + ((size_t)p*n_steps + n)*k;
      switch (X->alg){
      case Ninomiya_Victoir:
        nv.rv_nv_b = (r[0] != 0.0) ? Coin_H : Coin_T;
        nv.rv_nv_n = (double *)(r + 1);
        st = next_SDE_WA_NV(X, h, y, y, &nv);
        break;
      case Euler_Maruyama:
        st = next_SDE_WA_EM(X, h, y, y, r);
        break;
      default:
        st = next_SDE_WA_NN(X, h, y, y, r);
        break;
      }
      if (st != SDE_WA_SUCCESS){
        *fail_path = p;
        *fail_step = n;
        return st;
      }
      if (traj) memcpy(traj + ((size_t)p*(n_steps+1) + n + 1)*N, y,
                       sizeof(double)*N);
    }
  }
  return SDE_WA_SUCCESS;
}
