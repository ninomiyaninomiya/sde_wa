/*
 * sde_wa.h -- public interface of the SDE Weak Approximation Library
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

#ifndef SDE_WA_H
#define SDE_WA_H

#include <stdio.h>   /* kept for backward compatibility with 1.0 programs */
#include "sde_wa_errno.h"

#ifdef __cplusplus
extern "C" {
#endif

#define SDE_WA_VERSION_MAJOR 1
#define SDE_WA_VERSION_MINOR 1
#define SDE_WA_VERSION_PATCH 0
#define SDE_WA_VERSION_STRING "1.1.0"

/*
 * Names of enumeration constants.
 *
 * Version 1.0 used the short names ITO/STR, E_M/N_V/N_N and T/H.  The
 * descriptive names below are preferred; the short ones remain available
 * unless SDE_WA_NO_LEGACY_NAMES is defined before including this header
 * (the single letters T and H easily collide with user identifiers).
 */
enum SDE_type {
  ITO_SDE = 0,            /* Ito form */
  STR_SDE = 1             /* Stratonovich form */
#ifndef SDE_WA_NO_LEGACY_NAMES
  , ITO = ITO_SDE, STR = STR_SDE
#endif
};

enum ALG {
  Euler_Maruyama    = 0,
  Ninomiya_Victoir  = 1,
  Ninomiya_Ninomiya = 2
#ifndef SDE_WA_NO_LEGACY_NAMES
  , E_M = Euler_Maruyama, N_V = Ninomiya_Victoir, N_N = Ninomiya_Ninomiya
#endif
};

enum Bernoulli_rv {
  Coin_T = 0,             /* tail */
  Coin_H = 1              /* head */
#ifndef SDE_WA_NO_LEGACY_NAMES
  , T = Coin_T, H = Coin_H
#endif
};

/*
 * User-supplied functions.  Each returns 0 on success; any other value
 * aborts the current step and is reported as SDE_WA_EVF.  In particular a
 * vector field should return non-zero when y lies outside the domain where
 * it is defined (e.g. a negative variance), rather than returning a NaN or
 * silently truncating: weak approximation schemes need not keep Y inside
 * the domain of the SDE.
 *
 *   SDE_WA_VF        dy = V_i(y)                        (y, dy: dim_y)
 *   SDE_WA_JACOBIAN  dVdy[j][k] = d V_i^j / d y^k        (dim_y x dim_y)
 *   SDE_WA_EXP_V     exp_sVy = exp(s V_i)(y), the exact flow of V_i at time s
 */
typedef int (*SDE_WA_VF)(const double y[], double dy[], void *params);
typedef int (*SDE_WA_JACOBIAN)(const double y[], double *dVdy[], void *params);
typedef int (*SDE_WA_EXP_V)(double s, const double y[], double exp_sVy[],
                            void *params);

/*
 * Description of the SDE
 *
 *   dY(t) = V_0(Y(t)) dt + sum_{i=1}^{d} V_i(Y(t)) dB^i(t)   (Ito), or
 *   dY(t) = V_0(Y(t)) dt + sum_{i=1}^{d} V_i(Y(t)) o dB^i(t) (Stratonovich),
 *
 * with Y in R^N (N = dim_y) and a d-dimensional Brownian motion B
 * (d = dim_BM).  Arrays V, drift_corrector and exp_sV have 1+d entries and
 * are initialised to NULL by alloc_SDE_WA_SYSTEM().
 *
 *   V[i]               required for i = 0..d.
 *   drift_corrector[i] Jacobian of V_i, i = 1..d.  Required when the drift
 *                      must be converted between the Ito and Stratonovich
 *                      forms: Ito form with NV/NN, Stratonovich form with EM.
 *   exp_sV[i]          optional exact flow of V_i (NV only); when NULL the
 *                      flow is computed by a Runge--Kutta method.
 */
typedef struct {
  enum SDE_type sde_type;     /* ITO_SDE (default after allocation) or STR_SDE */
  SDE_WA_VF *V;
  SDE_WA_JACOBIAN *drift_corrector;
  SDE_WA_EXP_V *exp_sV;
  int dim_y;
  int dim_BM;
  void *params;
} SDE_WA_SYSTEM;

/* Random variables for one step of the Ninomiya--Victoir scheme. */
typedef struct {
  enum Bernoulli_rv rv_nv_b;  /* fair coin: order of V_1..V_d */
  double *rv_nv_n;            /* dim_BM independent N(0,1) samples */
} RV_NV;

/* Solver state.  Treat the members as private. */
typedef struct sde_wa_sltn {
  enum ALG alg;
  int mth_is;                 /* order of the Runge--Kutta method: 5 or 7 */
  SDE_WA_SYSTEM *sde;
  int (*one_step)(struct sde_wa_sltn *sl, double s);
  double *initv;
  double *destv;
  double *drift_step_interv;  /* intermediate values in drift correction */
  double **drift_corrector_matrix; /* for Ito <-> Stratonovich */
  union {
    double *em;
    RV_NV *nv;
    double *nn;
  } sample_pt;
  double *rk_step_interv;     /* Runge--Kutta stages for NV or NN */
  double *nn_sample_pt_interv;
  int dim_y;                  /* dimensions fixed at allocation */
  int dim_BM;
  int fp_check;               /* see set_SDE_WA_fp_check() */
} SDE_WA_SLTN;

/*
 * Checks for NaN and infinity (see set_SDE_WA_fp_check()).  The checks rely
 * on isfinite() and therefore do not work under -ffast-math.
 */
enum SDE_WA_fp_check {
  SDE_WA_FP_CHECK_NONE = 0,   /* no checks */
  SDE_WA_FP_CHECK_STEP = 1,   /* inputs and result of each step (default) */
  SDE_WA_FP_CHECK_ALL  = 2    /* also every evaluation of a user function */
};

/* Returns NULL if N < 1, d < 1, or memory is exhausted. */
SDE_WA_SYSTEM *alloc_SDE_WA_SYSTEM(int N, int d, void *params);
void free_SDE_WA_SYSTEM(SDE_WA_SYSTEM *sys);

/*
 * alg:    Euler_Maruyama, Ninomiya_Victoir or Ninomiya_Ninomiya.
 * mth_is: order of the Runge--Kutta method used for the ODE flows, 5 or 7
 *         (ignored for Euler_Maruyama).
 * Returns NULL on invalid arguments or if memory is exhausted.
 */
SDE_WA_SLTN *alloc_SDE_WA_SLTN(enum ALG alg, int mth_is, SDE_WA_SYSTEM *sde);
void free_SDE_WA_SLTN(SDE_WA_SLTN *sltn);

/* Selects the NaN/infinity checks; returns SDE_WA_EINVAL for a bad level. */
int set_SDE_WA_fp_check(SDE_WA_SLTN *sltn, int level);

/* destv := Stratonovich drift at initv, computed from the Ito drift V[0]. */
int Ito_to_Strt_drift(SDE_WA_SLTN *X, const double initv[], double destv[]);

/*
 * One step of size s >= 0 from y to dy (y and dy may be the same array).
 *
 * rv points to the random input of the step:
 *   Euler_Maruyama     double[dim_BM]    i.i.d. N(0,1)
 *   Ninomiya_Victoir   RV_NV             fair coin and dim_BM i.i.d. N(0,1)
 *   Ninomiya_Ninomiya  double[2*dim_BM]  i.i.d. N(0,1)
 *                      {eta^1_1, ..., eta^d_1, eta^1_2, ..., eta^d_2}
 * The type of *rv cannot be checked; the typed variants below are safer.
 *
 * Returns SDE_WA_SUCCESS or an error code; dy is left unchanged on error.
 * One SDE_WA_SLTN must not be used by several threads at the same time.
 */
int next_SDE_WA(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                const void *rv);

/* Typed variants: return SDE_WA_EINVAL if X was allocated for another
   algorithm. */
int next_SDE_WA_EM(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const double z[]);
int next_SDE_WA_NV(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const RV_NV *rv);
int next_SDE_WA_NN(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const double eta[]);

#ifdef __cplusplus
}
#endif

#endif /* SDE_WA_H */
