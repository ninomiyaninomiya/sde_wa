# SPDX-License-Identifier: LGPL-2.1-only
# Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
"""Three ways to give the vector fields, and their speed.

A two-dimensional Stratonovich SDE (the one in examples/quickstart.c)

    dY = V_0(Y) dt + V_1(Y) o dB,
    V_0(y) = (0, -y_2),   V_1(y) = (y_2, -y_1)     (a rotation),

computed with three back ends on the same random input:

  1. Python callables (simplest, slowest: every evaluation calls Python);
  2. C source compiled at run time by sde_wa.compile_c (fastest);
  3. numba.cfunc (if numba is installed): Python syntax, compiled speed.

The exact flow of V_1 (a rotation) is also supplied, so NV does not need
Runge--Kutta for it.

    python python/examples/callbacks.py
"""

import time

import numpy as np

import sde_wa

T, n_steps, y0 = 1.0, 8, [1.0, 0.0]


# 1. Python callables ------------------------------------------------------
def V0(y):
    return [0.0, -y[1]]


def V1(y):
    return [y[1], -y[0]]


def exp_V1(s, y):  # exact flow of V_1: rotation by angle s
    cs, sn = np.cos(s), np.sin(s)
    return [cs * y[0] + sn * y[1], -sn * y[0] + cs * y[1]]


def J1(y):  # Jacobian of V_1; EM needs it for the Stratonovich form
    return [[0.0, 1.0], [-1.0, 0.0]]


python_sde = sde_wa.SDE(2, [V0, V1], sde_type="stratonovich",
                        jacobians=[None, J1], exp_flows=[None, exp_V1])

# 2. C source -------------------------------------------------------------
cf = sde_wa.compile_c("""
int V0(const double y[], double dy[], void *p){
  (void)p;  dy[0] = 0.0;  dy[1] = -y[1];  return 0; }
int V1(const double y[], double dy[], void *p){
  (void)p;  dy[0] = y[1];  dy[1] = -y[0];  return 0; }
int exp_V1(double s, const double y[], double e[], void *p){
  (void)p;
  e[0] =  cos(s)*y[0] + sin(s)*y[1];
  e[1] = -sin(s)*y[0] + cos(s)*y[1];
  return 0; }
int J1(const double y[], double *J[], void *p){
  (void)y; (void)p;
  J[0][0] = 0.0;  J[0][1] = 1.0;  J[1][0] = -1.0;  J[1][1] = 0.0;
  return 0; }
""", vf=["V0", "V1"], jacobian=["J1"], exp=["exp_V1"])
c_sde = sde_wa.SDE(2, [cf["V0"], cf["V1"]], sde_type="stratonovich",
                   jacobians=[None, cf["J1"]], exp_flows=[None, cf["exp_V1"]])

back_ends = [("Python callables", python_sde, 2_000),
             ("compile_c", c_sde, 200_000)]

# 3. numba.cfunc (optional) ------------------------------------------------
try:
    import math

    from numba import cfunc, types

    vf_sig = types.intc(types.CPointer(types.double),
                        types.CPointer(types.double), types.voidptr)
    exp_sig = types.intc(types.double, types.CPointer(types.double),
                         types.CPointer(types.double), types.voidptr)
    jac_sig = types.intc(types.CPointer(types.double),
                         types.CPointer(types.CPointer(types.double)),
                         types.voidptr)

    @cfunc(vf_sig)
    def nb_V0(y, dy, p):
        dy[0] = 0.0
        dy[1] = -y[1]
        return 0

    @cfunc(vf_sig)
    def nb_V1(y, dy, p):
        dy[0] = y[1]
        dy[1] = -y[0]
        return 0

    @cfunc(exp_sig)
    def nb_exp_V1(s, y, e, p):
        cs, sn = math.cos(s), math.sin(s)
        e[0] = cs * y[0] + sn * y[1]
        e[1] = -sn * y[0] + cs * y[1]
        return 0

    @cfunc(jac_sig)
    def nb_J1(y, J, p):
        J[0][0] = 0.0
        J[0][1] = 1.0
        J[1][0] = -1.0
        J[1][1] = 0.0
        return 0

    numba_sde = sde_wa.SDE(2, [nb_V0, nb_V1], sde_type="stratonovich",
                           jacobians=[None, nb_J1],
                           exp_flows=[None, nb_exp_V1])
    back_ends.append(("numba.cfunc", numba_sde, 200_000))
except ImportError:
    print("(numba not installed: skipping the numba back end)")

if __name__ == "__main__":
    print(f"E[Y_T] with T = {T}, n = {n_steps} steps; same random input for "
          f"all back ends")
    print(f"  {'back end':18} {'scheme':6} {'paths':>7} {'E[Y^1_T]':>10} "
          f"{'E[Y^2_T]':>10} {'us/path':>8}")
    for alg in ("EM", "NV", "NN"):
        rv = sde_wa.Solver(c_sde, alg).random_inputs(200_000, n_steps, rng=1)
        for name, sde, M in back_ends:
            solver = sde_wa.Solver(sde, alg)
            t0 = time.perf_counter()
            Y = solver.simulate(y0, T, n_steps, rv=rv[:M])
            dt = time.perf_counter() - t0
            m = Y.mean(axis=0)
            print(f"  {name:18} {alg:6} {M:7d} {m[0]:10.6f} {m[1]:10.6f} "
                  f"{1e6 * dt / M:8.2f}")
        # the back ends must agree path by path
        Yp = sde_wa.Solver(python_sde, alg).simulate(y0, T, n_steps,
                                                     rv=rv[:200])
        Yc = sde_wa.Solver(c_sde, alg).simulate(y0, T, n_steps, rv=rv[:200])
        print(f"  max |Python - C| over 200 paths: "
              f"{np.abs(Yp - Yc).max():.1e}")
