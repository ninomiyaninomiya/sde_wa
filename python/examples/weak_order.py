# SPDX-License-Identifier: LGPL-2.1-only
# Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
"""Weak errors of EM, NV and NN for an SDE with a known expectation.

The affine SDE (Ito form)

    dX = (a + b X) dt + (e + c X) dB,   X(0) = x0,

has non-commuting vector fields V_0 = a + b x, V_1 = e + c x (b e != a c),
and its moments m_k(t) = E[X(t)^k] solve the closed linear ODE

    m_k' = k (a m_{k-1} + b m_k)
         + k(k-1)/2 (e^2 m_{k-2} + 2 e c m_{k-1} + c^2 m_k),

so E[f(X_T)] is known exactly for polynomial f.

Part 1 computes the expectation of each scheme exactly by enumerating a
discrete model of the random input (Solver.enumerate_inputs): the weak error
is then free of Monte Carlo noise and the orders 1 (EM) and 2 (NV, NN) are
plainly visible.  Part 2 does the usual Monte Carlo with compiled vector
fields.

    python python/examples/weak_order.py
"""

import time

import numpy as np

import sde_wa

a, b, c, e = 0.5, -1.0, 0.4, 0.3
x0 = 1.0


def exact_moments(K, T, n=20000):
    """[E X_T^0, ..., E X_T^K] by RK4 on the moment ODE m' = A m."""
    A = np.zeros((K + 1, K + 1))
    for k in range(1, K + 1):
        A[k, k - 1] += k * a + k * (k - 1) * e * c
        A[k, k] += k * b + 0.5 * k * (k - 1) * c * c
        if k >= 2:
            A[k, k - 2] += 0.5 * k * (k - 1) * e * e
    m = x0 ** np.arange(K + 1.0)
    h = T / n
    for _ in range(n):
        k1 = A @ m
        k2 = A @ (m + 0.5 * h * k1)
        k3 = A @ (m + 0.5 * h * k2)
        k4 = A @ (m + h * k3)
        m = m + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return m


# The vector fields, written in C (fast path).  params = [a, b, c, e].
C_SOURCE = """
int V0(const double y[], double dy[], void *p){
  const double *q = p;  dy[0] = q[0] + q[1]*y[0];  return 0; }
int V1(const double y[], double dy[], void *p){
  const double *q = p;  dy[0] = q[3] + q[2]*y[0];  return 0; }
int J1(const double y[], double *J[], void *p){
  const double *q = p;  (void)y;  J[0][0] = q[2];  return 0; }
"""


def make_sde():
    cf = sde_wa.compile_c(C_SOURCE, vf=["V0", "V1"], jacobian=["J1"])
    # Ito form: NV and NN need the Jacobian of V_1 to obtain the
    # Stratonovich drift.
    return sde_wa.SDE(1, [cf["V0"], cf["V1"]], sde_type="ito",
                      jacobians=[None, cf["J1"]], params=[a, b, c, e])


def part1(sde, f, exact, T):
    print("Part 1: exact expectation of each scheme (3-point Gauss-Hermite "
          "model of N(0,1))")
    print(f"  T = {T}, E[X_T^4] = {exact:.12f}")
    print(f"  {'scheme':6} {'n':>3} {'paths':>8} {'weak error':>12} "
          f"{'order':>6}")
    for alg, ns in (("EM", (2, 4, 8)), ("NV", (1, 2, 4)), ("NN", (1, 2, 4))):
        solver = sde_wa.Solver(sde, alg)
        prev = None
        for n in ns:
            rv, w = solver.enumerate_inputs(n)
            Y = solver.simulate([x0], T, n, rv=rv)
            err = abs(w @ f(Y) - exact)
            order = "" if prev is None else f"{np.log2(prev / err):6.2f}"
            print(f"  {alg:6} {n:3d} {len(w):8d} {err:12.3e} {order:>6}")
            prev = err


def part2(sde, f, exact, T, n_paths=1_000_000):
    print(f"\nPart 2: Monte Carlo, {n_paths} pseudo-random paths, f(x) = x^2")
    print(f"  T = {T}, E[X_T^2] = {exact:.6f}")
    print(f"  {'scheme':6} {'n':>3} {'estimate':>10} {'error':>10} "
          f"{'2*std.err':>10} {'time[s]':>8}")
    for alg in ("EM", "NV", "NN"):
        solver = sde_wa.Solver(sde, alg)
        for n in (1, 2, 4, 8):
            t0 = time.perf_counter()
            mean, se = solver.expectation(f, [x0], T, n, n_paths, rng=12345)
            t1 = time.perf_counter()
            print(f"  {alg:6} {n:3d} {mean:10.6f} {mean - exact:+10.2e} "
                  f"{2 * se:10.2e} {t1 - t0:8.2f}")


if __name__ == "__main__":
    sde = make_sde()
    part1(sde, lambda Y: Y[:, 0] ** 4, exact_moments(4, 0.25)[4], 0.25)
    part2(sde, lambda Y: Y[:, 0] ** 2, exact_moments(2, 1.0)[2], 1.0)
