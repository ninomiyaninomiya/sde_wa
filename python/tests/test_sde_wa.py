# SPDX-License-Identifier: LGPL-2.1-only
# Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
"""Tests of the Python binding (run with pytest)."""

import numpy as np
import pytest

import sde_wa

# affine SDE dX = (a + b X) dt + (e + c X) dB, as in tests/test_weak_order.c
A, B, C, E = 0.5, -1.0, 0.4, 0.3
X0, T = 1.0, 0.25

C_SOURCE = """
int V0(const double y[], double dy[], void *p){
  const double *q = p;  dy[0] = q[0] + q[1]*y[0];  return 0; }
int V0s(const double y[], double dy[], void *p){   /* Stratonovich drift */
  const double *q = p;
  dy[0] = q[0] + q[1]*y[0] - 0.5*q[2]*(q[3] + q[2]*y[0]);  return 0; }
int V1(const double y[], double dy[], void *p){
  const double *q = p;  dy[0] = q[3] + q[2]*y[0];  return 0; }
int J1(const double y[], double *J[], void *p){
  const double *q = p;  (void)y;  J[0][0] = q[2];  return 0; }
"""


@pytest.fixture(scope="module")
def cf():
    return sde_wa.compile_c(C_SOURCE, vf=["V0", "V0s", "V1"], jacobian="J1")


def python_sde(ito=True):
    if ito:
        v0 = lambda y: A + B * y
    else:
        v0 = lambda y: A + B * y - 0.5 * C * (E + C * y)
    return sde_wa.SDE(1, [v0, lambda y: E + C * y],
                      sde_type="ito" if ito else "stratonovich",
                      jacobians=[None, lambda y: [[C]]])


def compiled_sde(cf, ito=True):
    return sde_wa.SDE(1, [cf["V0"] if ito else cf["V0s"], cf["V1"]],
                      sde_type="ito" if ito else "stratonovich",
                      jacobians=[None, cf["J1"]], params=[A, B, C, E])


def exact_m4(n=20000):
    K = 4
    Am = np.zeros((K + 1, K + 1))
    for k in range(1, K + 1):
        Am[k, k - 1] += k * A + k * (k - 1) * E * C
        Am[k, k] += k * B + 0.5 * k * (k - 1) * C * C
        if k >= 2:
            Am[k, k - 2] += 0.5 * k * (k - 1) * E * E
    m = X0 ** np.arange(K + 1.0)
    h = T / n
    for _ in range(n):
        k1 = Am @ m
        k2 = Am @ (m + 0.5 * h * k1)
        k3 = Am @ (m + 0.5 * h * k2)
        k4 = Am @ (m + h * k3)
        m = m + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return m[K]


def scheme_expectation(solver, n):
    rv, w = solver.enumerate_inputs(n)
    return w @ solver.simulate([X0], T, n, rv=rv)[:, 0] ** 4


@pytest.mark.parametrize("alg,rk,ito,n1,lo,hi", [
    ("EM", 5, True, 4, 0.8, 1.3),
    ("EM", 5, False, 4, 0.8, 1.3),
    ("NV", 5, True, 2, 1.7, 2.5),
    ("NV", 5, False, 2, 1.7, 2.5),
    ("NV", 7, False, 2, 1.7, 2.5),
    ("NN", 5, True, 2, 1.7, 2.5),
    ("NN", 7, False, 2, 1.7, 2.5),
])
def test_weak_order(cf, alg, rk, ito, n1, lo, hi):
    exact = exact_m4()
    s = sde_wa.Solver(compiled_sde(cf, ito), alg, rk_order=rk)
    e1 = abs(scheme_expectation(s, n1) - exact)
    e2 = abs(scheme_expectation(s, 2 * n1) - exact)
    assert lo <= np.log2(e1 / e2) <= hi


@pytest.mark.parametrize("alg", ["EM", "NV", "NN"])
@pytest.mark.parametrize("ito", [True, False])
def test_python_equals_compiled(cf, alg, ito):
    sp = sde_wa.Solver(python_sde(ito), alg)
    sc = sde_wa.Solver(compiled_sde(cf, ito), alg)
    rv = sp.random_inputs(50, 3, rng=0)
    np.testing.assert_allclose(sp.simulate([X0], T, 3, rv=rv),
                               sc.simulate([X0], T, 3, rv=rv), rtol=1e-14)


def test_mixed_python_and_compiled(cf):
    mixed = sde_wa.SDE(1, [cf["V0"], lambda y: E + C * y], "ito",
                       jacobians=[None, cf["J1"]], params=[A, B, C, E])
    assert not mixed.is_compiled
    sm = sde_wa.Solver(mixed, "NN")
    sc = sde_wa.Solver(compiled_sde(cf), "NN")
    assert sde_wa.Solver(compiled_sde(cf), "NN").sde.is_compiled
    rv = sm.random_inputs(20, 2, rng=1)
    np.testing.assert_allclose(sm.simulate([X0], T, 2, rv=rv),
                               sc.simulate([X0], T, 2, rv=rv), rtol=1e-14)


@pytest.mark.parametrize("alg", ["EM", "NV", "NN"])
def test_step_matches_simulate(alg):
    s = sde_wa.Solver(python_sde(), alg)
    rv = s.random_inputs(4, 3, rng=2)
    paths = s.simulate([X0], T, 3, rv=rv, return_paths=True)
    assert paths.shape == (4, 4, 1)
    for p in range(4):
        y = np.array([X0])
        for n in range(3):
            y = s.step(T / 3, y, rv[p, n])
            np.testing.assert_allclose(y, paths[p, n + 1], rtol=1e-15)


def test_shapes_and_inputs():
    s = sde_wa.Solver(python_sde(), "NV")
    rv = s.random_inputs(10, 5, rng=0)
    assert rv.shape == (10, 5, 2)
    assert set(np.unique(rv[:, :, 0])) <= {0.0, 1.0}
    assert sde_wa.Solver(python_sde(), "NN").rv_per_step == 2
    assert sde_wa.Solver(python_sde(), "EM").rv_per_step == 1
    Y = s.simulate(np.full((10, 1), X0), T, 5, rv=rv)
    assert Y.shape == (10, 1)
    with pytest.raises(ValueError):
        s.simulate([X0], T, 5, rv=rv[:, :, :1])
    with pytest.raises(ValueError):
        s.simulate([X0], T, 5)  # n_paths missing
    m, se = s.expectation(lambda Y: Y[:, 0], [X0], T, 4, 1000, rng=0,
                          batch_size=300)
    assert np.isfinite(m) and se > 0


def test_enumerate_inputs_weights():
    for alg, c in (("EM", 3), ("NV", 6), ("NN", 9)):
        s = sde_wa.Solver(python_sde(), alg)
        rv, w = s.enumerate_inputs(2)
        assert rv.shape == (c ** 2, 2, s.rv_per_step)
        assert abs(w.sum() - 1) < 1e-14
        # Gaussian moments up to order 5 are matched
        z = rv[:, 0, -1]
        for k, mk in enumerate([1, 0, 1, 0, 3, 0]):
            assert abs(w @ z ** k - mk) < 1e-12


def test_bad_arguments():
    with pytest.raises(ValueError):
        sde_wa.SDE(1, [lambda y: y])
    with pytest.raises(ValueError):
        sde_wa.SDE(1, [lambda y: y, lambda y: y], sde_type="foo")
    with pytest.raises(ValueError):
        sde_wa.Solver(python_sde(), "XX")
    with pytest.raises(ValueError):
        sde_wa.Solver(python_sde(), "NN", rk_order=4)
    with pytest.raises(TypeError):
        sde_wa.SDE(1, [lambda y: y, "not a function"])


def test_missing_jacobian_is_reported():
    # Ito form with NN needs the Jacobian of V_1
    sde = sde_wa.SDE(1, [lambda y: -y, lambda y: y], "ito")
    with pytest.raises(sde_wa.SDEWAError) as ei:
        sde_wa.Solver(sde, "NN").simulate([1.0], 1.0, 2, 3, rng=0)
    assert ei.value.code == 2  # SDE_WA_EINVAL


def test_python_exception_is_chained():
    def bad(y):
        raise ZeroDivisionError("boom")
    sde = sde_wa.SDE(1, [bad, lambda y: y], "stratonovich")
    with pytest.raises(sde_wa.SDEWAError) as ei:
        sde_wa.Solver(sde, "NV").simulate([1.0], 1.0, 4, 3, rng=0)
    assert ei.value.code == 3 and ei.value.path == 0 and ei.value.step == 0
    assert isinstance(ei.value.__cause__, ZeroDivisionError)
    # the solver is usable afterwards
    ok = sde_wa.SDE(1, [lambda y: -y, lambda y: y], "stratonovich")
    sde_wa.Solver(ok, "NV").simulate([1.0], 1.0, 4, 3, rng=0)


def test_nonfinite_is_reported():
    sde = sde_wa.SDE(1, [lambda y: [np.nan], lambda y: y], "ito")
    with pytest.raises(sde_wa.SDEWAError) as ei:
        sde_wa.Solver(sde, "EM").simulate([1.0], 1.0, 2, 2, rng=0)
    assert ei.value.code == 4  # SDE_WA_ENONFINITE


def test_numba_cfunc():
    numba = pytest.importorskip("numba")
    sig = numba.types.intc(numba.types.CPointer(numba.types.double),
                           numba.types.CPointer(numba.types.double),
                           numba.types.voidptr)

    @numba.cfunc(sig)
    def v0(y, dy, p):
        dy[0] = -y[0]
        return 0

    @numba.cfunc(sig)
    def v1(y, dy, p):
        dy[0] = 0.5 * y[0]
        return 0

    sn = sde_wa.SDE(1, [v0, v1], "stratonovich")
    sp = sde_wa.SDE(1, [lambda y: -y, lambda y: 0.5 * y], "stratonovich")
    s1, s2 = sde_wa.Solver(sn, "NN"), sde_wa.Solver(sp, "NN")
    rv = s1.random_inputs(10, 3, rng=0)
    np.testing.assert_allclose(s1.simulate([1.0], 1.0, 3, rv=rv),
                               s2.simulate([1.0], 1.0, 3, rv=rv), rtol=1e-14)
