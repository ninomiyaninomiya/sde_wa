# SPDX-License-Identifier: LGPL-2.1-only
# Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
"""Python interface to the SDE_WA C library."""

import numpy as np

from ._sde_wa_cffi import ffi, lib

__all__ = ["SDE", "Solver", "SDEWAError", "ALGORITHMS"]

_DOUBLE = 8  # sizeof(double)

ALGORITHMS = {
    "EM": lib.Euler_Maruyama,
    "NV": lib.Ninomiya_Victoir,
    "NN": lib.Ninomiya_Ninomiya,
}
_ALG_ALIASES = {
    "em": "EM", "euler": "EM", "euler_maruyama": "EM", "euler-maruyama": "EM",
    "nv": "NV", "ninomiya_victoir": "NV", "ninomiya-victoir": "NV",
    "nn": "NN", "ninomiya_ninomiya": "NN", "ninomiya-ninomiya": "NN",
}
_SDE_TYPES = {"ito": lib.ITO_SDE, "stratonovich": lib.STR_SDE,
              "str": lib.STR_SDE}
_FP_CHECK = {"none": lib.SDE_WA_FP_CHECK_NONE,
             "step": lib.SDE_WA_FP_CHECK_STEP,
             "all": lib.SDE_WA_FP_CHECK_ALL}
_ERRORS = {
    lib.SDE_WA_FAILURE: "SDE_WA_FAILURE (generic failure)",
    lib.SDE_WA_NOMEM: "SDE_WA_NOMEM (memory allocation failed)",
    lib.SDE_WA_EINVAL: "SDE_WA_EINVAL (invalid argument or incomplete SDE)",
    lib.SDE_WA_EVF: "SDE_WA_EVF (a user-supplied function returned non-zero)",
    lib.SDE_WA_ENONFINITE: "SDE_WA_ENONFINITE (NaN or infinity)",
}


class SDEWAError(RuntimeError):
    """Error code returned by the C library.

    Attributes ``code`` (the C return code), ``path`` and ``step`` (where
    the failure happened in :meth:`Solver.simulate`, or ``None``).
    """

    def __init__(self, code, path=None, step=None):
        self.code = code
        self.path = path
        self.step = step
        msg = _ERRORS.get(code, f"error code {code}")
        if path is not None:
            msg += f" at path {path}, step {step}"
        super().__init__(msg)


# ---------------------------------------------------------------------------
# Callbacks from C into Python.  ``handle`` is the cffi handle of an SDE.

def _guard(fn):
    """Run a callback; on an exception remember it on the SDE and return
    SDE_WA_EVF so that the C library aborts the step."""
    def wrapper(i, *args):
        sde = ffi.from_handle(args[-1])
        try:
            return fn(sde, i, *args[:-1])
        except BaseException as e:  # re-raised by Solver._check
            if sde._exc is None:
                sde._exc = e
            return lib.SDE_WA_EVF
    wrapper.__name__ = fn.__name__
    return wrapper


# The C arrays are copied into NumPy buffers owned by the SDE (cheaper than
# wrapping each pointer in a new array), so the array a user function receives
# is valid only during the call.

@ffi.def_extern(error=lib.SDE_WA_EVF)
@_guard
def sde_wa_py_call_V(sde, i, y, dy):
    ffi.memmove(sde._yp, y, sde._nbytes)
    sde._db[:] = sde._py_V[i](sde._yb)
    ffi.memmove(dy, sde._dp, sde._nbytes)
    return 0


@ffi.def_extern(error=lib.SDE_WA_EVF)
@_guard
def sde_wa_py_call_J(sde, i, y, dVdy):
    n = sde.dim_y
    ffi.memmove(sde._yp, y, sde._nbytes)
    sde._Jb[:] = np.reshape(sde._py_J[i](sde._yb), (n, n))
    for j in range(n):  # the rows are separate arrays in the C library
        ffi.memmove(dVdy[j], sde._Jp + j * n, sde._nbytes)
    return 0


@ffi.def_extern(error=lib.SDE_WA_EVF)
@_guard
def sde_wa_py_call_E(sde, i, s, y, ey):
    ffi.memmove(sde._yp, y, sde._nbytes)
    sde._db[:] = sde._py_E[i](s, sde._yb)
    ffi.memmove(ey, sde._dp, sde._nbytes)
    return 0


# ---------------------------------------------------------------------------

def _as_c_function(f, ctype):
    """Return a cffi function pointer of type ``ctype`` if ``f`` is a compiled
    function, or ``None`` if ``f`` is a Python callable.

    Accepted compiled functions: a cffi function pointer (from any FFI
    instance), an integer address, or an object with an integer ``address``
    attribute (e.g. a ``numba.cfunc``)."""
    if isinstance(f, ffi.CData):
        return ffi.cast(ctype, f)
    if isinstance(f, (int, np.integer)) and not isinstance(f, bool):
        return ffi.cast(ctype, int(f))
    addr = getattr(f, "address", None)
    if isinstance(addr, int):
        return ffi.cast(ctype, addr)
    if callable(f):
        return None
    raise TypeError(f"not a callable or a C function pointer: {f!r}")


class SDE:
    """The SDE

        dY = V_0(Y) dt + sum_{i=1}^d V_i(Y) dB^i        (Ito), or
        dY = V_0(Y) dt + sum_{i=1}^d V_i(Y) o dB^i      (Stratonovich),

    with Y in R^N.

    Parameters
    ----------
    dim_y : int
        N, the dimension of Y.
    V : sequence of length d+1
        Vector fields V_0, ..., V_d.  Each entry is either a Python callable
        ``V_i(y) -> array of shape (N,)`` (``y`` is a NumPy array of shape
        (N,) that is reused: do not modify or keep it) or a compiled C function
        ``int V(const double y[], double dy[], void *params)`` (see
        :func:`sde_wa.compile_c` and ``numba.cfunc``).
    sde_type : "ito" or "stratonovich"
    jacobians : sequence of length d+1, optional
        Jacobians of V_1..V_d (entry 0 is ignored; use ``None``).  A Python
        callable returns the N x N matrix ``J[j, k] = dV_i^j/dy^k``.  They are
        needed to convert the drift: Ito form with NV/NN, Stratonovich form
        with EM.
    exp_flows : sequence of length d+1, optional
        Exact flows ``exp(s V_i)(y)`` (Python signature ``E(s, y)``), used
        by NV instead of Runge--Kutta for the entries that are not None.
        Entry 0 is the flow of the Stratonovich drift.
    params : optional
        Passed as ``void *params`` to compiled functions.  A NumPy array (it
        is converted to a contiguous float64 array and kept alive), a cffi
        pointer or an integer address.  Python callables do not see it; use
        closures instead.
    """

    def __init__(self, dim_y, V, sde_type="ito", jacobians=None,
                 exp_flows=None, params=None):
        V = list(V)
        if len(V) < 2:
            raise ValueError("V must contain V_0 and at least one V_i")
        d = len(V) - 1
        self._exc = None
        self.dim_y = int(dim_y)
        self.dim_bm = d
        if self.dim_y < 1:
            raise ValueError("dim_y must be >= 1")
        try:
            self.sde_type = _SDE_TYPES[sde_type.lower()]
        except (KeyError, AttributeError):
            raise ValueError(f"sde_type must be 'ito' or 'stratonovich', "
                             f"not {sde_type!r}") from None

        def pad(seq, name):
            if seq is None:
                return [None] * (d + 1)
            seq = list(seq)
            if len(seq) != d + 1:
                raise ValueError(f"{name} must have length d+1 = {d + 1}")
            return seq

        J = pad(jacobians, "jacobians")
        E = pad(exp_flows, "exp_flows")
        J[0] = None  # the Jacobian of V_0 is never used

        cV = [_as_c_function(f, "SDE_WA_VF") for f in V]
        cJ = [None if f is None else _as_c_function(f, "SDE_WA_JACOBIAN")
              for f in J]
        cE = [None if f is None else _as_c_function(f, "SDE_WA_EXP_V")
              for f in E]
        self._py_V = [f if c is None else None for f, c in zip(V, cV)]
        self._py_J = [f if (f is not None and c is None) else None
                      for f, c in zip(J, cJ)]
        self._py_E = [f if (f is not None and c is None) else None
                      for f, c in zip(E, cE)]
        uses_python = any(f is not None
                          for f in self._py_V + self._py_J + self._py_E)

        # params for compiled functions
        self._params_ref = None
        if params is None:
            user_params = ffi.NULL
        elif isinstance(params, ffi.CData):
            user_params = ffi.cast("void *", params)
            self._params_ref = params
        elif isinstance(params, int):
            user_params = ffi.cast("void *", params)
        else:
            arr = np.ascontiguousarray(params, dtype=np.float64)
            self._params_ref = arr
            user_params = ffi.cast("void *", ffi.from_buffer(arr))

        self._sys = ffi.gc(lib.alloc_SDE_WA_SYSTEM(self.dim_y, d, ffi.NULL),
                           lib.free_SDE_WA_SYSTEM)
        if self._sys == ffi.NULL:
            raise MemoryError("alloc_SDE_WA_SYSTEM failed")
        self._sys.sde_type = self.sde_type

        if uses_python:
            if d > lib.SDE_WA_PY_MAX_BM:
                raise ValueError(f"Python callables support d <= "
                                 f"{lib.SDE_WA_PY_MAX_BM}")
            n = self.dim_y
            self._nbytes = n * _DOUBLE
            self._yb, self._db, self._Jb = (np.empty(n), np.empty(n),
                                            np.empty((n, n)))
            self._yp = ffi.from_buffer("double[]", self._yb)
            self._dp = ffi.from_buffer("double[]", self._db)
            self._Jp = ffi.from_buffer("double[]", self._Jb)
            self._handle = ffi.new_handle(self)
            self._ctx = ffi.new("sde_wa_py_ctx *")
            self._ctx.handle = self._handle
            self._ctx.user_params = user_params
            self._sys.params = self._ctx
            for i in range(d + 1):
                if cV[i] is not None:
                    self._ctx.cV[i] = cV[i]
                self._sys.V[i] = lib.sde_wa_py_V_tramp[i]
                if J[i] is not None:
                    if cJ[i] is not None:
                        self._ctx.cJ[i] = cJ[i]
                    self._sys.drift_corrector[i] = lib.sde_wa_py_J_tramp[i]
                if E[i] is not None:
                    if cE[i] is not None:
                        self._ctx.cE[i] = cE[i]
                    self._sys.exp_sV[i] = lib.sde_wa_py_E_tramp[i]
        else:
            # everything compiled: no Python in the inner loop at all
            self._sys.params = user_params
            for i in range(d + 1):
                self._sys.V[i] = cV[i]
                if cJ[i] is not None:
                    self._sys.drift_corrector[i] = cJ[i]
                if cE[i] is not None:
                    self._sys.exp_sV[i] = cE[i]
        self._keep = (V, J, E, cV, cJ, cE)

    @property
    def is_compiled(self):
        """True if no user function is a Python callable."""
        return not any(f is not None
                       for f in self._py_V + self._py_J + self._py_E)


def _normalise_alg(alg):
    key = _ALG_ALIASES.get(str(alg).lower(), str(alg).upper())
    if key not in ALGORITHMS:
        raise ValueError(f"alg must be 'EM', 'NV' or 'NN', not {alg!r}")
    return key


class Solver:
    """One scheme (EM, NV or NN) applied to an :class:`SDE`.

    Parameters
    ----------
    sde : SDE
    alg : "EM", "NV" or "NN"
    rk_order : 5 or 7
        Order of the Runge--Kutta method used for the ODE flows of NV/NN.
    fp_check : "none", "step" (default) or "all"
        NaN/infinity checks of the C library.

    A Solver is not thread-safe; create one per thread.
    """

    def __init__(self, sde, alg="NN", rk_order=5, fp_check="step"):
        if not isinstance(sde, SDE):
            raise TypeError("sde must be an SDE")
        self.sde = sde
        self.alg = _normalise_alg(alg)
        self.rk_order = int(rk_order)
        if self.rk_order not in (5, 7):
            raise ValueError("rk_order must be 5 or 7")
        sl = lib.alloc_SDE_WA_SLTN(ALGORITHMS[self.alg], self.rk_order,
                                   sde._sys)
        if sl == ffi.NULL:
            raise SDEWAError(lib.SDE_WA_EINVAL)
        self._sl = ffi.gc(sl, lib.free_SDE_WA_SLTN)
        self.set_fp_check(fp_check)
        self.rv_per_step = lib.sde_wa_py_rv_per_step(self._sl)

    def set_fp_check(self, level):
        """Select the NaN/infinity checks: "none", "step" or "all"."""
        try:
            code = _FP_CHECK[level]
        except KeyError:
            raise ValueError("level must be 'none', 'step' or 'all'") from None
        self._check(lib.set_SDE_WA_fp_check(self._sl, code))

    # -- helpers ------------------------------------------------------------
    def _check(self, status, path=None, step=None):
        exc = self.sde._exc
        self.sde._exc = None
        if status != lib.SDE_WA_SUCCESS:
            err = SDEWAError(status, path, step)
            if exc is not None:
                raise err from exc
            raise err

    def random_inputs(self, n_paths, n_steps, rng=None):
        """Random input for :meth:`simulate`: an array of shape
        (n_paths, n_steps, k) with

        * EM: k = d,   i.i.d. N(0,1);
        * NV: k = 1+d, column 0 a fair coin in {0, 1}, then d i.i.d. N(0,1);
        * NN: k = 2d,  i.i.d. N(0,1) (eta_1^1..eta_1^d, eta_2^1..eta_2^d).

        Replace this by your own (e.g. quasi-Monte Carlo) input if you like.
        """
        rng = np.random.default_rng(rng)
        k = self.rv_per_step
        z = rng.standard_normal((n_paths, n_steps, k))
        if self.alg == "NV":
            z[:, :, 0] = rng.integers(0, 2, size=(n_paths, n_steps))
        return z

    def enumerate_inputs(self, n_steps):
        """All random inputs of a discrete model, with their weights.

        Each N(0,1) is replaced by the 3-point Gauss--Hermite rule
        (+-sqrt(3) with weight 1/6, 0 with weight 2/3), which matches the
        Gaussian moments up to order 5, and the NV coin is enumerated.
        This does not change the weak order of EM, NV or NN, and
        ``sum(w * f(simulate(..., rv=rv)))`` is then the *exact*
        expectation of the scheme: weak errors without Monte Carlo noise.

        Returns ``(rv, w)`` with rv of shape (M, n_steps, k), w of shape
        (M,), where M = c**n_steps and c = 3**d (EM), 2*3**d (NV),
        9**d (NN).  Keep d and n_steps small.
        """
        x = np.array([-np.sqrt(3.0), 0.0, np.sqrt(3.0)])
        wx = np.array([1.0, 4.0, 1.0]) / 6.0
        d = self.sde.dim_bm
        n_gauss = 2 * d if self.alg == "NN" else d
        g = np.array(np.meshgrid(*[np.arange(3)] * n_gauss, indexing="ij"))
        g = g.reshape(n_gauss, -1).T                     # (3**n_gauss, n)
        pts, wts = x[g], np.prod(wx[g], axis=1)
        if self.alg == "NV":
            pts = np.concatenate([
                np.column_stack([np.full(len(pts), c), pts]) for c in (0, 1)])
            wts = np.concatenate([wts, wts]) / 2.0
        c = len(pts)
        M = c ** n_steps
        if M > 50_000_000:
            raise ValueError(f"{M} paths: reduce n_steps")
        idx = np.array(np.meshgrid(*[np.arange(c)] * n_steps, indexing="ij"))
        idx = idx.reshape(n_steps, -1).T                 # (M, n_steps)
        return pts[idx], np.prod(wts[idx], axis=1)

    # -- one step -----------------------------------------------------------
    def step(self, h, y, rv):
        """One step of size h from y.  ``rv`` is one row of
        :meth:`random_inputs` (length k); for NV, rv[0] is the coin.
        Returns a new array."""
        y = np.ascontiguousarray(y, dtype=np.float64).reshape(self.sde.dim_y)
        rv = np.ascontiguousarray(rv, dtype=np.float64).reshape(
            self.rv_per_step)
        out = np.empty_like(y)
        py = ffi.from_buffer("double[]", y)
        po = ffi.from_buffer("double[]", out)
        if self.alg == "EM":
            st = lib.next_SDE_WA_EM(self._sl, h, py, po,
                                    ffi.from_buffer("double[]", rv))
        elif self.alg == "NN":
            st = lib.next_SDE_WA_NN(self._sl, h, py, po,
                                    ffi.from_buffer("double[]", rv))
        else:
            nv = ffi.new("RV_NV *")
            nv.rv_nv_b = lib.Coin_H if rv[0] != 0.0 else lib.Coin_T
            normals = rv[1:].copy()
            nv.rv_nv_n = ffi.from_buffer("double[]", normals)
            st = lib.next_SDE_WA_NV(self._sl, h, py, po, nv)
        self._check(st)
        return out

    # -- many paths ---------------------------------------------------------
    def simulate(self, y0, T, n_steps, n_paths=None, rng=None, rv=None,
                 return_paths=False):
        """Simulate paths on [0, T] with ``n_steps`` equal steps.

        Parameters
        ----------
        y0 : array of shape (N,) or (n_paths, N)
        T : float
        n_steps : int
        n_paths : int, optional (taken from ``rv`` or ``y0`` if omitted)
        rng : numpy Generator or seed, used when ``rv`` is None
        rv : array (n_paths, n_steps, k), optional; see :meth:`random_inputs`
        return_paths : bool
            If True return the whole paths, shape (n_paths, n_steps+1, N);
            otherwise the values at T, shape (n_paths, N).

        The loop over paths and steps runs in C.
        """
        N = self.sde.dim_y
        y0 = np.asarray(y0, dtype=np.float64)
        if n_paths is None:
            if rv is not None:
                n_paths = np.shape(rv)[0]
            elif y0.ndim == 2:
                n_paths = y0.shape[0]
            else:
                raise ValueError("n_paths is required")
        n_paths, n_steps = int(n_paths), int(n_steps)
        if n_steps < 1:
            raise ValueError("n_steps must be >= 1")
        y0 = np.ascontiguousarray(np.broadcast_to(y0, (n_paths, N)))
        if rv is None:
            rv = self.random_inputs(n_paths, n_steps, rng)
        rv = np.ascontiguousarray(rv, dtype=np.float64)
        if rv.shape != (n_paths, n_steps, self.rv_per_step):
            raise ValueError(f"rv must have shape "
                             f"{(n_paths, n_steps, self.rv_per_step)}, "
                             f"not {rv.shape}")
        out = np.empty((n_paths, N))
        traj = np.empty((n_paths, n_steps + 1, N)) if return_paths else None
        fp = ffi.new("int *")
        fs = ffi.new("int *")
        st = lib.sde_wa_py_simulate(
            self._sl, n_paths, n_steps, float(T) / n_steps,
            ffi.from_buffer("double[]", y0), ffi.from_buffer("double[]", rv),
            ffi.from_buffer("double[]", out),
            ffi.from_buffer("double[]", traj) if return_paths else ffi.NULL,
            fp, fs)
        self._check(st, fp[0], fs[0])
        return traj if return_paths else out

    def expectation(self, f, y0, T, n_steps, n_paths, rng=None,
                    batch_size=100_000):
        """Monte Carlo estimate of E[f(Y_T)].

        ``f`` maps an array of shape (m, N) to an array of shape (m,) or
        (m, p).  Paths are simulated in batches of ``batch_size`` to bound
        memory.  Returns ``(mean, standard_error)``.
        """
        rng = np.random.default_rng(rng)
        n_paths = int(n_paths)
        s1 = s2 = 0.0
        done = 0
        while done < n_paths:
            m = min(batch_size, n_paths - done)
            v = np.asarray(f(self.simulate(y0, T, n_steps, m, rng=rng)),
                           dtype=np.float64)
            s1 = s1 + v.sum(axis=0)
            s2 = s2 + (v * v).sum(axis=0)
            done += m
        mean = s1 / n_paths
        var = np.maximum(s2 / n_paths - mean * mean, 0.0)
        se = np.sqrt(var / max(n_paths - 1, 1))
        return mean, se
