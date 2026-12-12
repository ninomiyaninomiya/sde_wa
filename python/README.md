# sde_wa — Python binding (prototype)

[日本語](README.ja.md)

A thin wrapper that makes the SDE_WA C library usable from Python. The C core
(`src/`) is built unchanged into an extension module with
[cffi](https://cffi.readthedocs.io/), and a NumPy-based interface sits on top.
All numerical work is done by the C library.

The SDEs are

$$
dY_t = V_0(Y_t)\,dt + \sum_{i=1}^{d} V_i(Y_t)\,dB^i_t \quad(\text{Itô}),\qquad
dY_t = V_0(Y_t)\,dt + \sum_{i=1}^{d} V_i(Y_t)\circ dB^i_t \quad(\text{Stratonovich})
$$

with $Y_t\in\mathbb{R}^N$ and a $d$-dimensional Brownian motion $B$, and the
schemes are

| name | scheme | weak order |
|---|---|---|
| `"EM"` | Euler–Maruyama | 1 |
| `"NV"` | Ninomiya–Victoir | 2 |
| `"NN"` | Ninomiya–Ninomiya | 2 |

> **Status**: prototype (version 0.1.0). The API may change.

## Installation

Requires a C compiler, Python ≥ 3.10, NumPy, cffi and setuptools (used by `compile_c` at run time). From the repository root:

```sh
pip install .            # or pip install ".[test]" to run the tests
```

To build in place while developing:

```sh
python python/sde_wa_build.py     # puts the extension module in python/sde_wa/
PYTHONPATH=python python -c "import sde_wa"
```

Tests:

```sh
pip install ".[test]" && pytest python/tests
```

## Minimal example

$E[X_1^2]$ for the Itô SDE $dX = -X\,dt + 0.3X\,dB$ with the NN scheme:

```python
import sde_wa

sde = sde_wa.SDE(
    1,                                     # N = dim Y
    [lambda y: -y,                         # V_0
     lambda y: 0.3 * y],                   # V_1
    sde_type="ito",
    jacobians=[None, lambda y: [[0.3]]],   # Jacobian of V_1 (see below)
)
nn = sde_wa.Solver(sde, "NN")
mean, se = nn.expectation(lambda Y: Y[:, 0]**2, y0=[1.0], T=1.0,
                          n_steps=8, n_paths=100_000, rng=0)
print(mean, "+-", 2 * se)                  # exact: exp(-2 + 0.09) = 0.1481...
```

## Describing the SDE: `sde_wa.SDE`

```python
sde_wa.SDE(dim_y, V, sde_type="ito", jacobians=None, exp_flows=None, params=None)
```

| argument | meaning |
|---|---|
| `dim_y` | $N$, the dimension of $Y$ |
| `V` | sequence $V_0,\dots,V_d$ of length $d+1$; $d$ = `len(V) - 1` is the dimension of $B$ |
| `sde_type` | `"ito"` or `"stratonovich"` |
| `jacobians` | length $d+1$; entry $i$ is the Jacobian $J[j,k]=\partial V_i^j/\partial y^k$ ($N\times N$) of $V_i$; entry 0 is unused (`None`) |
| `exp_flows` | length $d+1$, optional; entry $i$ is the exact flow $\exp(sV_i)(y)$. Used by NV only, in place of Runge–Kutta, for the entries given. Entry 0 is the flow of the **Stratonovich drift** |
| `params` | passed as `void *params` to compiled functions (see below) |

**When Jacobians are needed.** Converting the drift between the Itô and
Stratonovich forms,

$$
V_0^{\mathrm{Str}} = V_0^{\mathrm{Ito}} - \frac12\sum_{i=1}^d (DV_i)\,V_i ,
$$

requires $DV_1,\dots,DV_d$. NV and NN are formulated in the Stratonovich form
and EM in the Itô form, so `jacobians` is needed for

* an Itô SDE solved by NV or NN, and
* a Stratonovich SDE solved by EM.

If they are missing, the run fails with `SDEWAError` (`SDE_WA_EINVAL`).

## Three ways to give the vector fields

Each entry of `V`, `jacobians` and `exp_flows` can be any of the following;
they can be mixed.

### 1. Python callables (simplest, slowest)

| kind | signature |
|---|---|
| vector field | `V(y) -> array of length N` |
| Jacobian | `J(y) -> N×N array` |
| exact flow | `E(s, y) -> array of length N` |

`y` is a NumPy array of shape `(N,)`. It is reused between calls: do not
modify or keep it (keep `y.copy()` instead). Pass parameters by closures
(`params` is not given to Python functions). If the function raises, the step
is aborted and `SDEWAError` (`SDE_WA_EVF`) is raised with the original
exception as `__cause__`.

Every evaluation calls from C into Python and costs a few µs. NV and NN
evaluate the vector fields many times per step (Runge–Kutta), so use this
for prototyping and checking.

### 2. C source compiled at run time: `sde_wa.compile_c` (fastest)

```python
cf = sde_wa.compile_c("""
int V0(const double y[], double dy[], void *p){
  const double *q = p;  dy[0] = q[0] + q[1]*y[0];  return 0; }
int V1(const double y[], double dy[], void *p){
  const double *q = p;  dy[0] = q[3] + q[2]*y[0];  return 0; }
int J1(const double y[], double *J[], void *p){
  const double *q = p;  (void)y;  J[0][0] = q[2];  return 0; }
""", vf=["V0", "V1"], jacobian=["J1"])

sde = sde_wa.SDE(1, [cf["V0"], cf["V1"]], "ito",
                 jacobians=[None, cf["J1"]], params=[0.5, -1.0, 0.4, 0.3])
```

The functions have the signatures of the C library,

```c
int V(const double y[], double dy[], void *params);                /* vector field */
int J(const double y[], double *dVdy[], void *params);             /* Jacobian */
int E(double s, const double y[], double exp_sVy[], void *params); /* exact flow */
```

and return 0 on success (anything else gives `SDE_WA_EVF`). `<math.h>` is
included. The compiled module is cached by a hash of the source under
`~/.cache/sde_wa` (or `$SDE_WA_CACHE_DIR`), so the compiler runs only once.

If `params` is a NumPy array (or a list), it is converted to a contiguous
float64 array whose address is passed as `void *params`. A cffi pointer or
an integer address is also accepted.

When every function is compiled, Python is not involved at all: the C
library calls them directly (`sde.is_compiled` is `True`).

### 3. `numba.cfunc` (Python syntax, compiled speed)

With numba installed, functions made by `numba.cfunc` can be passed directly
(any object with an integer `.address` is accepted). In general any C function
pointer (a cffi pointer or an integer address) can be passed.

```python
from numba import cfunc, types
sig = types.intc(types.CPointer(types.double), types.CPointer(types.double),
                 types.voidptr)

@cfunc(sig)
def V0(y, dy, p):
    dy[0] = -y[0]
    return 0
```

A Jacobian takes `types.CPointer(types.CPointer(types.double))` and writes
`J[j][k]`.

### Speed

Time per path in `python/examples/callbacks.py` (2-dimensional, $d=1$,
8 steps; one run on the development machine):

| | EM | NV | NN |
|---|---|---|---|
| Python callables | 98 µs | 160 µs | 326 µs |
| `compile_c` | 0.36 µs | 0.89 µs | 1.42 µs |
| `numba.cfunc` | 0.41 µs | 1.15 µs | 1.98 µs |

## Solving: `sde_wa.Solver`

```python
solver = sde_wa.Solver(sde, alg="NN", rk_order=5, fp_check="step")
```

* `alg`: `"EM"`, `"NV"` or `"NN"`.
* `rk_order`: order (5 or 7) of the Runge–Kutta method for the ODE flows of
  NV/NN; ignored by EM.
* `fp_check`: NaN/infinity checks: `"none"`, `"step"` (inputs and result of
  each step, default) or `"all"` (also every evaluation of a user function).
* A `Solver` is not thread-safe; create one per thread.

### Random input

The random input of one step is a vector of length $k$
(`solver.rv_per_step`):

| scheme | $k$ | content |
|---|---|---|
| EM | $d$ | i.i.d. $N(0,1)$ |
| NV | $1+d$ | entry 0 a fair coin ($0$ or $1$; $1$ applies $V_1,\dots,V_d$ in this order, $0$ in reverse), then $d$ i.i.d. $N(0,1)$ |
| NN | $2d$ | i.i.d. $N(0,1)$: $(\eta^1_1,\dots,\eta^d_1,\eta^1_2,\dots,\eta^d_2)$ |

### Methods

* `solver.simulate(y0, T, n_steps, n_paths=None, rng=None, rv=None, return_paths=False)`
  — `n_paths` paths on $[0,T]$ with `n_steps` equal steps; the loops over
  paths and steps run in C.
  * `y0`: shape `(N,)` or `(n_paths, N)`.
  * `rv`: random input of shape `(n_paths, n_steps, k)`; generated from
    `rng` when omitted.
  * returns $Y_T$, shape `(n_paths, N)`, or with `return_paths=True` the
    whole paths, shape `(n_paths, n_steps+1, N)`.
* `solver.random_inputs(n_paths, n_steps, rng=None)` — pseudo-random `rv`.
* `solver.expectation(f, y0, T, n_steps, n_paths, rng=None, batch_size=100_000)`
  — Monte Carlo estimate and standard error `(mean, se)` of $E[f(Y_T)]$.
  `f` maps an array of shape `(m, N)` to shape `(m,)` (or `(m, p)`). Paths
  are simulated `batch_size` at a time to bound memory.
* `solver.step(h, y, rv)` — one step of size `h`; `rv` has length $k$.
* `solver.enumerate_inputs(n_steps)` — all inputs `rv` and weights `w` of a
  discrete model in which each $N(0,1)$ is replaced by the 3-point
  Gauss–Hermite rule ($\pm\sqrt3$ with weight $1/6$, $0$ with $2/3$; moments
  match up to order 5) and the NV coin is enumerated. The weak order of the
  schemes is unchanged and `w @ f(simulate(..., rv=rv))` is **the exact
  expectation of the scheme**, so weak errors can be studied without Monte
  Carlo noise. There are $c^{n}$ paths ($c = 3^d, 2\cdot3^d, 9^d$), so keep
  $d$ and $n$ small.

### Quasi-Monte Carlo

Supply your own `rv`. For example with a Sobol sequence from SciPy:

```python
from scipy.stats import qmc, norm

k = solver.rv_per_step
u = qmc.Sobol(d=n_steps * k, scramble=True, seed=0).random(2**16)
u = u.reshape(-1, n_steps, k)
rv = norm.ppf(u)
if solver.alg == "NV":
    rv[:, :, 0] = u[:, :, 0] >= 0.5        # the coin
Y = solver.simulate(y0, T, n_steps, rv=rv)
```

## Errors

Errors of the C library raise `sde_wa.SDEWAError`. Its attribute `code` is the
C return code (`1`: `SDE_WA_NOMEM`, `2`: `SDE_WA_EINVAL`, `3`: `SDE_WA_EVF`,
`4`: `SDE_WA_ENONFINITE`); `path` and `step` say where `simulate` failed.
An exception raised by a Python function becomes its `__cause__`.

When $y$ lies outside the domain where a vector field is defined (e.g. a
negative variance), the function should return non-zero (raise, in Python)
rather than return NaN or truncate: weak approximation schemes need not keep
$Y$ inside the domain of the SDE.

## Examples

* [`examples/weak_order.py`](examples/weak_order.py) — the affine SDE
  $dX=(a+bX)\,dt+(e+cX)\,dB$ with non-commuting vector fields, whose moments
  solve a closed linear ODE so that $E[X_T^k]$ is known exactly:
  (1) weak errors and orders without Monte Carlo noise via
  `enumerate_inputs`, (2) ordinary Monte Carlo.
* [`examples/callbacks.py`](examples/callbacks.py) — the 2-dimensional
  Stratonovich SDE of the C `examples/quickstart.c`, solved with Python
  callables, `compile_c` and numba; checks that they agree and compares speed.
  The exact flow of $V_1$ (a rotation) is supplied as well.

Output of `weak_order.py`, part 1 ($T=0.25$, $f(x)=x^4$):

```
  scheme   n    paths   weak error  order
  EM       2        9    2.334e-02
  EM       4       81    1.178e-02   0.99
  EM       8     6561    5.909e-03   0.99
  NV       1        6    9.146e-03
  NV       2       36    2.511e-03   1.87
  NV       4     1296    6.577e-04   1.93
  NN       1        9    7.278e-03
  NN       2       81    2.106e-03   1.79
  NN       4     6561    5.656e-04   1.90
```

## Limitations (prototype)

* With any Python callable, $d \le 64$.
* No vectorisation across paths (evaluating all paths at once with NumPy
  arrays): the C core advances one path at a time. Use compiled functions
  when speed matters.
* Time-dependent vector fields are not supported, as in the C library
  (augment the state with time).
* Tested on Linux only. macOS should work with a C compiler; Windows is
  untested.

## License

LGPL-2.1-only, like the C library.
