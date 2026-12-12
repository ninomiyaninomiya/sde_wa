# SDE_WA — SDE Weak Approximation Library

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24726476.svg)](https://doi.org/10.5281/zenodo.24726476)

[日本語版 README](README.ja.md)

SDE_WA is a small C library of higher-order weak approximation schemes for
stochastic differential equations

$$
dY_t = V_0(Y_t)\,dt + \sum_{i=1}^{d} V_i(Y_t)\circ dB^i_t
\qquad (\text{or in Itô form}),
$$

intended for computing $E[f(Y_T)]$ by Monte Carlo or quasi-Monte Carlo
methods. It implements

| scheme | weak order | reference |
|---|---|---|
| Euler–Maruyama (EM) | 1 | Kloeden–Platen (1999) |
| Ninomiya–Victoir (NV) | 2 | Ninomiya–Victoir (2008) |
| Ninomiya–Ninomiya (NN) | 2 | Ninomiya–Ninomiya (2009) |

The ODE flows $\exp(sV)$ that appear in NV and NN are computed by explicit
Runge–Kutta methods of order 5 or 7. For NV, exact flows can be supplied
instead when they are known in closed form. Both the Itô and the
Stratonovich forms are supported; the drift is converted when the user
supplies the Jacobians of $V_1,\dots,V_d$.

The library was distributed as `sde_wa.tar.gz` on Google Sites from 2011 to
2023. This repository restores it as version 1.1, with bug fixes, tests and
modern build files; the changes from version 1.0 are listed in
[CHANGELOG.md](CHANGELOG.md). The API is compatible with version 1.0
described in the manual.

## Building

Requirements: a C99 compiler and the C math library. Neither the library nor
the tests need anything else. The manual's example programs need
[GSL](https://www.gnu.org/software/gsl/).

With CMake:

```sh
cmake -S . -B build                     # -DSDE_WA_BUILD_EXAMPLES=ON for examples
cmake --build build
ctest --test-dir build                  # run the tests
cmake --install build --prefix /usr/local
```

After installation, other CMake projects can use the library through
`find_package(sde_wa 1.1 REQUIRED)` and the target `sde_wa::sde_wa`.

Or with the plain Makefile:

```sh
make            # builds libsde_wa.a
make check      # runs the tests
```

## Usage

```c
#include <sde_wa.h>

static int V0(const double y[], double dy[], void *p) { /* drift */ ... return 0; }
static int V1(const double y[], double dy[], void *p) { /* diffusion */ ... return 0; }

SDE_WA_SYSTEM *sde = alloc_SDE_WA_SYSTEM(N, d, params);  /* dim of Y, dim of B */
sde->sde_type = STR_SDE;            /* or ITO_SDE (default) */
sde->V[0] = V0;
sde->V[1] = V1;                     /* ... up to V[d] */

SDE_WA_SLTN *sl = alloc_SDE_WA_SLTN(Ninomiya_Ninomiya, 5, sde); /* RK order 5 or 7 */

double z[2*d];                      /* NN: 2d i.i.d. N(0,1) per step */
/* fill z, then advance one step of size dt from x to y */
int status = next_SDE_WA_NN(sl, dt, x, y, z);   /* SDE_WA_SUCCESS == 0 */

free_SDE_WA_SLTN(sl);
free_SDE_WA_SYSTEM(sde);
```

The random input of a step is `double[d]` for EM, an `RV_NV` (a fair coin and
`d` normals) for NV, and `double[2d]` for NN. The typed functions
`next_SDE_WA_EM`, `next_SDE_WA_NV` and `next_SDE_WA_NN` check that it matches
the algorithm; the generic `next_SDE_WA(..., void *rv)` of version 1.0 is
still available.

Every function returns `SDE_WA_SUCCESS` (0) or an error code from
`sde_wa_errno.h`; on error the output is left unchanged.

- `SDE_WA_EINVAL`: invalid argument, or a required function is missing.
- `SDE_WA_EVF`: a user function returned non-zero. A vector field should do
  so when `y` is outside its domain (e.g. a negative variance), since weak
  approximation schemes need not keep the state inside the domain.
- `SDE_WA_ENONFINITE`: NaN or infinity in the input or the result. By
  default the inputs and the result of every step are checked;
  `set_SDE_WA_fp_check(sl, SDE_WA_FP_CHECK_ALL)` also checks every evaluation
  of a user function, and `SDE_WA_FP_CHECK_NONE` turns the checks off. The
  checks do not work when compiled with `-ffast-math`.

A solver (`SDE_WA_SLTN`) holds work arrays, so use a separate one in each
thread. See
[`examples/quickstart.c`](examples/quickstart.c) for a complete program, and
the full description in [`include/sde_wa.h`](include/sde_wa.h).

The `drift_corrector[i]` entries are the Jacobians $\partial V_i^j/\partial y^k$.
They are needed for the Itô form with NV or NN, and for the Stratonovich form
with EM.

## Python

A prototype Python binding (cffi + NumPy) is in [`python/`](python); see
[`python/README.md`](python/README.md). Vector fields can be Python
callables, C source compiled at run time, or `numba.cfunc` functions.

```sh
pip install .
```

## Documentation

The LaTeX sources of the manual, the tutorial and the slides (in Japanese and
in English) are in [`doc/manual`](doc/manual). The manual is also available as
CARF Working Paper CARF-F-274 (2011).

## Tests

`tests/test_weak_order.c` verifies the weak order deterministically. Every
Gaussian input is replaced by the three-point Gauss–Hermite rule, which
matches the moments up to order 5, and all paths are enumerated. The test
compares $E[X_T^4]$ for an affine SDE with non-commuting vector fields with
the exact value.

## Citing

If you use SDE_WA in your research, please cite the papers of the schemes
you use and the library itself; see [`CITATION.cff`](CITATION.cff).

- S. Ninomiya and N. Victoir, Weak approximation of stochastic differential
  equations and application to derivative pricing, *Applied Mathematical
  Finance* 15(2) (2008) 107–121. doi:10.1080/13504860701413958
- M. Ninomiya and S. Ninomiya, A new higher-order weak approximation scheme
  for stochastic differential equations and the Runge–Kutta method,
  *Finance and Stochastics* 13(3) (2009) 415–443. doi:10.1007/s00780-009-0101-4
- M. Ninomiya, SDE Weak Approximation Library (SDE_WA) (version 1.0),
  CARF Working Paper CARF-F-274, The University of Tokyo (2011).
- M. Ninomiya and S. Ninomiya, SDE_WA: SDE Weak Approximation Library,
  Zenodo, doi:10.5281/zenodo.24726476. This DOI refers to all versions and
  resolves to the latest one; each release also has its own DOI.

## License

Copyright (C) 2011–2026 Mariko Ninomiya and Syoiti Ninomiya.

The code (the library, tests, examples, and the example programs in
`doc/manual`) is free software, distributed under the
[GNU Lesser General Public License, version 2.1](LICENSE) only
(SPDX: `LGPL-2.1-only`). The text and figures of the manual and other
documents in `doc/` are licensed under
[CC BY 4.0](LICENSES/CC-BY-4.0.txt); see
[`doc/manual/LICENSE.md`](doc/manual/LICENSE.md) and [`REUSE.toml`](REUSE.toml).

GSL, which the manual's example programs use, is distributed under the GNU
General Public License, whose terms also apply when programs linked with GSL
are distributed.
