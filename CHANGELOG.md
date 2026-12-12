# Changelog

## Unreleased

- Added: prototype Python binding (`python/`, cffi + NumPy), with Python,
  run-time compiled C and `numba.cfunc` vector fields, a C loop over paths
  and steps, exact scheme expectations via Gauss–Hermite enumeration,
  examples, tests and documentation in English and Japanese. The C library
  is unchanged.

## 1.1.0 (2026-12-02)

Restoration of the library published on Google Sites (2011–2023); details in
[doc/fixes-1.1.ja.org](doc/fixes-1.1.ja.org) (Japanese). It is based
on the version that corresponds to the manual (commit f8a20b4, 2014-02-27),
and its numerical results are identical to those of that version.

- Fixed: `alloc_SDE_WA_SYSTEM` left `exp_sV`, `drift_corrector` and
  `sde_type` uninitialised; NV tested `exp_sV[i] == NULL` on garbage unless
  the user had set every entry.
- Fixed: a missing Jacobian (`drift_corrector[i] == NULL`) crashed EM with the
  Stratonovich form and NV/NN with the Itô form; it is now reported as
  `SDE_WA_EINVAL`.
- Fixed: memory allocation failures were not checked.
- Fixed: `free_SDE_WA_SLTN` read the (possibly already freed)
  `SDE_WA_SYSTEM`; the dimensions are now copied into the solver, and a later
  change of `dim_y`/`dim_BM` is reported instead of overflowing buffers.
- Fixed: unchecked size overflow in allocation; invalid coin values of NV are
  rejected.
- Changed: `sde_wa_butcher` returns an error code instead of calling `exit(0)`
  for an invalid Runge–Kutta order, and `alloc_SDE_WA_SLTN` rejects it.
- Changed: non-zero return values of user functions are propagated as
  `SDE_WA_EVF`; `next_SDE_WA` validates its arguments.
- Changed: the Itô/Stratonovich drift conversion evaluates each $V_i$ and its
  Jacobian once instead of `dim_y` times.
- Added: descriptive enumeration names (`ITO_SDE`, `STR_SDE`,
  `Euler_Maruyama`, `Ninomiya_Victoir`, `Ninomiya_Ninomiya`, `Coin_T`,
  `Coin_H`). The 1.0 names remain available unless `SDE_WA_NO_LEGACY_NAMES` is
  defined.
- Added: function pointer typedefs, `extern "C"` guards, version macros.
- Added: CMake and Makefile builds, tests (including a deterministic
  weak-order test), a self-contained example, CI.
- Added: NaN/infinity detection. The inputs and the result of every step are
  checked by default and reported as `SDE_WA_ENONFINITE` (previously a NaN
  produced by a vector field was returned with `SDE_WA_SUCCESS`);
  `set_SDE_WA_fp_check()` selects no checks or checks of every user function
  evaluation.
- Added: typed step functions `next_SDE_WA_EM/NV/NN`; `next_SDE_WA` takes
  `const` inputs and accepts `y == dy`.

## 1.0 (2011)

First public release, documented in CARF-F-274 and distributed as
`sde_wa.tar.gz` on Google Sites.
