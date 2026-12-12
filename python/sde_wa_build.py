# SPDX-License-Identifier: LGPL-2.1-only
# Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
"""cffi builder for the Python binding of SDE_WA.

Compiles the C library (../src) together with a small glue layer into the
extension module ``sde_wa._sde_wa_cffi``.  Used by setup.py; can also be run
directly (``python python/sde_wa_build.py``) to build in place.
"""
import os

from cffi import FFI

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

if __name__ == "__main__":
    os.chdir(HERE)  # build in place: python python/sde_wa_build.py

MAX_BM = 64  # largest dim_BM when some user function is a Python callable

CDEF = """
enum SDE_type { ITO_SDE = 0, STR_SDE = 1 };
enum ALG { Euler_Maruyama = 0, Ninomiya_Victoir = 1, Ninomiya_Ninomiya = 2 };
enum Bernoulli_rv { Coin_T = 0, Coin_H = 1 };
enum {
  SDE_WA_SUCCESS = 0, SDE_WA_FAILURE = -1, SDE_WA_NOMEM = 1,
  SDE_WA_EINVAL = 2, SDE_WA_EVF = 3, SDE_WA_ENONFINITE = 4
};
enum SDE_WA_fp_check {
  SDE_WA_FP_CHECK_NONE = 0, SDE_WA_FP_CHECK_STEP = 1, SDE_WA_FP_CHECK_ALL = 2
};

typedef int (*SDE_WA_VF)(const double y[], double dy[], void *params);
typedef int (*SDE_WA_JACOBIAN)(const double y[], double *dVdy[], void *params);
typedef int (*SDE_WA_EXP_V)(double s, const double y[], double exp_sVy[],
                            void *params);

typedef struct {
  enum SDE_type sde_type;
  SDE_WA_VF *V;
  SDE_WA_JACOBIAN *drift_corrector;
  SDE_WA_EXP_V *exp_sV;
  int dim_y;
  int dim_BM;
  void *params;
} SDE_WA_SYSTEM;

typedef struct {
  enum Bernoulli_rv rv_nv_b;
  double *rv_nv_n;
} RV_NV;

typedef struct sde_wa_sltn { ...; } SDE_WA_SLTN;

SDE_WA_SYSTEM *alloc_SDE_WA_SYSTEM(int N, int d, void *params);
void free_SDE_WA_SYSTEM(SDE_WA_SYSTEM *sys);
SDE_WA_SLTN *alloc_SDE_WA_SLTN(enum ALG alg, int mth_is, SDE_WA_SYSTEM *sde);
void free_SDE_WA_SLTN(SDE_WA_SLTN *sltn);
int set_SDE_WA_fp_check(SDE_WA_SLTN *sltn, int level);
int Ito_to_Strt_drift(SDE_WA_SLTN *X, const double initv[], double destv[]);
int next_SDE_WA_EM(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const double z[]);
int next_SDE_WA_NV(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const RV_NV *rv);
int next_SDE_WA_NN(SDE_WA_SLTN *X, double s, const double y[], double dy[],
                   const double eta[]);

#define SDE_WA_PY_MAX_BM ...
typedef struct {
  void *handle;
  void *user_params;
  SDE_WA_VF cV[...];
  SDE_WA_JACOBIAN cJ[...];
  SDE_WA_EXP_V cE[...];
} sde_wa_py_ctx;
extern SDE_WA_VF sde_wa_py_V_tramp[];
extern SDE_WA_JACOBIAN sde_wa_py_J_tramp[];
extern SDE_WA_EXP_V sde_wa_py_E_tramp[];

int sde_wa_py_rv_per_step(const SDE_WA_SLTN *X);
int sde_wa_py_simulate(SDE_WA_SLTN *X, int n_paths, int n_steps, double h,
                       const double *y0, const double *rv, double *out,
                       double *traj, int *fail_path, int *fail_step);

extern "Python" int sde_wa_py_call_V(int, const double *, double *, void *);
extern "Python" int sde_wa_py_call_J(int, const double *, double **, void *);
extern "Python" int sde_wa_py_call_E(int, double, const double *, double *,
                                     void *);
"""


def _trampolines(n):
    """C source of the trampolines V_i, J_i, exp_V_i for i = 0..n-1."""
    out = []
    for i in range(n):
        out.append(f"""
static int sde_wa_py_V_{i}(const double y[], double dy[], void *p){{
  sde_wa_py_ctx *c = (sde_wa_py_ctx *)p;
  if (c->cV[{i}]) return c->cV[{i}](y, dy, c->user_params);
  return sde_wa_py_call_V({i}, y, dy, c->handle);
}}
static int sde_wa_py_J_{i}(const double y[], double *J[], void *p){{
  sde_wa_py_ctx *c = (sde_wa_py_ctx *)p;
  if (c->cJ[{i}]) return c->cJ[{i}](y, J, c->user_params);
  return sde_wa_py_call_J({i}, y, J, c->handle);
}}
static int sde_wa_py_E_{i}(double s, const double y[], double ey[], void *p){{
  sde_wa_py_ctx *c = (sde_wa_py_ctx *)p;
  if (c->cE[{i}]) return c->cE[{i}](s, y, ey, c->user_params);
  return sde_wa_py_call_E({i}, s, y, ey, c->handle);
}}""")
    for kind, typ in (("V", "SDE_WA_VF"), ("J", "SDE_WA_JACOBIAN"),
                      ("E", "SDE_WA_EXP_V")):
        names = ", ".join(f"sde_wa_py_{kind}_{i}" for i in range(n))
        out.append(f"{typ} sde_wa_py_{kind}_tramp[{n}] = {{ {names} }};")
    return "\n".join(out)


SOURCE = f"""
#include "sde_wa.h"

#define SDE_WA_PY_MAX_BM {MAX_BM}
typedef struct {{
  void *handle;
  void *user_params;
  SDE_WA_VF cV[SDE_WA_PY_MAX_BM + 1];
  SDE_WA_JACOBIAN cJ[SDE_WA_PY_MAX_BM + 1];
  SDE_WA_EXP_V cE[SDE_WA_PY_MAX_BM + 1];
}} sde_wa_py_ctx;

static int sde_wa_py_call_V(int, const double *, double *, void *);
static int sde_wa_py_call_J(int, const double *, double **, void *);
static int sde_wa_py_call_E(int, double, const double *, double *, void *);

{_trampolines(MAX_BM + 1)}

#include "_glue.c"
"""

ffibuilder = FFI()
ffibuilder.cdef(CDEF)
_src = ["sde_wa.c", "sde_wa_em.c", "sde_wa_nv.c", "sde_wa_nn.c",
        "sde_wa_butcher.c"]
ffibuilder.set_source(
    "sde_wa._sde_wa_cffi",
    SOURCE,
    sources=[os.path.relpath(os.path.join(ROOT, "src", f)) for f in _src],
    include_dirs=[os.path.join(ROOT, "include"), os.path.join(ROOT, "src"),
                  os.path.join(HERE, "sde_wa")],
    extra_compile_args=["-std=c99", "-O2"] if os.name != "nt" else [],
    libraries=["m"] if os.name != "nt" else [],
)

if __name__ == "__main__":
    ffibuilder.compile(verbose=True)
