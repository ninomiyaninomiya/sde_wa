# SPDX-License-Identifier: LGPL-2.1-only
# Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
"""Compile vector fields written in C at run time (fast path)."""

import hashlib
import importlib.util
import os
import re
import sys
import sysconfig
import tempfile

__all__ = ["compile_c", "CompiledFunctions"]

_SIGNATURES = {
    "vf": "int {}(const double y[], double dy[], void *params);",
    "jacobian": "int {}(const double y[], double *dVdy[], void *params);",
    "exp": "int {}(double s, const double y[], double exp_sVy[], void *params);",
}

_PRELUDE = "#include <math.h>\n"


class CompiledFunctions:
    """Function pointers compiled by :func:`compile_c`.

    ``cf["V0"]`` is a cffi function pointer that can be given to
    :class:`sde_wa.SDE` in place of a Python callable.  ``cf.lib`` is the
    compiled module, kept alive by this object.
    """

    def __init__(self, ffi, lib, names, path):
        self.ffi = ffi
        self.lib = lib
        self.path = path
        self._ptr = {n: ffi.addressof(lib, n) for n in names}

    def __getitem__(self, name):
        return self._ptr[name]

    def __contains__(self, name):
        return name in self._ptr

    def __repr__(self):
        return f"CompiledFunctions({sorted(self._ptr)}, path={self.path!r})"


def _cache_dir():
    base = os.environ.get("SDE_WA_CACHE_DIR")
    if base:
        return base
    xdg = os.environ.get("XDG_CACHE_HOME", os.path.expanduser("~/.cache"))
    try:
        os.makedirs(os.path.join(xdg, "sde_wa"), exist_ok=True)
        return os.path.join(xdg, "sde_wa")
    except OSError:
        return os.path.join(tempfile.gettempdir(), "sde_wa_cache")


def compile_c(source, vf=(), jacobian=(), exp=(), extra_compile_args=None,
              libraries=None, verbose=False):
    """Compile C source containing user functions and return pointers.

    Parameters
    ----------
    source : str
        C code.  ``<math.h>`` is included.  The listed functions must have
        the SDE_WA signatures::

            int V(const double y[], double dy[], void *params);
            int J(const double y[], double *dVdy[], void *params);
            int E(double s, const double y[], double exp_sVy[], void *params);

        and must not be ``static``.
    vf, jacobian, exp : sequences of function names of each kind.
    extra_compile_args : list of str, default ["-O2"]
    libraries : list of str, default ["m"] (not on Windows)

    The module is cached (by a hash of the source, the names and the
    flags) under ``$SDE_WA_CACHE_DIR`` or ``~/.cache/sde_wa``; a second
    call with the same arguments does not invoke the compiler.

    Requires a C compiler.  Example::

        cf = sde_wa.compile_c('''
            int V0(const double y[], double dy[], void *p){
              const double *a = p; dy[0] = a[0]*y[0]; return 0; }
            int V1(const double y[], double dy[], void *p){
              const double *a = p; dy[0] = a[1]*y[0]; return 0; }
        ''', vf=["V0", "V1"])
        sde = sde_wa.SDE(1, [cf["V0"], cf["V1"]], params=[0.1, 0.2])
    """
    from cffi import FFI

    if extra_compile_args is None:
        extra_compile_args = ["-O2"] if os.name != "nt" else []
    if libraries is None:
        libraries = ["m"] if os.name != "nt" else []
    decls, names = [], []
    for kind, ns in (("vf", vf), ("jacobian", jacobian), ("exp", exp)):
        if isinstance(ns, str):
            ns = [ns]
        for n in ns:
            if not re.fullmatch(r"[A-Za-z_]\w*", n):
                raise ValueError(f"invalid C identifier: {n!r}")
            decls.append(_SIGNATURES[kind].format(n))
            names.append(n)
    if not names:
        raise ValueError("no function names given")
    cdef = "\n".join(decls)
    key = hashlib.sha256(repr((source, cdef, extra_compile_args, libraries,
                               sys.version_info[:2], sys.platform))
                         .encode()).hexdigest()[:16]
    modname = f"_sde_wa_user_{key}"
    outdir = os.path.join(_cache_dir(), modname)
    suffix = sysconfig.get_config_var("EXT_SUFFIX") or ".so"
    path = os.path.join(outdir, modname + suffix)

    ffi = FFI()
    ffi.cdef(cdef)
    if not os.path.exists(path):
        os.makedirs(outdir, exist_ok=True)
        ffi.set_source(modname, _PRELUDE + cdef + "\n" + source,
                       extra_compile_args=extra_compile_args,
                       libraries=libraries)
        path = ffi.compile(tmpdir=outdir, verbose=verbose)
    spec = importlib.util.spec_from_file_location(modname, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return CompiledFunctions(mod.ffi, mod.lib, names, path)
