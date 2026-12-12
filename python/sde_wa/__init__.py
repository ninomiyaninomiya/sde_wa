# SPDX-License-Identifier: LGPL-2.1-only
# Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
"""sde_wa -- Python binding of the SDE Weak Approximation Library.

Euler--Maruyama (EM, weak order 1), Ninomiya--Victoir (NV, order 2) and
Ninomiya--Ninomiya (NN, order 2) schemes for

    dY = V_0(Y) dt + sum_i V_i(Y) dB^i        (Ito or Stratonovich).

Minimal example::

    import numpy as np, sde_wa
    sde = sde_wa.SDE(1, [lambda y: -y, lambda y: 0.3 * y], sde_type="ito",
                     jacobians=[None, lambda y: [[0.3]]])
    nn = sde_wa.Solver(sde, "NN")
    mean, se = nn.expectation(lambda Y: Y[:, 0]**2, [1.0], T=1.0,
                              n_steps=8, n_paths=10_000, rng=0)
"""

from ._core import ALGORITHMS, SDE, SDEWAError, Solver
from ._compile import CompiledFunctions, compile_c

__version__ = "0.1.0"
C_LIBRARY_VERSION = "1.1.0"

__all__ = ["SDE", "Solver", "SDEWAError", "ALGORITHMS", "compile_c",
           "CompiledFunctions", "__version__", "C_LIBRARY_VERSION"]
