# SPDX-License-Identifier: LGPL-2.1-only
# Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
# The metadata is in pyproject.toml; this file only registers the cffi
# extension module (python/sde_wa_build.py).
from setuptools import setup

setup(cffi_modules=["python/sde_wa_build.py:ffibuilder"])
