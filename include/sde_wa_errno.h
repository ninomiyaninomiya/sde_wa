/*
 * sde_wa_errno.h -- return codes of SDE_WA
 *
 * SPDX-License-Identifier: LGPL-2.1-only
 * Copyright (C) 2011-2026 Mariko Ninomiya and Syoiti Ninomiya
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation; version 2.1 of the License.
 *
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License version 2.1 for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * version 2.1 along with this program; if not, see
 * <https://www.gnu.org/licenses/old-licenses/lgpl-2.1.html>.
 */

#ifndef SDE_WA_ERRNO_H
#define SDE_WA_ERRNO_H

#include <errno.h>   /* kept for backward compatibility with 1.0 programs */

enum {
  SDE_WA_SUCCESS = 0,   /* success */
  SDE_WA_FAILURE = -1,  /* generic failure */
  SDE_WA_NOMEM   = 1,   /* memory allocation failed */
  SDE_WA_EINVAL  = 2,   /* invalid argument or incomplete SDE_WA_SYSTEM */
  SDE_WA_EVF     = 3,   /* a user-supplied function returned non-zero */
  SDE_WA_ENONFINITE = 4 /* NaN or infinity in the input or the result */
};

#endif /* SDE_WA_ERRNO_H */
