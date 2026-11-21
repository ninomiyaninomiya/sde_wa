/*
 * sde_wa_butcher.h -- Runge--Kutta methods (internal)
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

#ifndef SDE_WA_BUTCHER_H
#define SDE_WA_BUTCHER_H

#include "sde_wa.h"

/*
 * Approximates one ODE flow from X->initv to X->destv.
 *
 * jth : if Ninomiya_Victoir,  exp(s V_jth)
 *       if Ninomiya_Ninomiya, exp(W_jth) where
 *          W_j = 0.5*s*V_0 + sqrt(s) * sum_i S^i_j V_i
 * Returns SDE_WA_SUCCESS or an error code.
 */
int sde_wa_butcher(SDE_WA_SLTN *X, double s, int jth);

#endif /* SDE_WA_BUTCHER_H */
