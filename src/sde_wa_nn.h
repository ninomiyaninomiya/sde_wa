/*
 * sde_wa_nn.h -- Ninomiya--Ninomiya scheme (internal)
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

#ifndef SDE_WA_NN_H
#define SDE_WA_NN_H

#include "sde_wa.h"

int std_distr_to_Gaussian(SDE_WA_SLTN *X);
int nn_vf_W(SDE_WA_SLTN *X, double s,
            const double *step_initv, double *step_destv, int jth);
int sde_wa_nn(SDE_WA_SLTN *X, double s);

#endif /* SDE_WA_NN_H */
