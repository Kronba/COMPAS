// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef State2Conservative_CompressibleNavierStokes_H_
#define State2Conservative_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void State2Conservative(amrex::Array<amrex::Real,NSTATE>& Conservative,
                        amrex::Real const& rho,
           AMREX_D_DECL(amrex::Real const& rho_u,
                        amrex::Real const& rho_v,
                        amrex::Real const& rho_w),
                        amrex::Real const& rho_E)
{
    Component2Vector(Conservative,
                     rho,
        AMREX_D_DECL(rho_u, rho_v, rho_w),
                     rho_E);
}

#endif
#endif