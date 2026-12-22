// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef Conservative2State_CompressibleNavierStokes_H_
#define Conservative2State_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Conservative2State(amrex::Real& rho,
           AMREX_D_DECL(amrex::Real& rho_u,
                        amrex::Real& rho_v,
                        amrex::Real& rho_w),
                        amrex::Real& rho_E,
                        amrex::Array<amrex::Real,NSTATE> const& Conservative)
{
    Vector2Component(rho,
        AMREX_D_DECL(rho_u, rho_v, rho_w),
                     rho_E,
                     Conservative);
}

#endif
#endif