// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef Primitive2State_CompressibleNavierStokes_H_
#define Primitive2State_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Primitive2State(amrex::Real& rho,
        AMREX_D_DECL(amrex::Real& u,
                     amrex::Real& v,
                     amrex::Real& w),
                     amrex::Real& p,
                     amrex::Array<amrex::Real,NSTATE> const& Primitive)
{
    Vector2Component(rho,
        AMREX_D_DECL(u, v, w),
                     p,
                     Primitive);
}

#endif
#endif