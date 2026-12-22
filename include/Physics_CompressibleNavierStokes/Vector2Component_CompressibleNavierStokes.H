// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef Vector2Component_CompressibleNavierStokes_H_
#define Vector2Component_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Vector2Component(amrex::Real& Mass,
         AMREX_D_DECL(amrex::Real& Momentum_x,
                      amrex::Real& Momentum_y,
                      amrex::Real& Momentum_z),
                      amrex::Real& Energy,
                      amrex::Array<amrex::Real,NSTATE> const& Vector)
{
    Mass       = Vector[INDEX_Mass];
    Momentum_x = Vector[INDEX_MomentumX];
#if (AMREX_SPACEDIM > 1)
    Momentum_y = Vector[INDEX_MomentumY];
#endif
#if (AMREX_SPACEDIM > 2)
    Momentum_z = Vector[INDEX_MomentumZ];
#endif
    Energy     = Vector[INDEX_Energy];
}

#endif
#endif