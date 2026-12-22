// SPDX-License-Identifier: GPL-3.0-or-later WITH GPL-3.0-linking-exception
// Copyright (C) 2026 The Regents of the University of Michigan
// This file is part of COMPAS, free software under the GNU General Public License,
// version 3 or later, with an additional permission under section 7. It comes with
// ABSOLUTELY NO WARRANTY. See COPYRIGHT and LICENSE for details.

#ifndef Component2Vector_CompressibleNavierStokes_H_
#define Component2Vector_CompressibleNavierStokes_H_

#include<Macros.H>
#if (PHYSICS==COMPRESSIBLE)

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void Component2Vector(amrex::Array<amrex::Real,NSTATE>& Vector,
                      amrex::Real const& Mass,
         AMREX_D_DECL(amrex::Real const& Momentum_x,
                      amrex::Real const& Momentum_y,
                      amrex::Real const& Momentum_z),
                      amrex::Real const& Energy)
{
    Vector[INDEX_Mass]      = Mass;
    Vector[INDEX_MomentumX] = Momentum_x;
#if (AMREX_SPACEDIM > 1)
    Vector[INDEX_MomentumY] = Momentum_y;
#endif
#if (AMREX_SPACEDIM > 2)
    Vector[INDEX_MomentumZ] = Momentum_z;
#endif
    Vector[INDEX_Energy]    = Energy;
}

#endif
#endif